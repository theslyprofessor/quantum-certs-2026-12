#!/usr/bin/env python3
"""
High-precision (arbitrary-precision mpmath) banded-Newton solver for the
Collins-Gisin I_3322 Bell inequality Pal-Vertesi tridiagonal quantum strategy.

Exploits the folded-chain ordering so the (3m+1) x (3m+1) Jacobian block A is
strictly banded with half-bandwidth <= 11, plus a 1-dimensional Schur border
for the eigenvalue lambda and normalization constraint sum(psi^2) = 1.

Exports an exact rational Pythagorean-triple quantum strategy witness JSON
(with integer (p_j, q_j) blocks satisfying c_j^2 + s_j^2 = 1 identically in Q,
and integer state amplitudes psi_int).
"""

import hashlib
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize
from scipy.sparse import diags, lil_matrix
from scipy.sparse.linalg import spsolve


def eval_fg_f64(m: int, th: np.ndarray, s_end: float = -1.0):
    d = 2 * m + 1
    c = np.cos(th)
    s = np.sin(th)
    a0 = np.empty(d)
    a0[0 : 2 * m : 2] = c
    a0[1 : 2 * m : 2] = -c
    a0[2 * m] = s_end
    rev = a0[::-1]
    diag = -1.0 - 0.5 * (a0 + rev) - a0 * rev
    off = np.empty(d - 1)
    off[0 : 2 * m : 2] = -0.5 * s
    off[1 : 2 * m : 2] = -0.5 * s[::-1]
    w, v = eigh_tridiagonal(diag, off, select="i", select_range=(d - 1, d - 1))
    psi = v[:, 0]
    if psi[m] < 0:
        psi = -psi
    p2 = psi * psi
    d_a0 = (p2 + p2[::-1]) * (-0.5 - rev)
    grad_c = d_a0[0 : 2 * m : 2] - d_a0[1 : 2 * m : 2]
    prod_even = psi[0 : 2 * m : 2] * psi[1 : 2 * m : 2]
    prod_odd = psi[1 : 2 * m : 2] * psi[2 : 2 * m + 1 : 2]
    grad_s = -prod_even - prod_odd[::-1]
    g_th = -s * grad_c + c * grad_s
    return w[0], g_th, psi


def extend_th_f64(th: np.ndarray, m_new: int) -> np.ndarray:
    m_old = len(th)
    add = m_new - m_old
    add_l = add // 2
    add_r = add - add_l
    q1 = m_old // 4
    q3 = (3 * m_old) // 4
    return np.concatenate(
        [th[:q1], np.full(add_l, th[q1]), th[q1:q3], np.full(add_r, th[q3]), th[q3:]]
    )


def get_f64_seed(m_target: int) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute a f64 warm start for any even m_target >= 16."""
    res = minimize(
        lambda t: (-eval_fg_f64(16, t)[0], -eval_fg_f64(16, t)[1]),
        np.linspace(0.5, 2.5, 16),
        jac=True,
        method="BFGS",
        options={"gtol": 1e-13},
    )
    th = res.x
    ladder = [16, 24, 32, 48, 64, 96, 128, 192, 250]
    ladder = [x for x in ladder if x < m_target] + [m_target]
    for m in ladder:
        if len(th) != m:
            th = extend_th_f64(th, m)
        lam, _, psi = eval_fg_f64(m, th)
        d = 2 * m + 1
        N = d + m + 1
        for _ in range(12):
            c = np.cos(th)
            s = np.sin(th)
            a0 = np.empty(d)
            a0[0 : 2 * m : 2] = c
            a0[1 : 2 * m : 2] = -c
            a0[2 * m] = -1.0
            rev = a0[::-1]
            diag = -1.0 - 0.5 * (a0 + rev) - a0 * rev
            off = np.empty(d - 1)
            off[0 : 2 * m : 2] = -0.5 * s
            off[1 : 2 * m : 2] = -0.5 * s[::-1]
            F = np.zeros(N)
            for k in range(d):
                val = (diag[k] - lam) * psi[k]
                if k > 0:
                    val += off[k - 1] * psi[k - 1]
                if k < d - 1:
                    val += off[k] * psi[k + 1]
                F[k] = val
            p2 = psi * psi
            d_a0 = (p2 + p2[::-1]) * (-0.5 - rev)
            grad_c = d_a0[0 : 2 * m : 2] - d_a0[1 : 2 * m : 2]
            prod_even = psi[0 : 2 * m : 2] * psi[1 : 2 * m : 2]
            prod_odd = psi[1 : 2 * m : 2] * psi[2 : 2 * m + 1 : 2]
            grad_s = -prod_even - prod_odd[::-1]
            F[d : d + m] = -s * grad_c + c * grad_s
            F[d + m] = np.dot(psi, psi) - 1.0

            scales = np.ones(N)
            for j in range(m):
                k0, k1 = 2 * j, 2 * j + 1
                rk0, rk1 = d - 1 - k0, d - 1 - k1
                sv = p2[k0] + p2[k1] + p2[rk0] + p2[rk1]
                if sv > 1e-300:
                    scales[d + j] = 1.0 / sv
            F_sc = F * scales
            if np.max(np.abs(F_sc)) < 1e-13:
                break

            J = lil_matrix((N, N))
            for k in range(d):
                J[k, k] = diag[k] - lam
                if k > 0:
                    J[k, k - 1] = off[k - 1]
                if k < d - 1:
                    J[k, k + 1] = off[k]
                J[k, d + m] = -psi[k]
            for j in range(m):
                affected = {}
                for k, sign_c in [(2 * j, 1.0), (2 * j + 1, -1.0)]:
                    da = -sign_c * s[j]
                    rk = d - 1 - k
                    affected[k] = affected.get(k, 0.0) + da * (-0.5 - a0[rk])
                    affected[rk] = affected.get(rk, 0.0) + da * (-0.5 - a0[rk])
                for k, ddiag in affected.items():
                    J[k, d + j] += ddiag * psi[k]
                doff = -0.5 * c[j]
                J[2 * j, d + j] += doff * psi[2 * j + 1]
                J[2 * j + 1, d + j] += doff * psi[2 * j]
                r = m - 1 - j
                k_o = 2 * r + 1
                J[k_o, d + j] += doff * psi[k_o + 1]
                J[k_o + 1, d + j] += doff * psi[k_o]
            for j in range(m):
                ks = {2 * j, 2 * j + 1, d - 1 - 2 * j, d - 2 - 2 * j, 2 * (m - 1 - j) + 1, 2 * (m - 1 - j) + 2}
                for k in ks:
                    if 0 <= k < d:
                        J[d + j, k] = 2.0 * J[k, d + j]
                dg_dth_self = -c[j] * grad_c[j] - s[j] * grad_s[j]
                for k, sgn_term in [(2 * j, 1.0), (2 * j + 1, -1.0)]:
                    rk = d - 1 - k
                    if rk < 2 * m:
                        j2 = rk // 2
                        sgn_j2 = 1.0 if (rk % 2 == 0) else -1.0
                        dgc = sgn_term * (p2[k] + p2[rk]) * (sgn_j2 * s[j2])
                        if j2 == j:
                            dg_dth_self += -s[j] * dgc
                        else:
                            J[d + j, d + j2] += -s[j] * dgc
                J[d + j, d + j] += dg_dth_self
            for k in range(d):
                J[d + m, k] = 2.0 * psi[k]

            dx = spsolve(diags(scales) @ J.tocsc(), -F_sc)
            step = 1.0
            md = np.max(np.abs(dx[d : d + m]))
            if md > 0.2:
                step = 0.2 / md
            psi += step * dx[:d]
            th += step * dx[d : d + m]
            lam += step * dx[d + m]
    return psi, th, lam


def build_folded_permutation(m: int):
    """
    Map original indices (0..d-1 for psi, d..d+m-1 for th) into folded
    layer-ordered indices 0..3m so that A is strictly banded.
    Requires m even.
    """
    assert m % 2 == 0
    d = 2 * m + 1
    h = m // 2
    orig_to_fold = [0] * (d + m)
    fold_to_orig = [0] * (d + m)
    idx = 0
    for r in range(h):
        group = [
            2 * r,
            2 * r + 1,
            2 * m - 2 * r,
            2 * m - 2 * r - 1,
            d + r,
            d + (m - 1 - r),
        ]
        for o in group:
            orig_to_fold[o] = idx
            fold_to_orig[idx] = o
            idx += 1
    # Center state psi_m
    orig_to_fold[m] = idx
    fold_to_orig[idx] = m
    idx += 1
    assert idx == d + m
    return orig_to_fold, fold_to_orig


def banded_lu_solve_two_rhs(n: int, kl: int, ku: int, entries: list[dict[int, mp.mpf]], rhs1: list[mp.mpf], rhs2: list[mp.mpf]):
    """
    Banded LU with partial pivoting on an n x n matrix with lower bandwidth kl
    and upper bandwidth ku, solving A x1 = rhs1 and A x2 = rhs2 simultaneously.
    """
    # Store U in row dicts (or dense band array of width kl + ku + 1)
    # Using a dense 2D list of width (kl + ku + 1) per row:
    # band[i][j - i + kl] stores A[i, j] for max(0, i-kl) <= j <= min(n-1, i+kl+ku)
    # After pivoting, upper bandwidth can grow up to kl + ku.
    w = kl + ku + 1
    # To handle partial pivoting cleanly, store row i as a list of length (kl + ku + 1)
    # starting at column i, with separate L multipliers.
    # Actually, simplest and fast: array of size n x (kl + ku + 1) shifted by row index,
    # where row i stores columns [i .. i + kl + ku] after eliminating columns < i.
    # Let's initialize a working list of lists: row[i] has length (kl + ku + 1),
    # initially holding columns [i - kl .. i + ku]? No, standard LAPACK DGBTRF layout:
    # For each row i, store a dict or list for cols [i .. min(n-1, i+kl+ku)]?
    # Even simpler and zero-bug: band[i] = list of length (kl + ku + 1) representing cols [i .. i + kl + ku],
    # wait: before step k, row i (for i in k..k+kl) has active entries in cols [k .. min(n-1, k+kl+ku)].
    # So we just keep a rolling window of kl+1 rows, OR keep full band of width 2*kl+ku+1!
    bw = 2 * kl + ku + 1
    off = kl  # col j in row i is at band[i][j - i + kl]? No, if we swap rows i and p, col j shifts!
    # So store band[i] as a dict? Dict is slower; better: store U[i] starting at col i (len kl+ku+1)
    # and during elimination at step k, active rows are k .. min(n-1, k+kl) with cols k .. min(n-1, k+kl+ku)!
    # Let's allocate active rows dynamically from entries!
    zero = mp.mpf(0)
    # Represent each row i as [0]*(kl + ku + 1) for cols [i .. i + kl + ku]?
    # Initially row i has cols [max(0,i-kl) .. min(n-1,i+ku)].
    # If we store A as list of dicts? Let's just use a flat list per row of size (kl + ku + 1)
    # shifted by col_start[i] = max(0, i - kl) -> NO, on swap col_start changes!
    # Actually, a rolling window of (kl + 1) dense rows of length (kl + ku + 1) is TINY and super fast!
    # At step k:
    #   window[0..m_win-1] holds rows k .. k + m_win - 1 at columns k .. k + kl + ku.
    #   Find pivot p in 0..m_win-1 maximizing |window[p][0]|.
    #   Swap window[0] and window[p], swap rhs1[k] and rhs1[k+p], rhs2[k] and rhs2[k+p].
    #   Save U_row[k] = window[0] (length <= kl + ku + 1, starting at col k).
    #   For r in 1..m_win-1:
    #       mult = window[r][0] / piv
    #       rhs1[k+r] -= mult * rhs1[k]
    #       rhs2[k+r] -= mult * rhs2[k]
    #       for c in 1..w-1: window[r][c-1] = window[r][c] - mult * window[0][c]
    #       window[r][w-1] = zero
    #   Shift window up by 1 and load row (k + kl + 1) at the bottom!
    # WAIT A SECOND! That rolling window is O(n * kl * (kl + ku)) with ZERO dict lookups and O(n*(kl+ku)) memory!!
    w = kl + ku + 1
    y1 = list(rhs1)
    y2 = list(rhs2)
    U_rows = [None] * n

    def load_row(r: int, col_base: int) -> list[mp.mpf]:
        arr = [zero] * w
        if r < n:
            for col, val in entries[r].items():
                idx = col - col_base
                if 0 <= idx < w:
                    arr[idx] = val
                elif val != zero:
                    raise RuntimeError(f"Bandwidth exceeded at ({r}, {col}), base={col_base}, w={w}")
        return arr

    # Initialize window with rows 0 .. min(n-1, kl), col_base = 0
    win = [load_row(r, 0) for r in range(min(n, kl + 1))]

    for k in range(n):
        m_win = len(win)
        # Partial pivoting
        piv_idx = 0
        piv_abs = abs(win[0][0])
        for r in range(1, m_win):
            av = abs(win[r][0])
            if av > piv_abs:
                piv_abs = av
                piv_idx = r
        if piv_abs == zero:
            raise RuntimeError(f"Zero pivot at k={k}")
        if piv_idx != 0:
            win[0], win[piv_idx] = win[piv_idx], win[0]
            y1[k], y1[k + piv_idx] = y1[k + piv_idx], y1[k]
            y2[k], y2[k + piv_idx] = y2[k + piv_idx], y2[k]

        piv_row = win[0]
        piv = piv_row[0]
        U_rows[k] = piv_row

        # Eliminate and shift columns left by 1 for remaining window rows
        next_win = []
        for r in range(1, m_win):
            row_r = win[r]
            mult = row_r[0] / piv
            if mult != zero:
                y1[k + r] -= mult * y1[k]
                y2[k + r] -= mult * y2[k]
                new_r = [row_r[c] - mult * piv_row[c] for c in range(1, w)]
            else:
                new_r = row_r[1:]
            new_r.append(zero)
            next_win.append(new_r)

        # Load next row k + kl + 1 with col_base = k + 1
        next_r = k + kl + 1
        if next_r < n:
            next_win.append(load_row(next_r, k + 1))
        win = next_win

    # Back-substitution for both rhs1 and rhs2
    x1 = [zero] * n
    x2 = [zero] * n
    for k in range(n - 1, -1, -1):
        u_row = U_rows[k]
        s1 = y1[k]
        s2 = y2[k]
        max_c = min(w, n - k)
        for c in range(1, max_c):
            uval = u_row[c]
            if uval != zero:
                s1 -= uval * x1[k + c]
                s2 -= uval * x2[k + c]
        inv_piv = mp.mpf(1) / u_row[0]
        x1[k] = s1 * inv_piv
        x2[k] = s2 * inv_piv
    return x1, x2


def newton_mpmath(m: int, psi_init, th_init, lam_init, dps: int = 85, max_iter: int = 12):
    mp.mp.dps = dps
    d = 2 * m + 1
    n_core = d + m  # psi (d) + th (m), bordered by lam (1)
    orig_to_fold, fold_to_orig = build_folded_permutation(m)

    psi = [mp.mpf(x) for x in psi_init]
    th = [mp.mpf(x) for x in th_init]
    lam = mp.mpf(lam_init)
    half = mp.mpf("0.5")
    one = mp.mpf(1)
    zero = mp.mpf(0)
    s_end = -one

    # Pre-check bandwidth once
    max_bw = 0

    for it in range(max_iter):
        c = [mp.cos(t) for t in th]
        s = [mp.sin(t) for t in th]
        a0 = [zero] * d
        for j in range(m):
            a0[2 * j] = c[j]
            a0[2 * j + 1] = -c[j]
        a0[2 * m] = s_end

        diag = [zero] * d
        for k in range(d):
            rk = d - 1 - k
            diag[k] = -one - half * (a0[k] + a0[rk]) - a0[k] * a0[rk]
        off = [zero] * (d - 1)
        for j in range(m):
            off[2 * j] = -half * s[j]
            off[2 * j + 1] = -half * s[m - 1 - j]

        F_orig = [zero] * n_core
        for k in range(d):
            val = (diag[k] - lam) * psi[k]
            if k > 0:
                val += off[k - 1] * psi[k - 1]
            if k < d - 1:
                val += off[k] * psi[k + 1]
            F_orig[k] = val

        p2 = [p * p for p in psi]
        d_a0 = [(p2[k] + p2[d - 1 - k]) * (-half - a0[d - 1 - k]) for k in range(d)]
        grad_c = [d_a0[2 * j] - d_a0[2 * j + 1] for j in range(m)]
        grad_s = [zero] * m
        for j in range(m):
            pe = psi[2 * j] * psi[2 * j + 1]
            r = m - 1 - j
            po = psi[2 * r + 1] * psi[2 * r + 2]
            grad_s[j] = -pe - po
        for j in range(m):
            F_orig[d + j] = -s[j] * grad_c[j] + c[j] * grad_s[j]

        g_norm = sum(p2) - one

        # Row scaling for F_th rows
        scales = [one] * n_core
        for j in range(m):
            k0, k1 = 2 * j, 2 * j + 1
            rk0, rk1 = d - 1 - k0, d - 1 - k1
            sv = p2[k0] + p2[k1] + p2[rk0] + p2[rk1]
            if sv > mp.mpf("1e-1000"):
                scales[d + j] = one / sv

        max_res = max(abs(F_orig[i] * scales[i]) for i in range(n_core))
        if abs(g_norm) > max_res:
            max_res = abs(g_norm)
        print(f"  [mp dps={dps}] iter {it:2d}: lam = {mp.nstr(lam, 60)}, max|F_sc| = {mp.nstr(max_res, 4)}")
        if max_res < mp.mpf(10) ** (-(dps - 10)):
            break

        # Assemble folded core matrix A (n_core x n_core) as list of dicts
        entries = [{} for _ in range(n_core)]

        def add_A(row_orig: int, col_orig: int, val: mp.mpf):
            nonlocal max_bw
            if val == zero:
                return
            rf = orig_to_fold[row_orig]
            cf = orig_to_fold[col_orig]
            bw_here = abs(rf - cf)
            if bw_here > max_bw:
                max_bw = bw_here
            row_d = entries[rf]
            row_d[cf] = row_d.get(cf, zero) + val

        # 1) dF_psi / dpsi
        for k in range(d):
            add_A(k, k, diag[k] - lam)
            if k > 0:
                add_A(k, k - 1, off[k - 1])
            if k < d - 1:
                add_A(k, k + 1, off[k])

        # 2) dF_psi / dth_j and simultaneously dF_th / dpsi = 2 * (dF_psi / dth_j)^T
        for j in range(m):
            col_j = {}
            for k, sign_c in [(2 * j, one), (2 * j + 1, -one)]:
                da = -sign_c * s[j]
                rk = d - 1 - k
                term = da * (-half - a0[rk])
                col_j[k] = col_j.get(k, zero) + term * psi[k]
                col_j[rk] = col_j.get(rk, zero) + term * psi[rk]
            doff = -half * c[j]
            col_j[2 * j] = col_j.get(2 * j, zero) + doff * psi[2 * j + 1]
            col_j[2 * j + 1] = col_j.get(2 * j + 1, zero) + doff * psi[2 * j]
            r = m - 1 - j
            ko = 2 * r + 1
            col_j[ko] = col_j.get(ko, zero) + doff * psi[ko + 1]
            col_j[ko + 1] = col_j.get(ko + 1, zero) + doff * psi[ko]

            sc_j = scales[d + j]
            for k, val in col_j.items():
                add_A(k, d + j, val)
                add_A(d + j, k, (2 * val) * sc_j)

            # dF_th / dth
            dg_self = -c[j] * grad_c[j] - s[j] * grad_s[j]
            for k, sgn_term in [(2 * j, one), (2 * j + 1, -one)]:
                rk = d - 1 - k
                if rk < 2 * m:
                    j2 = rk // 2
                    sgn_j2 = one if (rk % 2 == 0) else -one
                    dgc = sgn_term * (p2[k] + p2[rk]) * (sgn_j2 * s[j2])
                    if j2 == j:
                        dg_self += -s[j] * dgc
                    else:
                        add_A(d + j, d + j2, (-s[j] * dgc) * sc_j)
            add_A(d + j, d + j, dg_self * sc_j)

        # Build folded rhs1 = -F_sc, rhs2 = u (border column: -psi[k] on psi rows, 0 on th rows)
        rhs1 = [zero] * n_core
        rhs2 = [zero] * n_core
        for i in range(n_core):
            fi = orig_to_fold[i]
            rhs1[fi] = -F_orig[i] * scales[i]
            if i < d:
                rhs2[fi] = -psi[i]

        kl = max_bw
        ku = max_bw
        y1, y2 = banded_lu_solve_two_rhs(n_core, kl, ku, entries, rhs1, rhs2)

        # Border row v^T: 2 * psi[k] on psi cols
        v_y1 = zero
        v_y2 = zero
        for k in range(d):
            fk = orig_to_fold[k]
            vk = 2 * psi[k]
            v_y1 += vk * y1[fk]
            v_y2 += vk * y2[fk]
        dlam = (v_y1 + g_norm) / v_y2
        dx_fold = [y1[i] - dlam * y2[i] for i in range(n_core)]

        # Unfold update
        for k in range(d):
            psi[k] += dx_fold[orig_to_fold[k]]
        for j in range(m):
            th[j] += dx_fold[orig_to_fold[d + j]]
        lam += dlam

    return psi, th, lam


def best_rational_approx(x: mp.mpf, max_den: int) -> tuple[int, int]:
    """Continued fraction convergent of x with denominator <= max_den."""
    # Exact CF expansion using mpmath floor
    p_m2, p_m1 = 0, 1
    q_m2, q_m1 = 1, 0
    rem = x
    for _ in range(200):
        a = int(mp.floor(rem))
        p = a * p_m1 + p_m2
        q = a * q_m1 + q_m2
        if q > max_den:
            # Best semiconvergent or previous convergent
            return p_m1, q_m1
        p_m2, p_m1 = p_m1, p
        q_m2, q_m1 = q_m1, q
        frac = rem - a
        if frac == 0:
            break
        rem = mp.mpf(1) / frac
    return p_m1, q_m1


def build_exact_witness(m: int, psi: list[mp.mpf], th: list[mp.mpf], max_pyth_den: int, psi_scale_digits: int):
    """
    Convert converged (psi, th) into exact rational Pythagorean blocks (p, q, flip)
    and exact integer state amplitudes psi_int, then compute the EXACT rational
    Rayleigh quotient in pure Python Fraction (zero floats!).
    """
    d = 2 * m + 1
    blocks = []
    for j in range(m):
        # We want cos(th) = (q^2 - p^2)/(q^2 + p^2), sin(th) = 2pq/(q^2 + p^2)
        # That corresponds to p/q = tan(th / 2)!
        t = mp.tan(th[j] / 2)
        p, q = best_rational_approx(t, max_pyth_den)
        if q < 0:
            p, q = -p, -q
        if q == 0 and p == 0:
            p, q = 0, 1
        blocks.append([int(p), int(q), 0])

    # Scale psi to integers with psi_scale_digits digits
    scale = mp.mpf(10) ** psi_scale_digits
    psi_int = [int(mp.nint(x * scale)) for x in psi]

    # Exact rational evaluation of tridiagonal Rayleigh quotient in Fraction!
    c_q = []
    s_q = []
    for p, q, flip in blocks:
        den = q * q + p * p
        c_num = (p * p - q * q) if flip else (q * q - p * p)
        s_num = (-2 * p * q) if flip else (2 * p * q)
        c_q.append(Fraction(c_num, den))
        s_q.append(Fraction(s_num, den))

    a0 = [Fraction(0)] * d
    for j in range(m):
        a0[2 * j] = c_q[j]
        a0[2 * j + 1] = -c_q[j]
    a0[2 * m] = Fraction(-1, 1)

    half = Fraction(1, 2)
    numer = Fraction(0)
    denom = 0
    for k in range(d):
        pk = psi_int[k]
        denom += pk * pk
        rk = d - 1 - k
        diag_k = -1 - half * (a0[k] + a0[rk]) - a0[k] * a0[rk]
        numer += (pk * pk) * diag_k
    for j in range(m):
        # off[2j] = -1/2 * s_q[j]
        numer += 2 * psi_int[2 * j] * psi_int[2 * j + 1] * (-half * s_q[j])
        # off[2j+1] = -1/2 * s_q[m-1-j]
        numer += 2 * psi_int[2 * j + 1] * psi_int[2 * j + 2] * (-half * s_q[m - 1 - j])

    val_q = numer / Fraction(denom, 1)
    return blocks, psi_int, val_q


def main():
    out_dir = Path("/Users/ntiruviluamala/math-wave/physics_bell_i3322")
    out_dir.mkdir(parents=True, exist_ok=True)

    kg_str = "0.2508753845139765356173366109459512989013219739714764755"
    besevic_str = "0.2508753845139523"

    # Run at m = 250 (d = 501), m = 500 (d = 1001), m = 900 (d = 1801)
    results = []
    for m, dps, max_den, psi_dig in [
        (250, 50, 10**14, 28),
        (500, 65, 10**22, 42),
        (900, 85, 10**34, 65),
    ]:
        t0 = time.time()
        print(f"\n=== Solving d = {2*m+1} (m = {m}) at dps = {dps} ===")
        psi0, th0, lam0 = get_f64_seed(m)
        print(f"  f64 seed ready in {time.time()-t0:.2f}s (lam0 = {lam0:.16f})")
        t1 = time.time()
        psi_mp, th_mp, lam_mp = newton_mpmath(m, psi0, th0, lam0, dps=dps, max_iter=10)
        print(f"  mpmath Newton done in {time.time()-t1:.2f}s")
        t2 = time.time()
        blocks, psi_int, val_q = build_exact_witness(m, psi_mp, th_mp, max_den, psi_dig)
        mp.mp.dps = 85
        val_dec = mp.nstr(mp.mpf(val_q.numerator) / mp.mpf(val_q.denominator), 65)
        kg_mp = mp.mpf(kg_str)
        bes_mp = mp.mpf(besevic_str)
        val_mp = mp.mpf(val_q.numerator) / mp.mpf(val_q.denominator)
        print(f"  Exact Q Rayleigh quotient ({time.time()-t2:.2f}s):")
        print(f"    val_Q  = {val_dec}")
        print(f"    KG_55  = {kg_str}")
        print(f"    diff vs Besevic (d=501): {mp.nstr(val_mp - bes_mp, 6)}")
        print(f"    diff vs KG_55:           {mp.nstr(val_mp - kg_mp, 6)}")
        results.append((m, 2 * m + 1, blocks, psi_int, val_q, val_dec))

    # Save the best witness (d = 1801, m = 900)
    m, d, blocks, psi_int, val_q, val_dec = results[-1]
    witness = {
        "inequality": "Collins-Gisin I_3322 (symmetric +-1 correlation form)",
        "m": m,
        "hilbert_dim_local": d,
        "s_end": -1,
        "pythagorean_blocks": blocks,
        "psi_int": [str(x) for x in psi_int],
        "exact_value_decimal_65": val_dec,
        "certified_decimal_floor_60": val_dec[:62],
    }
    w_path = out_dir / "i3322_lower_d1801.json"
    w_bytes = json.dumps(witness, indent=2).encode("ascii")
    w_path.write_bytes(w_bytes)
    sha = hashlib.sha256(w_bytes).hexdigest()
    print(f"\nSaved {w_path} ({len(w_bytes)} bytes, sha256={sha})")


if __name__ == "__main__":
    main()
