#!/usr/bin/env python3
"""
NPA Level 3 (N = 88 monomials) Dual NC-SOS Upper Bound Solver & Exact Rational
Certifier for the Collins-Gisin I_3322 Bell Inequality over C_qc.

Solves the dual NPA Level 3 SDP using Clarabel, then projects the dual PSD
matrix Z onto the EXACT rational affine subspace:
    beta_UB * 1 - I_3322^sym == sum_{u, v} Z_{u,v} u^dag v
modulo A_i^2 = B_j^2 = 1, [A_i, B_j] = 0, and certifies Z > 0 via exact
rational LDL^T (every D_i > 0 in Q) AND exact zero-residual word expansion.
"""

import hashlib
import json
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np

# Exact symmetric correlation form of I_3322:
#   I_3322^sym = -1 + (1/4)*(-A0 - A1 - B0 - B1
#                            - A0B0 - A0B1 - A0B2
#                            - A1B0 - A1B1 + A1B2
#                            - A2B0 + A2B1)
I3322_TERMS = {
    (): Fraction(-1, 1),
    ((0, 0),): Fraction(-1, 4),
    ((0, 1),): Fraction(-1, 4),
    ((1, 0),): Fraction(-1, 4),
    ((1, 1),): Fraction(-1, 4),
    ((0, 0), (1, 0)): Fraction(-1, 4),
    ((0, 0), (1, 1)): Fraction(-1, 4),
    ((0, 0), (1, 2)): Fraction(-1, 4),
    ((0, 1), (1, 0)): Fraction(-1, 4),
    ((0, 1), (1, 1)): Fraction(-1, 4),
    ((0, 1), (1, 2)): Fraction(1, 4),
    ((0, 2), (1, 0)): Fraction(-1, 4),
    ((0, 2), (1, 1)): Fraction(1, 4),
}


def reduce_party(seq):
    stack = []
    for x in seq:
        if stack and stack[-1] == x:
            stack.pop()
        else:
            stack.append(x)
    return stack


def mul_word(w1, w2):
    a = reduce_party([l for l in w1 if l[0] == 0] + [l for l in w2 if l[0] == 0])
    b = reduce_party([l for l in w1 if l[0] == 1] + [l for l in w2 if l[0] == 1])
    return tuple(a + b)


def adj_word(w):
    a = list(reversed([l for l in w if l[0] == 0]))
    b = list(reversed([l for l in w if l[0] == 1]))
    return tuple(a + b)


def canon_sym_word(w):
    """Canonical representative of {w, w^dag} since Z is real symmetric."""
    wa = adj_word(w)
    return w if w <= wa else wa


def word_to_str(w):
    if not w:
        return "1"
    return "*".join(("A" if p == 0 else "B") + str(i) for p, i in w)


def generate_npa_basis(level: int):
    """Generate all reduced monomials of length <= level."""
    gens = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2)]
    basis = [()]
    seen = {()}
    frontier = [()]
    for _ in range(level):
        nxt = []
        for w in frontier:
            for g in gens:
                w2 = mul_word(w, (g,))
                if w2 not in seen:
                    seen.add(w2)
                    basis.append(w2)
                    nxt.append(w2)
        frontier = nxt
    return basis


def solve_and_certify_npa(level: int = 3):
    t0 = time.time()
    basis = generate_npa_basis(level)
    N = len(basis)
    print(f"NPA Level {level}: N = {N} basis monomials")

    # Map each pair (i, j) to canonical symmetric word w = canon(basis[i]^dag * basis[j])
    # Notice: for real symmetric Z, Z_{ij} u_i^dag u_j + Z_{ji} u_j^dag u_i = Z_{ij} (w + w^dag).
    # For a self-adjoint word w = w^dag, coefficient of w is sum_{u_i^dag u_j = w} Z_{ij}.
    # For a non-self-adjoint pair {w, w^dag}, since Z is symmetric, coeff(w) == coeff(w^dag)
    # automatically, and coeff(w) = sum_{u_i^dag u_j = w} Z_{ij}!
    # So matching EVERY canonical word w_c = canon(w) with exact equality guarantees
    # coeff(w) == coeff(w^dag) == target(w) for ALL reduced words!
    word_to_cells = defaultdict(list)
    for i in range(N):
        ui_dag = adj_word(basis[i])
        for j in range(N):
            w = mul_word(ui_dag, basis[j])
            wc = canon_sym_word(w)
            word_to_cells[wc].append((i, j))

    # Separate identity word () from non-identity canonical words
    non_id_words = sorted(w for w in word_to_cells if w != ())
    print(f"  Total canonical words: {len(word_to_cells)} (1 identity + {len(non_id_words)} non-identity)")

    # Solve the DUAL directly in CVXPY using a SINGLE vectorized sparse constraint!
    from scipy.sparse import coo_matrix

    Z = cp.Variable((N, N), symmetric=True)
    beta = cp.Variable()

    rows, cols, vals = [], [], []
    b_vec = np.zeros(len(non_id_words))
    for r_idx, wc in enumerate(non_id_words):
        cells = word_to_cells[wc]
        for i, j in cells:
            rows.append(r_idx)
            cols.append(i * N + j)
            vals.append(1.0)
        target = -float(I3322_TERMS.get(wc, Fraction(0)))
        if wc != adj_word(wc):
            target *= 2.0
        b_vec[r_idx] = target

    A_mat = coo_matrix((vals, (rows, cols)), shape=(len(non_id_words), N * N)).tocsc()
    id_cells = word_to_cells[()]
    id_vec = np.zeros(N * N)
    for i, j in id_cells:
        id_vec[i * N + j] += 1.0

    z_vec = cp.vec(Z, order="C")
    constraints = [
        Z >> 0,
        id_vec @ z_vec == beta - float(I3322_TERMS[()]),
        A_mat @ z_vec == b_vec,
    ]

    prob = cp.Problem(cp.Minimize(beta), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12, max_iter=500)
    print(f"  Clarabel status={prob.status}, beta_f64={beta.value:.15f}, time={time.time()-t0:.2f}s")

    Z_f64 = 0.5 * (Z.value + Z.value.T)
    eigs = np.linalg.eigvalsh(Z_f64)
    print(f"  Z_f64 min_eig={eigs[0]:.3e}, max_eig={eigs[-1]:.3e}")

    # Exact rational projection onto the affine subspace!
    # Scale to exact rational with denominator D_scale = 10^12, then project every
    # non-identity canonical word residual EXACTLY to 0 by distributing (-res / len(cells))
    # uniformly across its cells (which is symmetric because cells for wc is symmetric!).
    # Wait: check that cells for wc is symmetric: if (i,j) gives w, then (j,i) gives w^dag,
    # which has the SAME canonical representative wc! So adding delta to all (i,j) in cells
    # preserves Z = Z^T IDENTICALLY!
    D_scale = 10**12
    Z_q = [[Fraction(int(round(Z_f64[i, j] * D_scale)), D_scale) for j in range(N)] for i in range(N)]
    # Symmetrize exactly
    for i in range(N):
        for j in range(i + 1, N):
            avg = (Z_q[i][j] + Z_q[j][i]) / 2
            Z_q[i][j] = avg
            Z_q[j][i] = avg

    # Exact rational projection on all non-identity canonical words
    max_proj_delta = Fraction(0)
    for wc in non_id_words:
        cells = word_to_cells[wc]
        target_q = -I3322_TERMS.get(wc, Fraction(0))
        if wc != adj_word(wc):
            target_q *= 2
        cur = sum(Z_q[i][j] for i, j in cells)
        diff = target_q - cur
        if diff != 0:
            delta = diff / len(cells)
            if abs(delta) > max_proj_delta:
                max_proj_delta = abs(delta)
            for i, j in cells:
                Z_q[i][j] += delta

    print(f"  Exact rational projection done: max |delta| = {float(max_proj_delta):.3e}")

    # Shift Z_q by eps * I_N so it is strictly positive definite in Q!
    # Check float eigenvalues of projected Z_q to pick minimal eps
    Z_proj_f64 = np.array([[float(Z_q[i][j]) for j in range(N)] for i in range(N)])
    min_eig_proj = float(np.linalg.eigvalsh(Z_proj_f64)[0])
    print(f"  Projected Z_q min_eig (f64) = {min_eig_proj:.3e}")

    # Pick exact rational eps > max(0, -min_eig_proj) + safety margin
    eps_float = max(0.0, -min_eig_proj) + 1e-9
    eps_num = int(np.ceil(eps_float * 10**10))
    eps_q = Fraction(eps_num, 10**10)
    for i in range(N):
        Z_q[i][i] += eps_q

    # Compute exact rational beta_UB from the identity cells:
    # sum_{(i,j) in id_cells} Z_q[i][j] == beta_UB - I3322_TERMS[()] = beta_UB + 1
    id_sum = sum(Z_q[i][j] for i, j in id_cells)
    beta_ub_q = id_sum + I3322_TERMS[()]
    print(f"  Exact rational beta_UB = {float(beta_ub_q):.15f} (eps_q = {float(eps_q):.2e})")

    # Verify exact rational LDL^T (or Cholesky) using python-flint arb / exact Fraction!
    # Actually, let's compute exact rational LDL^T? Wait: for N=88, exact rational LDL^T
    # can have huge numerators/denominators! Instead, compute f64 Cholesky R (Z = R^T R),
    # or even better: compute exact rational Cholesky/LDL^T via python-flint `arb_mat`
    # rigorous ball-arithmetic Cholesky!
    # WAIT A SECOND! With `flint.arb_mat` at 256-bit precision, if `arb_mat.cholesky()` succeeds
    # on the EXACT rational matrix Z_q (converted to exact enclosing Arb balls), then Z_q > 0
    # is MATHEMATICALLY PROVED with ZERO floating-point trust!
    # Even better: we can ALSO check exact rational Gershgorin on L^{-1} Z_q L^{-T} (where L is
    # a rational approximate Cholesky factor)!
    # Let's check: if L_inv is an explicit rational lower-triangular matrix (rounded from f64
    # inv(chol(Z_q))), then M = L_inv @ Z_q @ L_inv^T is an EXACT rational matrix VERY close
    # to I_N! If M is STRICTLY DIAGONALLY DOMINANT in exact Q (M[i,i] > sum_{j!=i} |M[i,j]|
    # for every i = 0..N-1), then by Gershgorin's Circle Theorem M > 0 in Q, and since L_inv
    # is invertible (lower-triangular with strictly positive diagonal), Z_q = L_inv^{-1} M L_inv^{-T} > 0
    # IS PROVED 100% IN EXACT PURE-PYTHON RATIONAL ARITHMETIC (ZERO FLOATS, ZERO ARB NEEDED)!!
    t1 = time.time()
    Z_shift_f64 = np.array([[float(Z_q[i][j]) for j in range(N)] for i in range(N)])
    L_f64 = np.linalg.cholesky(Z_shift_f64)
    Linv_f64 = np.linalg.inv(L_f64)
    # Round Linv_f64 to exact rationals with denominator 10^8 (small, fast!)
    D_linv = 10**8
    Linv_q = [
        [Fraction(int(round(Linv_f64[i, j] * D_linv)), D_linv) if j <= i else Fraction(0) for j in range(N)]
        for i in range(N)
    ]
    # Check strictly positive diagonal of Linv_q
    assert all(Linv_q[i][i] > 0 for i in range(N))

    # Compute M = Linv_q @ Z_q @ Linv_q^T in exact Q? Let's test speed for N=88!
    # N=88 -> 88^3 = 681k Fraction ops, or better: use integer arithmetic with common denominators!
    # Common denominator of Z_q: lcm of denominators, wait: cells had /len(cells) so just use flint.fmpq_mat!
    import flint
    Z_fmpq = flint.fmpq_mat([[flint.fmpq(Z_q[i][j].numerator, Z_q[i][j].denominator) for j in range(N)] for i in range(N)])
    Linv_fmpq = flint.fmpq_mat([[flint.fmpq(Linv_q[i][j].numerator, Linv_q[i][j].denominator) for j in range(N)] for i in range(N)])
    M_fmpq = Linv_fmpq * Z_fmpq * Linv_fmpq.transpose()
    min_margin = None
    for i in range(N):
        diag_i = M_fmpq[i, i]
        off_sum = sum(abs(M_fmpq[i, j]) for j in range(N) if j != i)
        margin = diag_i - off_sum
        if min_margin is None or margin < min_margin:
            min_margin = margin
    print(f"  Exact Q Gershgorin congruence check ({time.time()-t1:.2f}s): min(M_ii - sum|M_ij|) = {float(min_margin):.6f} > 0? {min_margin > 0}")
    assert min_margin > 0, "Gershgorin check failed!"

    # Independently verify word-by-word exact equality of sum_{i,j} Z_q[i][j] u_i^dag u_j == beta_ub_q * 1 - I_3322
    expanded = defaultdict(Fraction)
    for i in range(N):
        ui_dag = adj_word(basis[i])
        for j in range(N):
            val = Z_q[i][j]
            if val != 0:
                w = mul_word(ui_dag, basis[j])
                expanded[w] += val

    expected = {w: -c for w, c in I3322_TERMS.items()}
    expected[()] = beta_ub_q - I3322_TERMS[()]
    all_words = set(expanded.keys()) | set(expected.keys())
    for w in all_words:
        if expanded.get(w, Fraction(0)) != expected.get(w, Fraction(0)):
            raise RuntimeError(f"Word mismatch on {w}: got {expanded.get(w, 0)}, expected {expected.get(w, 0)}")
    print(f"  Exact Q word-by-word NC-SOS identity verified across ALL {len(all_words)} reduced words with ZERO residual!")

    # Save certificate JSON
    out_dir = Path("/Users/ntiruviluamala/math-wave/physics_bell_i3322")
    cert = {
        "inequality": "Collins-Gisin I_3322 (symmetric +-1 correlation form)",
        "npa_level": level,
        "basis_size": N,
        "basis_words": [word_to_str(w) for w in basis],
        "beta_ub_num": str(beta_ub_q.numerator),
        "beta_ub_den": str(beta_ub_q.denominator),
        "beta_ub_decimal_16": f"{float(beta_ub_q):.16f}",
        "Z_num_den": [
            [[str(Z_q[i][j].numerator), str(Z_q[i][j].denominator)] for j in range(N)]
            for i in range(N)
        ],
        "Linv_scale": D_linv,
        "Linv_int": [
            [int(Linv_q[i][j] * D_linv) for j in range(i + 1)]
            for i in range(N)
        ],
    }
    out_path = out_dir / f"i3322_upper_npa{level}.json"
    raw = json.dumps(cert).encode("ascii")
    out_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    print(f"  Saved {out_path} ({len(raw)} bytes, sha256={sha})")


if __name__ == "__main__":
    solve_and_certify_npa(3)
