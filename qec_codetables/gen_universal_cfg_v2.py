#!/usr/bin/env python3
"""
v2 CRT config generator for qec_universal_v2.c:
Upgrades over v1:
  1. Allows zero-rank CRT components (r_u >= 0 for self-conj, r_i, r_j >= 0 for conj-pair),
     unlocking s < m (high-rate codes) and arbitrary s <= floor(n/2).
  2. Supports b in {0, 1, 2, 3, 4} for BOTH lam=1 (x-1) AND lam=2 (x-w for m%3==1, x-w^2 for m%3==2).
  3. Supports ell >= 2 (double-circulant / 2-QT / 2-QC) and small odd m in {3, 5, 7, 9, 11, 13, 15, 17, 21}.
"""
import os
import sys
sys.path.insert(0, "/Users/ntiruviluamala/math-wave/physics_qec_codetables")
from gen_crt_params import crt_idempotents, p_mul, p_divmod, p_adj
from gen_hunt_cfg import poly_to_code, code_to_poly, find_primitive_root

def get_units_v2(m, lam):
    """Return list of units:
      (kind=0, idx_i, idx_i, deg, border_eig) for self-conjugate
      (kind=1, idx_i, idx_j, deg, 0)          for conjugate pair
    where border_eig in {1, 2, 3} marks the linear self-conjugate factor (x - border_eig).
    """
    factors, idems, adj_map = crt_idempotents(m, lam)
    units = []
    for i in range(len(factors)):
        j = adj_map[i]
        deg = len(factors[i]) - 1
        if i == j:
            border_eig = 0
            if deg == 1 and factors[i][1] == 1:
                if lam == 1 and factors[i][0] == 1:
                    border_eig = 1
                elif lam == 2 and factors[i][0] in (2, 3):
                    border_eig = factors[i][0]
            units.append((0, i, i, deg, border_eig))
        elif i < j:
            units.append((1, i, j, deg, 0))
    return factors, idems, adj_map, units

def find_rank_assignment_v2(m, ell, b, lam, target_s, prefer_full=True):
    """Find a valid rank assignment for all CRT units achieving total GF(4)-rank target_s.
    When b > 0, requires a linear self-conjugate factor (border_eig > 0) with r >= b.
    """
    factors, idems, adj_map, units = get_units_v2(m, lam)
    has_border_unit = any(u[0] == 0 and u[4] > 0 for u in units)
    if b > 0 and not has_border_unit:
        return None

    unit_opts = []
    for kind, idx_i, idx_j, deg, border_eig in units:
        if kind == 0:
            bu = b if (b > 0 and border_eig > 0) else 0
            min_r = bu
            max_r = (ell + bu) // 2
            if min_r > max_r:
                return None
            opts = []
            for r_u in range(min_r, max_r + 1):
                opts.append((r_u * deg, (r_u, 0)))
            unit_opts.append(opts)
        else:
            opts = []
            # r_i >= 0, r_j >= 0, r_i + r_j <= ell
            for tot in range(0, ell + 1):
                ri = (tot + 1) // 2
                rj = tot - ri
                opts.append((tot * deg, (ri, rj)))
            unit_opts.append(opts)

    # DP to hit exact target_s; prefer fewer zero-rank units (higher symmetry / mixing) and smaller max_rank
    dp = {0: (0, 0, [])}  # s -> (zero_units_count, max_rank, path)
    for opts in unit_opts:
        ndp = {}
        for cur_s, (zcnt, mrank, path) in dp.items():
            for add_s, rpair in opts:
                ns = cur_s + add_s
                if ns > target_s:
                    continue
                nz = zcnt + (1 if (rpair[0] == 0 and rpair[1] == 0) else 0)
                nm = max(mrank, rpair[0], rpair[1])
                npath = path + [rpair]
                score = (nz, nm) if prefer_full else (nm, nz)
                if ns not in ndp:
                    ndp[ns] = (nz, nm, npath)
                else:
                    old_z, old_m, _ = ndp[ns]
                    old_score = (old_z, old_m) if prefer_full else (old_m, old_z)
                    if score < old_score:
                        ndp[ns] = (nz, nm, npath)
        dp = ndp
    if target_s not in dp:
        return None
    return factors, idems, adj_map, units, dp[target_s][2]

def write_universal_cfg_v2(path, m, ell, b, lam, target_s, target_d):
    res = find_rank_assignment_v2(m, ell, b, lam, target_s)
    if res is None:
        return False
    factors, idems, adj_map, units, ranks = res
    mod = [lam] + [0] * (m - 1) + [1]
    n = ell * m + b

    # Check max deg <= 6 (qsize <= 4096) so cfg stays small & fast
    for u in units:
        if u[3] > 6:
            return False

    with open(path, "w") as out:
        out.write(f"{n} {m} {ell} {b} {lam} {target_s} {target_d} {len(units)}\n")
        for u_idx, (kind, idx_i, idx_j, deg, border_eig) in enumerate(units):
            ri, rj = ranks[u_idx]
            fi = factors[idx_i]
            qsize = 4 ** deg
            if kind == 0:
                e = idems[idx_i]
                lifted = []
                norms = []
                norm_map = {}
                norm_list = []
                for code in range(qsize):
                    p = code_to_poly(code, deg)
                    pe = p_divmod(p_mul(p, e), mod)[1]
                    pe_pad = pe + [0] * (m - len(pe))
                    pe_adj = p_adj(pe, m, lam)
                    nv = p_divmod(p_mul(pe, pe_adj), mod)[1]
                    nv_key = tuple(nv + [0] * (m - len(nv)))
                    if nv_key not in norm_map:
                        norm_map[nv_key] = len(norm_list)
                        norm_list.append(nv_key)
                    lifted.append(pe_pad)
                    norms.append(norm_map[nv_key])
                n_norms = len(norm_list)
                norm_xor = [[0] * n_norms for _ in range(n_norms)]
                for x in range(n_norms):
                    for y in range(n_norms):
                        ck = tuple(norm_list[x][t] ^ norm_list[y][t] for t in range(m))
                        norm_xor[x][y] = norm_map[ck]
                e_pad = tuple(e + [0] * (m - len(e)))
                one_norm = norm_map[e_pad]
                buckets = [[] for _ in range(n_norms)]
                for eid, nid in enumerate(norms):
                    buckets[nid].append(eid)

                log_tab, exp_tab = find_primitive_root(fi, deg)
                conj_tab = []
                for code in range(qsize):
                    p = code_to_poly(code, deg)
                    pe = p_divmod(p_mul(p, e), mod)[1]
                    pe_adj = p_adj(pe, m, lam)
                    c_rem = p_divmod(pe_adj, fi)[1]
                    conj_tab.append(poly_to_code(c_rem, deg))
                assert conj_tab[1] == 1

                norm_field = [0] * n_norms
                for eid in range(qsize):
                    nid = norms[eid]
                    if eid == 0:
                        norm_field[nid] = 0
                    else:
                        ce = conj_tab[eid]
                        prod = exp_tab[(log_tab[eid] + log_tab[ce]) % (qsize - 1)]
                        norm_field[nid] = prod
                field_to_nid = [-1] * qsize
                for nid in range(n_norms):
                    field_to_nid[norm_field[nid]] = nid

                be_flag = border_eig if b > 0 else 0
                out.write(f"0 {be_flag} {ri} 0 {deg} {qsize} {n_norms} {one_norm}\n")
                for eid in range(qsize):
                    out.write(f"{norms[eid]} " + " ".join(map(str, lifted[eid])) + "\n")
                for x in range(n_norms):
                    out.write(" ".join(map(str, norm_xor[x])) + "\n")
                for nid in range(n_norms):
                    out.write(f"{len(buckets[nid])} " + " ".join(map(str, buckets[nid])) + "\n")
                out.write(" ".join(map(str, log_tab)) + "\n")
                out.write(" ".join(map(str, exp_tab)) + "\n")
                out.write(" ".join(map(str, conj_tab)) + "\n")
                out.write(" ".join(map(str, field_to_nid)) + "\n")
            else:
                ei = idems[idx_i]
                ej = idems[idx_j]
                log_tab, exp_tab = find_primitive_root(fi, deg)
                lifted_i, lifted_j, conj_to_i = [], [], []
                for code in range(qsize):
                    p = code_to_poly(code, deg)
                    pi = p_divmod(p_mul(p, ei), mod)[1]
                    pj = p_divmod(p_mul(p, ej), mod)[1]
                    lifted_i.append(pi + [0] * (m - len(pi)))
                    lifted_j.append(pj + [0] * (m - len(pj)))
                    pj_adj = p_adj(pj, m, lam)
                    c_rem = p_divmod(pj_adj, fi)[1]
                    conj_to_i.append(poly_to_code(c_rem, deg))
                assert conj_to_i[1] == 1
                i_to_conj = [0] * qsize
                for c in range(qsize):
                    i_to_conj[conj_to_i[c]] = c

                out.write(f"1 0 {ri} {rj} {deg} {qsize} 0 0\n")
                out.write(" ".join(map(str, log_tab)) + "\n")
                out.write(" ".join(map(str, exp_tab)) + "\n")
                out.write(" ".join(map(str, conj_to_i)) + "\n")
                out.write(" ".join(map(str, i_to_conj)) + "\n")
                for eid in range(qsize):
                    out.write(" ".join(map(str, lifted_i[eid])) + "\n")
                for eid in range(qsize):
                    out.write(" ".join(map(str, lifted_j[eid])) + "\n")
    return True
