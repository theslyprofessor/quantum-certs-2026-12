#!/usr/bin/env python3
"""
Generate exact CRT config files for qec_universal.c:
Supports 1-gen, 2-gen, ..., k-gen full-rank ell-QT / ell-QC codes with optional
b-column shift-invariant border (b in 0..3 for lam=1, b=0 for lam=2),
arbitrary self-conjugate ranks r_u in [1..floor((ell+b_u)/2)] and
arbitrary conjugate-pair ranks (r_i, r_j) with r_i>=1, r_j>=1, r_i+r_j<=ell.
"""
import os
import sys
sys.path.insert(0, "/Users/ntiruviluamala/math-wave/physics_qec_codetables")
from gen_crt_params import crt_idempotents, p_mul, p_divmod, p_adj
from gen_hunt_cfg import poly_to_code, code_to_poly, find_primitive_root

def get_units(m, lam):
    """Return list of units:
      (kind=0, idx_i, idx_i, deg, is_x1) for self-conjugate
      (kind=1, idx_i, idx_j, deg, 0)     for conjugate pair
    """
    factors, idems, adj_map = crt_idempotents(m, lam)
    units = []
    for i in range(len(factors)):
        j = adj_map[i]
        deg = len(factors[i]) - 1
        if i == j:
            # Check if factor is x - 1 = [1, 1]
            is_x1 = 1 if (lam == 1 and factors[i] == [1, 1]) else 0
            units.append((0, i, i, deg, is_x1))
        elif i < j:
            units.append((1, i, j, deg, 0))
    return factors, idems, adj_map, units

def find_rank_assignment(m, ell, b, lam, target_s):
    """Find a valid rank assignment for all CRT units achieving total GF(4)-rank target_s,
    with r_{x-1} >= max(1, b) when b > 0, and balanced ranks across units."""
    factors, idems, adj_map, units = get_units(m, lam)
    extra_needed = target_s - m
    if extra_needed < 0:
        return None
    # Build choices per unit:
    # For kind==0: r_u in [min_r .. max_r], extra = (r_u - 1) * deg
    # For kind==1: (r_i, r_j) with r_i>=1, r_j>=1, r_i+r_j<=ell, extra = (r_i + r_j - 2) * deg
    unit_opts = []
    for kind, idx_i, idx_j, deg, is_x1 in units:
        if kind == 0:
            bu = b if is_x1 else 0
            min_r = max(1, bu)
            max_r = (ell + bu) // 2
            if min_r > max_r:
                return None
            opts = []
            for r_u in range(min_r, max_r + 1):
                opts.append(((r_u - 1) * deg, (r_u, 0)))
            unit_opts.append(opts)
        else:
            opts = []
            for tot in range(2, ell + 1):
                ri = (tot + 1) // 2
                rj = tot - ri
                opts.append(((tot - 2) * deg, (ri, rj)))
            unit_opts.append(opts)

    # DP to hit exact extra_needed, preferring smaller max_rank
    dp = {0: []}
    for opts in unit_opts:
        ndp = {}
        for cur_s, path in dp.items():
            for add_s, rpair in opts:
                ns = cur_s + add_s
                if ns > extra_needed:
                    continue
                npath = path + [rpair]
                if ns not in ndp:
                    ndp[ns] = npath
                else:
                    # Prefer smaller max rank across units
                    old_max = max(max(p) for p in ndp[ns])
                    new_max = max(max(p) for p in npath)
                    if new_max < old_max:
                        ndp[ns] = npath
        dp = ndp
    if extra_needed not in dp:
        return None
    return factors, idems, adj_map, units, dp[extra_needed]

def write_universal_cfg(path, m, ell, b, lam, target_s, target_d):
    res = find_rank_assignment(m, ell, b, lam, target_s)
    if res is None:
        return False
    factors, idems, adj_map, units, ranks = res
    mod = [lam] + [0] * (m - 1) + [1]
    n = ell * m + b
    k = n - 2 * target_s

    with open(path, "w") as out:
        out.write(f"{n} {m} {ell} {b} {lam} {target_s} {target_d} {len(units)}\n")
        for u_idx, (kind, idx_i, idx_j, deg, is_x1) in enumerate(units):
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

                # norm_to_field[nid] = field element code of N(rep) in F_i (since norm(x) = x * conj(x) in F_i)
                # Verify norm consistency in F_i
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

                out.write(f"0 {is_x1} {ri} 0 {deg} {qsize} {n_norms} {one_norm}\n")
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
                # Also compute inverse of conj_to_i: i_to_conj[conj_to_i[c]] = c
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

if __name__ == "__main__":
    # Quick smoke test
    out_dir = "/Users/ntiruviluamala/math-wave/physics_qec_codetables/univ_cfgs"
    os.makedirs(out_dir, exist_ok=True)
    ok = write_universal_cfg(f"{out_dir}/test_34_12_7.txt", 11, 3, 1, 1, 11, 7)
    print("test_34_12_7:", ok)
    ok2 = write_universal_cfg(f"{out_dir}/test_75_39_8.txt", 15, 5, 0, 1, 18, 8)
    print("test_75_39_8:", ok2)
    ok3 = write_universal_cfg(f"{out_dir}/test_104_72_7.txt", 13, 8, 0, 1, 16, 7)
    print("test_104_72_7:", ok3)
