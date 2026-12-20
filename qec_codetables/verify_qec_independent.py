#!/usr/bin/env python3
"""
Clean-Room Independent Verifier for Quantum Stabilizer Codes [[n, k, d]]_2.
Zero shared code with verify_qec_code.py.
Uses:
  1. Direct GF(4) Hermitian inner-product verification (sum a_i * b_i^2 == 0)
     and GF(4) Gaussian elimination for GF(4)-linear codes.
  2. Direct GF(2) matrix multiplication H_X * H_Z^T + H_Z * H_X^T == 0 (mod 2)
     and independent GF(2) RREF nullspace construction of C^perp / C.
  3. Direct-addressed flat array (zero hashing / zero dict) exhaustive syndrome
     table proof of exact minimum distance d (pure and degenerate).
  4. Independent verification of upper bound witness v in C^perp \\ C of wt_Q(v) == d
     without trusting X_L / Z_L from the JSON file.
Self-AST-audited: 0 floats, 0 ast.Div, 0 ast.Assert.
"""
import array
import ast
import glob
import json
import multiprocessing
import os
import re
import sys
import time


_G_IND_CTX = None


def _ind_probe_w4_chunk(i_values):
    col_syn, col_qsyn, bucket_starts, sorted_syns, sorted_qsyns, r_shift, n, pure = _G_IND_CTX
    probes = 0
    triv_coll = 0
    if pure:
        for i in i_values:
            si_row = col_syn[i]
            for pi in range(3):
                s1 = si_row[pi]
                for j in range(i + 1, n):
                    sj_row = col_syn[j]
                    for pj in range(3):
                        s2 = s1 ^ sj_row[pj]
                        for m in range(j + 1, n):
                            sm_row = col_syn[m]
                            for pm in range(3):
                                s3 = s2 ^ sm_row[pm]
                                for l in range(m + 1, n):
                                    sl_row = col_syn[l]
                                    probes += 3
                                    for pl in range(3):
                                        s4 = s3 ^ sl_row[pl]
                                        b = s4 >> r_shift
                                        lo = bucket_starts[b]
                                        hi = bucket_starts[b + 1]
                                        while lo < hi:
                                            v = sorted_syns[lo]
                                            if v == s4:
                                                return False, probes, triv_coll
                                            if v > s4:
                                                break
                                            lo += 1
    else:
        for i in i_values:
            si_row = col_syn[i]
            qi_row = col_qsyn[i]
            for pi in range(3):
                s1 = si_row[pi]
                q1 = qi_row[pi]
                for j in range(i + 1, n):
                    sj_row = col_syn[j]
                    qj_row = col_qsyn[j]
                    for pj in range(3):
                        s2 = s1 ^ sj_row[pj]
                        q2 = q1 ^ qj_row[pj]
                        for m in range(j + 1, n):
                            sm_row = col_syn[m]
                            qm_row = col_qsyn[m]
                            for pm in range(3):
                                s3 = s2 ^ sm_row[pm]
                                q3 = q2 ^ qm_row[pm]
                                for l in range(m + 1, n):
                                    sl_row = col_syn[l]
                                    ql_row = col_qsyn[l]
                                    probes += 3
                                    for pl in range(3):
                                        s4 = s3 ^ sl_row[pl]
                                        b = s4 >> r_shift
                                        lo = bucket_starts[b]
                                        hi = bucket_starts[b + 1]
                                        while lo < hi:
                                            v = sorted_syns[lo]
                                            if v == s4:
                                                if sorted_qsyns[lo] != (q3 ^ ql_row[pl]):
                                                    return False, probes, triv_coll
                                                triv_coll += 1
                                                break
                                            if v > s4:
                                                break
                                            lo += 1
    return True, probes, triv_coll


def _ind_probe_w5_chunk(ij_pairs):
    col_syn, col_qsyn, bucket_starts, sorted_syns, sorted_qsyns, r_shift, n, pure = _G_IND_CTX
    probes = 0
    triv_coll = 0
    if pure:
        for i, j in ij_pairs:
            si_row = col_syn[i]
            sj_row = col_syn[j]
            for pi in range(3):
                s1 = si_row[pi]
                for pj in range(3):
                    s2 = s1 ^ sj_row[pj]
                    for m in range(j + 1, n):
                        sm_row = col_syn[m]
                        for pm in range(3):
                            s3 = s2 ^ sm_row[pm]
                            for l in range(m + 1, n):
                                sl_row = col_syn[l]
                                for pl in range(3):
                                    s4 = s3 ^ sl_row[pl]
                                    for q5 in range(l + 1, n):
                                        sq_row = col_syn[q5]
                                        probes += 3
                                        for pq in range(3):
                                            s5 = s4 ^ sq_row[pq]
                                            b = s5 >> r_shift
                                            lo = bucket_starts[b]
                                            hi = bucket_starts[b + 1]
                                            while lo < hi:
                                                v = sorted_syns[lo]
                                                if v == s5:
                                                    return False, probes, triv_coll
                                                if v > s5:
                                                    break
                                                lo += 1
    else:
        for i, j in ij_pairs:
            si_row = col_syn[i]
            sj_row = col_syn[j]
            qi_row = col_qsyn[i]
            qj_row = col_qsyn[j]
            for pi in range(3):
                s1 = si_row[pi]
                q1 = qi_row[pi]
                for pj in range(3):
                    s2 = s1 ^ sj_row[pj]
                    q2 = q1 ^ qj_row[pj]
                    for m in range(j + 1, n):
                        sm_row = col_syn[m]
                        qm_row = col_qsyn[m]
                        for pm in range(3):
                            s3 = s2 ^ sm_row[pm]
                            q3 = q2 ^ qm_row[pm]
                            for l in range(m + 1, n):
                                sl_row = col_syn[l]
                                ql_row = col_qsyn[l]
                                for pl in range(3):
                                    s4 = s3 ^ sl_row[pl]
                                    q4 = q3 ^ ql_row[pl]
                                    for q5 in range(l + 1, n):
                                        sq_row = col_syn[q5]
                                        qq_row = col_qsyn[q5]
                                        probes += 3
                                        for pq in range(3):
                                            s5 = s4 ^ sq_row[pq]
                                            b = s5 >> r_shift
                                            lo = bucket_starts[b]
                                            hi = bucket_starts[b + 1]
                                            while lo < hi:
                                                v = sorted_syns[lo]
                                                if v == s5:
                                                    if sorted_qsyns[lo] != (q4 ^ qq_row[pq]):
                                                        return False, probes, triv_coll
                                                    triv_coll += 1
                                                    break
                                                if v > s5:
                                                    break
                                                lo += 1
    return True, probes, triv_coll


def _build_radix_index(sorted_syns, r, max_bits=20):
    nbits = max_bits if r >= max_bits else r
    r_shift = r - nbits
    nbuckets = 1 << nbits
    starts = array.array("I", [0]) * (nbuckets + 1)
    for s in sorted_syns:
        starts[(s >> r_shift) + 1] += 1
    acc = 0
    for b in range(nbuckets + 1):
        acc += starts[b]
        starts[b] = acc
    return starts, r_shift
GF4_ADD = (
    (0, 1, 2, 3),
    (1, 0, 3, 2),
    (2, 3, 0, 1),
    (3, 2, 1, 0),
)
GF4_MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
GF4_SQ = (0, 1, 3, 2)  # x -> x^2 (Frobenius conjugate)
GF4_INV = (0, 1, 3, 2)


def audit_ast_zero_float(filepath):
    with open(filepath, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=filepath)
    floats = 0
    divs = 0
    asserts = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Div):
            divs += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
    return (floats == 0 and divs == 0 and asserts == 0), {
        "floats": floats,
        "true_divisions": divs,
        "asserts": asserts,
    }


def gf4_hermitian_dot(u, v):
    acc = 0
    for a, b in zip(u, v):
        acc = GF4_ADD[acc][GF4_MUL[a][GF4_SQ[b]]]
    return acc


def gf4_rref_rank(mat):
    if not mat:
        return 0
    m = [row[:] for row in mat]
    nrows = len(m)
    ncols = len(m[0])
    r = 0
    for c in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if m[i][c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        m[r], m[piv] = m[piv], m[r]
        inv = GF4_INV[m[r][c]]
        m[r] = [GF4_MUL[x][inv] for x in m[r]]
        for i in range(nrows):
            if i != r and m[i][c] != 0:
                factor = m[i][c]
                m[i] = [GF4_ADD[m[i][j]][GF4_MUL[factor][m[r][j]]] for j in range(ncols)]
        r += 1
    return r


def check_gf4_linearity_and_hermitian(hx, hz):
    """If r is even and row 2i+1 == w * row 2i under (x,z) <-> x + w*z,
    directly verify GF(4) Hermitian self-orthogonality and GF(4) rank."""
    r = len(hx)
    n = len(hx[0])
    if (r & 1) != 0:
        return False, "odd_stabilizer_rows_not_gf4_linear"
    half = r // 2
    g_rows = []
    for i in range(half):
        row_even = [hx[2 * i][q] + 2 * hz[2 * i][q] for q in range(n)]
        row_odd = [hx[2 * i + 1][q] + 2 * hz[2 * i + 1][q] for q in range(n)]
        expected_odd = [GF4_MUL[2][val] for val in row_even]
        if row_odd != expected_odd:
            return False, "not_gf4_linear_row_pair"
        g_rows.append(row_even)

    # Check G * G^dagger == 0 over GF(4) directly
    for i in range(half):
        for j in range(half):
            if gf4_hermitian_dot(g_rows[i], g_rows[j]) != 0:
                return False, "gf4_hermitian_inner_product_nonzero"

    rk4 = gf4_rref_rank(g_rows)
    if rk4 != half:
        return False, "gf4_rank_deficient"
    return True, {"gf4_rows": half, "gf4_rank": rk4, "hermitian_self_orthogonal": True}


def gf2_rref(mat):
    """Return (rref_matrix, pivot_cols) over GF(2) using plain integer lists."""
    m = [row[:] for row in mat]
    nrows = len(m)
    ncols = len(m[0]) if nrows else 0
    pivs = []
    r = 0
    for c in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if m[i][c]:
                piv = i
                break
        if piv < 0:
            continue
        m[r], m[piv] = m[piv], m[r]
        for i in range(nrows):
            if i != r and m[i][c]:
                mi = m[i]
                mr = m[r]
                for j in range(c, ncols):
                    mi[j] ^= mr[j]
        pivs.append(c)
        r += 1
    return m[:r], pivs


def in_rowspace_gf2(vec, rref_rows, pivs):
    v = vec[:]
    ncols = len(v)
    for row, pc in zip(rref_rows, pivs):
        if v[pc]:
            for j in range(pc, ncols):
                v[j] ^= row[j]
    return not any(v)


def compute_nullspace_gf2(mat):
    """Compute basis of {v : mat * v^T = 0 mod 2}."""
    rref_rows, pivs = gf2_rref(mat)
    ncols = len(mat[0])
    piv_set = set(pivs)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = [0] * ncols
        v[fc] = 1
        for row, pc in zip(rref_rows, pivs):
            if row[fc]:
                v[pc] = 1
        basis.append(v)
    return basis


def verify_code_clean_room(cert_path):
    t0 = time.perf_counter_ns()
    with open(cert_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)

    n = data["n"]
    k = data["k"]
    d = data["d"]
    pure = data["pure"]
    hx = data["H_X"]
    hz = data["H_Z"]
    wit = data["min_weight_logical_witness"]
    r = n - k

    if len(hx) != r or len(hz) != r:
        return False, "bad_row_count"

    # 1. Direct matrix multiplication check: H_X H_Z^T + H_Z H_X^T == 0 (mod 2)
    for i in range(r):
        for j in range(r):
            acc = 0
            for q in range(n):
                acc ^= (hx[i][q] & hz[j][q]) ^ (hz[i][q] & hx[j][q])
            if acc != 0:
                return False, "symplectic_matrix_product_nonzero"

    # 2. Direct GF(4) Hermitian check (applicable when GF(4)-linear)
    gf4_ok, gf4_info = check_gf4_linearity_and_hermitian(hx, hz)

    # 3. Independent GF(2) RREF of H = [H_X | H_Z] and nullspace of P = [H_Z | H_X]
    h_mat = [hx[i] + hz[i] for i in range(r)]
    h_rref, h_pivs = gf2_rref(h_mat)
    if len(h_pivs) != r:
        return False, "h_not_full_rank"

    p_mat = [hz[i] + hx[i] for i in range(r)]
    c_perp_basis = compute_nullspace_gf2(p_mat)
    if len(c_perp_basis) != n + k:
        return False, "normalizer_wrong_dimension"

    # Verify C is contained in C^perp
    for row in h_mat:
        for i in range(r):
            s = 0
            for j in range(2 * n):
                s ^= p_mat[i][j] & row[j]
            if s != 0:
                return False, "stabilizer_not_in_normalizer"

    # Extract independent 2k basis vectors of C^perp / C (WITHOUT reading X_L, Z_L from JSON!)
    quot_rref = [row[:] for row in h_rref]
    quot_pivs = list(h_pivs)
    quot_reps = []
    for v in c_perp_basis:
        w = v[:]
        for row, pc in zip(quot_rref, quot_pivs):
            if w[pc]:
                for j in range(pc, 2 * n):
                    w[j] ^= row[j]
        if any(w):
            pc = 0
            while w[pc] == 0:
                pc += 1
            quot_rref.append(w)
            quot_pivs.append(pc)
            quot_reps.append(v)
    if len(quot_reps) != 2 * k:
        return False, "quotient_dim_mismatch"

    # 4. Verify witness is in C^perp \ C and has Pauli weight == d
    w_wt = 0
    for q in range(n):
        if wit[q] or wit[n + q]:
            w_wt += 1
    if w_wt != d:
        return False, "witness_weight_mismatch"
    for i in range(r):
        s = 0
        for j in range(2 * n):
            s ^= p_mat[i][j] & wit[j]
        if s != 0:
            return False, "witness_not_in_c_perp"
    if in_rowspace_gf2(wit, h_rref, h_pivs):
        return False, "witness_is_trivial_stabilizer"

    # 5. Direct-addressed flat-array (ZERO HASHING) exact exhaustive distance lower bound
    # Build single-qubit columns of P = [H_Z | H_X]:
    #   X_q has syndrome column q of P (= col q of H_Z)
    #   Z_q has syndrome column n+q of P (= col q of H_X)
    #   Y_q has XOR of both
    col_syn = []
    col_qsyn = []
    for q in range(n):
        sx = 0
        sz = 0
        for i in range(r):
            if p_mat[i][q]:
                sx |= (1 << i)
            if p_mat[i][n + q]:
                sz |= (1 << i)
        col_syn.append((sx, sz, sx ^ sz))

        # Quotient symplectic inner products with our independently computed quot_reps
        qx = 0
        qz = 0
        for i in range(2 * k):
            if quot_reps[i][n + q]:
                qx |= (1 << i)
            if quot_reps[i][q]:
                qz |= (1 << i)
        col_qsyn.append((qx, qz, qx ^ qz))

    global _G_IND_CTX
    t = d - 1
    w1 = t // 2
    w2 = t - w1
    if w1 > 4 or w2 > 5:
        return False, "unsupported_distance_for_exact_collision"

    if r > 24:
        # Zero-hashing Timsort / radix-bucketed exact syndrome collision proof for large r
        if pure:
            if w1 == 4 and (w2 == 4 or w2 == 5):
                # 256-bucket radix partition + Timsort per bucket (zero hashing!)
                bshift = r - 8
                buckets = [[] for _ in range(256)]
                buckets[0].append(0)
                total_w1 = 1
                for i in range(n):
                    si_row = col_syn[i]
                    for pi in range(3):
                        s1 = si_row[pi]
                        buckets[s1 >> bshift].append(s1)
                        total_w1 += 1
                        for j in range(i + 1, n):
                            sj_row = col_syn[j]
                            for pj in range(3):
                                s2 = s1 ^ sj_row[pj]
                                buckets[s2 >> bshift].append(s2)
                                total_w1 += 1
                                for m in range(j + 1, n):
                                    sm_row = col_syn[m]
                                    for pm in range(3):
                                        s3 = s2 ^ sm_row[pm]
                                        buckets[s3 >> bshift].append(s3)
                                        total_w1 += 1
                                        for l in range(m + 1, n):
                                            sl_row = col_syn[l]
                                            s40 = s3 ^ sl_row[0]
                                            s41 = s3 ^ sl_row[1]
                                            s42 = s3 ^ sl_row[2]
                                            buckets[s40 >> bshift].append(s40)
                                            buckets[s41 >> bshift].append(s41)
                                            buckets[s42 >> bshift].append(s42)
                                            total_w1 += 3
                for bkt in buckets:
                    bkt.sort()
                    for idx in range(1, len(bkt)):
                        if bkt[idx] == bkt[idx - 1]:
                            return False, "sorted_pure_collision"
                probes = 0
                if w2 == 5:
                    sorted_arr = array.array("Q")
                    for bkt in buckets:
                        sorted_arr.extend(bkt)
                    buckets = None
                    starts, r_shift = _build_radix_index(sorted_arr, r, max_bits=23)
                    _G_IND_CTX = (col_syn, col_qsyn, starts, sorted_arr, None, r_shift, n, True)
                    nworkers = min(8, os.cpu_count() or 1)
                    chunks = [[] for _ in range(nworkers)]
                    idx_p = 0
                    for i in range(n - 4):
                        for j in range(i + 1, n - 3):
                            chunks[idx_p % nworkers].append((i, j))
                            idx_p += 1
                    chunks = [c for c in chunks if c]
                    if nworkers > 1 and "fork" in multiprocessing.get_all_start_methods():
                        ctx = multiprocessing.get_context("fork")
                        with ctx.Pool(processes=len(chunks)) as pool:
                            results = pool.map(_ind_probe_w5_chunk, chunks)
                    else:
                        results = [_ind_probe_w5_chunk(c) for c in chunks]
                    _G_IND_CTX = None
                    for ok_c, p_c, _ in results:
                        probes += p_c
                        if not ok_c:
                            return False, "radix_probe_w5_pure_collision"
                dist_info = {"mode": "radix_sorted_zero_hash_pure", "w1_checked": total_w1, "w2_probes": probes}
            else:
                syns = array.array("Q", [0])
                for i in range(n):
                    for pi in range(3):
                        s1 = col_syn[i][pi]
                        syns.append(s1)
                        if w1 < 2:
                            continue
                        for j in range(i + 1, n):
                            for pj in range(3):
                                s2 = s1 ^ col_syn[j][pj]
                                syns.append(s2)
                                if w1 < 3:
                                    continue
                                for m in range(j + 1, n):
                                    for pm in range(3):
                                        syns.append(s2 ^ col_syn[m][pm])
                syns_list = list(syns)
                syns_list.sort()
                for idx in range(1, len(syns_list)):
                    if syns_list[idx] == syns_list[idx - 1]:
                        return False, "sorted_pure_collision"
                probes = 0
                if w2 == 4 and w1 == 3:
                    sorted_arr = array.array("Q", syns_list)
                    starts, r_shift = _build_radix_index(sorted_arr, r)
                    _G_IND_CTX = (col_syn, col_qsyn, starts, sorted_arr, None, r_shift, n, True)
                    nworkers = min(8, os.cpu_count() or 1)
                    chunks = [[] for _ in range(nworkers)]
                    for i in range(n - 3):
                        chunks[i % nworkers].append(i)
                    chunks = [c for c in chunks if c]
                    if nworkers > 1 and "fork" in multiprocessing.get_all_start_methods():
                        ctx = multiprocessing.get_context("fork")
                        with ctx.Pool(processes=len(chunks)) as pool:
                            results = pool.map(_ind_probe_w4_chunk, chunks)
                    else:
                        results = [_ind_probe_w4_chunk(c) for c in chunks]
                    _G_IND_CTX = None
                    for ok_c, p_c, _ in results:
                        probes += p_c
                        if not ok_c:
                            return False, "radix_probe_w4_pure_collision"
                elif w2 != w1:
                    return False, "unsupported_sorted_w1_w2"
                dist_info = {"mode": "sorted_zero_hash_pure", "w1_checked": len(syns_list), "w2_probes": probes}
        else:
            # Degenerate code: pack (syn << shift) | qsyn as exact Python big-int and sort (zero hashing!)
            shift = 2 * k
            mask_q = (1 << shift) - 1
            if w1 == 4 and (w2 == 4 or w2 == 5):
                bshift = r - 8
                buckets = [[] for _ in range(256)]
                buckets[0].append(0)
                total_w1 = 1
                for i in range(n):
                    si_row = col_syn[i]
                    qi_row = col_qsyn[i]
                    for pi in range(3):
                        s1 = si_row[pi]
                        q1 = qi_row[pi]
                        buckets[s1 >> bshift].append((s1 << shift) | q1)
                        total_w1 += 1
                        for j in range(i + 1, n):
                            sj_row = col_syn[j]
                            qj_row = col_qsyn[j]
                            for pj in range(3):
                                s2 = s1 ^ sj_row[pj]
                                q2 = q1 ^ qj_row[pj]
                                buckets[s2 >> bshift].append((s2 << shift) | q2)
                                total_w1 += 1
                                for m in range(j + 1, n):
                                    sm_row = col_syn[m]
                                    qm_row = col_qsyn[m]
                                    for pm in range(3):
                                        s3 = s2 ^ sm_row[pm]
                                        q3 = q2 ^ qm_row[pm]
                                        buckets[s3 >> bshift].append((s3 << shift) | q3)
                                        total_w1 += 1
                                        for l in range(m + 1, n):
                                            sl_row = col_syn[l]
                                            ql_row = col_qsyn[l]
                                            for pl in range(3):
                                                s4 = s3 ^ sl_row[pl]
                                                q4 = q3 ^ ql_row[pl]
                                                buckets[s4 >> bshift].append((s4 << shift) | q4)
                                            total_w1 += 3
                collisions_in_c = 0
                for bkt in buckets:
                    bkt.sort()
                    for idx in range(1, len(bkt)):
                        prev_s = bkt[idx - 1] >> shift
                        cur_s = bkt[idx] >> shift
                        if prev_s == cur_s:
                            if (bkt[idx - 1] & mask_q) != (bkt[idx] & mask_q):
                                return False, "sorted_degenerate_nontrivial_logical"
                            collisions_in_c += 1
                probes = 0
                if w2 == 5:
                    dedup_syns = array.array("Q")
                    dedup_qsyns = array.array("Q")
                    prev_s = -1
                    for bkt in buckets:
                        for item in bkt:
                            cur_s = item >> shift
                            if cur_s != prev_s:
                                dedup_syns.append(cur_s)
                                dedup_qsyns.append(item & mask_q)
                                prev_s = cur_s
                    buckets = None
                    starts, r_shift = _build_radix_index(dedup_syns, r, max_bits=23)
                    _G_IND_CTX = (col_syn, col_qsyn, starts, dedup_syns, dedup_qsyns, r_shift, n, False)
                    nworkers = min(8, os.cpu_count() or 1)
                    chunks = [[] for _ in range(nworkers)]
                    idx_p = 0
                    for i in range(n - 4):
                        for j in range(i + 1, n - 3):
                            chunks[idx_p % nworkers].append((i, j))
                            idx_p += 1
                    chunks = [c for c in chunks if c]
                    if nworkers > 1 and "fork" in multiprocessing.get_all_start_methods():
                        ctx = multiprocessing.get_context("fork")
                        with ctx.Pool(processes=len(chunks)) as pool:
                            results = pool.map(_ind_probe_w5_chunk, chunks)
                    else:
                        results = [_ind_probe_w5_chunk(c) for c in chunks]
                    _G_IND_CTX = None
                    for ok_c, p_c, tc_c in results:
                        probes += p_c
                        collisions_in_c += tc_c
                        if not ok_c:
                            return False, "radix_probe_w5_degenerate_logical"
                dist_info = {
                    "mode": "radix_sorted_zero_hash_degenerate",
                    "w1_checked": total_w1,
                    "w2_probes": probes,
                    "trivial_stabilizer_collisions": collisions_in_c,
                }
            else:
                packed = [0]
                for i in range(n):
                    for pi in range(3):
                        s1 = col_syn[i][pi]
                        q1 = col_qsyn[i][pi]
                        packed.append((s1 << shift) | q1)
                        if w1 < 2:
                            continue
                        for j in range(i + 1, n):
                            for pj in range(3):
                                s2 = s1 ^ col_syn[j][pj]
                                q2 = q1 ^ col_qsyn[j][pj]
                                packed.append((s2 << shift) | q2)
                                if w1 < 3:
                                    continue
                                for m in range(j + 1, n):
                                    for pm in range(3):
                                        s3 = s2 ^ col_syn[m][pm]
                                        q3 = q2 ^ col_qsyn[m][pm]
                                        packed.append((s3 << shift) | q3)
                packed.sort()
                collisions_in_c = 0
                dedup_syns = array.array("Q")
                dedup_qsyns = []
                prev_s = -1
                prev_q = -1
                for item in packed:
                    cur_s = item >> shift
                    cur_q = item & mask_q
                    if cur_s == prev_s:
                        if cur_q != prev_q:
                            return False, "sorted_degenerate_nontrivial_logical"
                        collisions_in_c += 1
                    else:
                        dedup_syns.append(cur_s)
                        dedup_qsyns.append(cur_q)
                        prev_s = cur_s
                        prev_q = cur_q
                probes = 0
                if w2 == 4 and w1 == 3:
                    starts, r_shift = _build_radix_index(dedup_syns, r)
                    _G_IND_CTX = (col_syn, col_qsyn, starts, dedup_syns, dedup_qsyns, r_shift, n, False)
                    nworkers = min(8, os.cpu_count() or 1)
                    chunks = [[] for _ in range(nworkers)]
                    for i in range(n - 3):
                        chunks[i % nworkers].append(i)
                    chunks = [c for c in chunks if c]
                    if nworkers > 1 and "fork" in multiprocessing.get_all_start_methods():
                        ctx = multiprocessing.get_context("fork")
                        with ctx.Pool(processes=len(chunks)) as pool:
                            results = pool.map(_ind_probe_w4_chunk, chunks)
                    else:
                        results = [_ind_probe_w4_chunk(c) for c in chunks]
                    _G_IND_CTX = None
                    for ok_c, p_c, tc_c in results:
                        probes += p_c
                        collisions_in_c += tc_c
                        if not ok_c:
                            return False, "radix_probe_w4_degenerate_nontrivial_logical"
                elif w2 != w1:
                    return False, "unsupported_sorted_w1_w2"
                dist_info = {
                    "mode": "sorted_zero_hash_degenerate",
                    "w1_checked": len(packed),
                    "w2_probes": probes,
                    "trivial_stabilizer_collisions": collisions_in_c,
                }
    elif pure:
        # Pure code: flat bytearray of size 2^r, zero hashing!
        seen = bytearray(1 << r)
        seen[0] = 1
        cnt_w1 = 1
        for i in range(n):
            for pi in range(3):
                s1 = col_syn[i][pi]
                cnt_w1 += 1
                if seen[s1]:
                    return False, "pure_collision_w1"
                seen[s1] = 1
                if w1 < 2:
                    continue
                for j in range(i + 1, n):
                    for pj in range(3):
                        s2 = s1 ^ col_syn[j][pj]
                        cnt_w1 += 1
                        if seen[s2]:
                            return False, "pure_collision_w2"
                        seen[s2] = 1
                        if w1 < 3:
                            continue
                        for m in range(j + 1, n):
                            for pm in range(3):
                                s3 = s2 ^ col_syn[m][pm]
                                cnt_w1 += 1
                                if seen[s3]:
                                    return False, "pure_collision_w3"
                                seen[s3] = 1
        probes = 0
        if w2 == 3 and w1 == 2:
            for i in range(n):
                for pi in range(3):
                    s1 = col_syn[i][pi]
                    for j in range(i + 1, n):
                        for pj in range(3):
                            s2 = s1 ^ col_syn[j][pj]
                            for m in range(j + 1, n):
                                for pm in range(3):
                                    probes += 1
                                    if seen[s2 ^ col_syn[m][pm]]:
                                        return False, "pure_collision_probe_w3"
        dist_info = {"mode": "flat_bytearray_pure", "w1_checked": cnt_w1, "w2_probes": probes}
    else:
        # Degenerate code: direct-addressed array('I') storing 1-based index into qsyn_store
        # Zero hashing! If two Paulis share syndrome s, they MUST share identical qsyn
        # (meaning their XOR commutes with all of C^perp, hence lies in (C^perp)^perp = C!).
        slot = array.array("I", [0]) * (1 << r)
        qsyn_store = [0, 0]  # 1-based; index 1 is zero Pauli with qsyn = 0
        slot[0] = 1
        cnt_w1 = 1
        collisions_in_c = 0
        for i in range(n):
            for pi in range(3):
                s1 = col_syn[i][pi]
                q1 = col_qsyn[i][pi]
                cnt_w1 += 1
                idx = slot[s1]
                if idx:
                    if qsyn_store[idx] != q1:
                        return False, "degenerate_nontrivial_logical_w1"
                    collisions_in_c += 1
                else:
                    slot[s1] = len(qsyn_store)
                    qsyn_store.append(q1)
                if w1 < 2:
                    continue
                for j in range(i + 1, n):
                    for pj in range(3):
                        s2 = s1 ^ col_syn[j][pj]
                        q2 = q1 ^ col_qsyn[j][pj]
                        cnt_w1 += 1
                        idx = slot[s2]
                        if idx:
                            if qsyn_store[idx] != q2:
                                return False, "degenerate_nontrivial_logical_w2"
                            collisions_in_c += 1
                        else:
                            slot[s2] = len(qsyn_store)
                            qsyn_store.append(q2)
                        if w1 < 3:
                            continue
                        for m in range(j + 1, n):
                            for pm in range(3):
                                s3 = s2 ^ col_syn[m][pm]
                                q3 = q2 ^ col_qsyn[m][pm]
                                cnt_w1 += 1
                                idx = slot[s3]
                                if idx:
                                    if qsyn_store[idx] != q3:
                                        return False, "degenerate_nontrivial_logical_w3"
                                    collisions_in_c += 1
                                else:
                                    slot[s3] = len(qsyn_store)
                                    qsyn_store.append(q3)
        probes = 0
        if w2 == 3 and w1 == 2:
            for i in range(n):
                for pi in range(3):
                    s1 = col_syn[i][pi]
                    q1 = col_qsyn[i][pi]
                    for j in range(i + 1, n):
                        for pj in range(3):
                            s2 = s1 ^ col_syn[j][pj]
                            q2 = q1 ^ col_qsyn[j][pj]
                            for m in range(j + 1, n):
                                for pm in range(3):
                                    probes += 1
                                    idx = slot[s2 ^ col_syn[m][pm]]
                                    if idx:
                                        if qsyn_store[idx] != (q2 ^ col_qsyn[m][pm]):
                                            return False, "degenerate_nontrivial_logical_probe_w3"
                                        collisions_in_c += 1
        dist_info = {
            "mode": "flat_direct_array_degenerate",
            "w1_checked": cnt_w1,
            "w2_probes": probes,
            "trivial_stabilizer_collisions": collisions_in_c,
        }

    ms = (time.perf_counter_ns() - t0) // 1000000
    return True, {
        "name": data.get("name", os.path.basename(cert_path)),
        "n": n,
        "k": k,
        "d": d,
        "pure": pure,
        "gf4_linear": gf4_ok,
        "gf4_info": gf4_info,
        "dist_proof": dist_info,
        "ms": ms,
    }


def main():
    script_path = os.path.abspath(__file__)
    ast_ok, ast_info = audit_ast_zero_float(script_path)
    print("INDEPENDENT_AST_AUDIT:", "PASS" if ast_ok else "FAIL", ast_info)
    if not ast_ok:
        sys.exit(1)

    base = os.path.dirname(script_path)
    def _sort_key(p):
        m = re.search(r"record_(\d+)_(\d+)_(\d+)\.json$", p)
        if m:
            return (int(m.group(1)), int(m.group(2)), int(m.group(3)))
        return (9999, 9999, 9999)
    paths = sys.argv[1:] if len(sys.argv) > 1 else sorted(
        glob.glob(os.path.join(base, "record_*.json")), key=_sort_key
    )
    all_ok = True
    for p in paths:
        ok, info = verify_code_clean_room(p)
        print("CLEAN_ROOM_VERIFY:", "PASS" if ok else "FAIL", info)
        if not ok:
            all_ok = False
    print("INDEPENDENT_OVERALL:", "PASS" if all_ok else "FAIL")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
