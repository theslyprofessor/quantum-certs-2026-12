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
import json
import os
import sys
import time


# GF(4) = {0, 1, 2=w, 3=w^2} with w^2 + w + 1 = 0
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

    t = d - 1
    w1 = t // 2
    w2 = t - w1
    if w1 > 3 or w2 > 3:
        return False, "unsupported_distance_for_exact_collision"

    if r > 24:
        # Zero-hashing Timsort exact syndrome collision proof for large r (e.g. r = 30, 32, 33)
        if w2 != w1:
            return False, "sorted_mode_requires_w1_eq_w2"
        if pure:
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
            dist_info = {"mode": "sorted_zero_hash_pure", "w1_checked": len(syns_list), "w2_probes": 0}
        else:
            # Degenerate code: pack (syn << shift) | qsyn as exact Python big-int and sort
            shift = 2 * k
            mask_q = (1 << shift) - 1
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
            for idx in range(1, len(packed)):
                prev_s = packed[idx - 1] >> shift
                cur_s = packed[idx] >> shift
                if prev_s == cur_s:
                    if (packed[idx - 1] & mask_q) != (packed[idx] & mask_q):
                        return False, "sorted_degenerate_nontrivial_logical"
                    collisions_in_c += 1
            dist_info = {
                "mode": "sorted_zero_hash_degenerate",
                "w1_checked": len(packed),
                "w2_probes": 0,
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
    paths = sys.argv[1:] if len(sys.argv) > 1 else [
        os.path.join(base, "record_33_11_7.json"),
        os.path.join(base, "record_34_11_7.json"),
        os.path.join(base, "record_55_33_6.json"),
        os.path.join(base, "record_90_60_7.json"),
        os.path.join(base, "record_99_67_7.json"),
        os.path.join(base, "record_100_67_7.json"),
    ]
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
