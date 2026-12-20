#!/usr/bin/env python3
"""
Harness^2 Zero-Float Exact Verifier for Quantum Stabilizer Codes [[n, k, d]]_2.
- Pure Python stdlib only.
- Self-AST-audited: 0 floats, 0 true divisions (ast.Div), 0 asserts (ast.Assert).
- Verifies exact SHA-256, symplectic commutativity, GF(2) stabilizer rank,
  canonical symplectic logical basis (X_L, Z_L), exact exhaustive minimum-distance
  lower bound (pure and degenerate), exact minimum-weight logical witness, and
  10 planted negative controls.
"""
import ast
import hashlib
import json
import os
import sys
import time


def self_ast_audit(script_path):
    """Audit this script's AST: require 0 floats, 0 ast.Div, 0 ast.Assert."""
    with open(script_path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=script_path)
    n_floats = 0
    n_div = 0
    n_assert = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            n_floats += 1
        elif isinstance(node, ast.Div):
            n_div += 1
        elif isinstance(node, ast.Assert):
            n_assert += 1
    ok = (n_floats == 0) and (n_div == 0) and (n_assert == 0)
    return ok, {
        "floats": n_floats,
        "true_divisions": n_div,
        "asserts": n_assert,
    }


def canonical_sha256(hx, hz):
    lines = []
    for i in range(len(hx)):
        left = "".join(str(b) for b in hx[i])
        right = "".join(str(b) for b in hz[i])
        lines.append(left + "|" + right)
    payload = "\n".join(lines).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def gf2_rank(rows, ncols):
    """Exact Gaussian elimination rank over GF(2) using Python big-int bitmasks."""
    basis = {}
    for r in rows:
        x = 0
        for c in range(ncols):
            if r[c]:
                x |= (1 << c)
        while x:
            lsb = x & -x
            if lsb in basis:
                x ^= basis[lsb]
            else:
                basis[lsb] = x
                break
    return len(basis)


def symp_dot(u, v, n):
    s = 0
    for q in range(n):
        s ^= (u[q] & v[n + q]) ^ (u[n + q] & v[q])
    return s


def pauli_weight(v, n):
    w = 0
    for q in range(n):
        if v[q] or v[n + q]:
            w += 1
    return w


def build_syndrome_tables(hx, hz, xl, zl, n):
    """Return (syn, lsyn) where syn[q][p] is r-bit stabilizer syndrome and
    lsyn[q][p] is 2k-bit logical syndrome for single-qubit Pauli p in {0:X, 1:Z, 2:Y}."""
    r = len(hx)
    k = len(xl)
    syn = []
    lsyn = []
    for q in range(n):
        sx = 0
        sz = 0
        for i in range(r):
            if hz[i][q]:
                sx |= (1 << i)
            if hx[i][q]:
                sz |= (1 << i)
        syn.append((sx, sz, sx ^ sz))

        lx = 0
        lz = 0
        for i in range(k):
            # X_q anticommutes with Z component of logical operator
            if xl[i][n + q]:
                lx |= (1 << (2 * i))
            if zl[i][n + q]:
                lx |= (1 << (2 * i + 1))
            # Z_q anticommutes with X component of logical operator
            if xl[i][q]:
                lz |= (1 << (2 * i))
            if zl[i][q]:
                lz |= (1 << (2 * i + 1))
        lsyn.append((lx, lz, lx ^ lz))
    return syn, lsyn


def check_distance_lower_bound(syn, lsyn, n, target_d, pure):
    """
    Exact exhaustive zero-symmetry proof that no v in C^perp \\ C has wt_Q(v) <= target_d - 1.
    Uses the exact syndrome collision theorem:
      Every nonzero Pauli v of weight <= w1 + w2 splits into v = u ^ w with
      wt_Q(u) <= w1, wt_Q(w) <= w2, u != w, and syn(u) == syn(w).
      For pure codes: any collision u != w violates d_pure >= target_d.
      For degenerate codes: a collision u != w violates d >= target_d iff
      lsyn(u) != lsyn(w) (i.e., u ^ w commutes with H but NOT with all logicals,
      meaning u ^ w in C^perp \\ C).
    Supports target_d in {5, 6, 7} (so w1 in {2, 3}, w2 in {2, 3}).
    """
    t = target_d - 1
    w1 = t // 2
    w2 = t - w1
    if w1 > 3 or w2 > 3:
        return False, "unsupported_target_d_for_exact_collision"

    # Build exact table of all Paulis of weight <= w1:
    # Map syn -> (lsyn, packed_pauli) for first representative.
    # For pure codes: any duplicate syn is an immediate violation.
    # For degenerate codes: all Paulis with same syn MUST have identical lsyn
    # (otherwise their XOR is in C^perp \ C of weight <= 2*w1 <= t!).
    tab = {0: (0, 0)}
    count_w1 = 1

    for i in range(n):
        for pi in range(3):
            s1 = syn[i][pi]
            l1 = lsyn[i][pi]
            p1 = (pi + 1) << (2 * i)
            count_w1 += 1
            if s1 in tab:
                if pure or tab[s1][0] != l1:
                    return False, "low_weight_logical_in_w1_table"
            else:
                tab[s1] = (l1, p1)

            if w1 < 2:
                continue
            for j in range(i + 1, n):
                for pj in range(3):
                    s2 = s1 ^ syn[j][pj]
                    l2 = l1 ^ lsyn[j][pj]
                    p2 = p1 | ((pj + 1) << (2 * j))
                    count_w1 += 1
                    if s2 in tab:
                        if pure or tab[s2][0] != l2:
                            return False, "low_weight_logical_in_w1_table"
                    else:
                        tab[s2] = (l2, p2)

                    if w1 < 3:
                        continue
                    for k in range(j + 1, n):
                        for pk in range(3):
                            s3 = s2 ^ syn[k][pk]
                            l3 = l2 ^ lsyn[k][pk]
                            p3 = p2 | ((pk + 1) << (2 * k))
                            count_w1 += 1
                            if s3 in tab:
                                if pure or tab[s3][0] != l3:
                                    return False, "low_weight_logical_in_w1_table"
                            else:
                                tab[s3] = (l3, p3)

    # If w2 == w1, every pair (u, w) with wt(u) <= w1, wt(w) <= w1 was ALREADY checked!
    if w2 == w1:
        return True, {"table_entries": count_w1, "distinct_syndromes": len(tab), "w2_probes": 0}

    # Otherwise w2 == w1 + 1 (specifically w1 == 2, w2 == 3 for target_d == 6):
    # Probe all exact weight-3 Paulis against tab (which holds all weight <= 2 Paulis).
    probes = 0
    if w2 == 3:
        for i in range(n):
            for pi in range(3):
                s1 = syn[i][pi]
                l1 = lsyn[i][pi]
                for j in range(i + 1, n):
                    for pj in range(3):
                        s2 = s1 ^ syn[j][pj]
                        l2 = l1 ^ lsyn[j][pj]
                        for k in range(j + 1, n):
                            for pk in range(3):
                                s3 = s2 ^ syn[k][pk]
                                probes += 1
                                if s3 in tab:
                                    l3 = l2 ^ lsyn[k][pk]
                                    if pure or tab[s3][0] != l3:
                                        return False, "low_weight_logical_in_w2_probe"
    return True, {"table_entries": count_w1, "distinct_syndromes": len(tab), "w2_probes": probes}


def verify_certificate(obj):
    """Verify a single quantum stabilizer code certificate dictionary."""
    required = ("n", "k", "d", "pure", "sha256", "H_X", "H_Z", "X_L", "Z_L", "min_weight_logical_witness")
    for key in required:
        if key not in obj:
            return False, "missing_field_" + key

    n = obj["n"]
    k = obj["k"]
    d = obj["d"]
    pure = obj["pure"]
    hx = obj["H_X"]
    hz = obj["H_Z"]
    xl = obj["X_L"]
    zl = obj["Z_L"]
    wit = obj["min_weight_logical_witness"]

    if not (isinstance(n, int) and isinstance(k, int) and isinstance(d, int)):
        return False, "non_integer_parameters"
    r = n - k
    if r <= 0 or k <= 0 or d <= 0:
        return False, "invalid_parameter_range"
    if len(hx) != r or len(hz) != r:
        return False, "wrong_stabilizer_row_count"

    # Check exact block length and binary entries
    for i in range(r):
        if len(hx[i]) != n or len(hz[i]) != n:
            return False, "wrong_block_length"
        for q in range(n):
            if hx[i][q] not in (0, 1) or hz[i][q] not in (0, 1):
                return False, "non_binary_entry"

    # Check exact SHA-256
    got_sha = canonical_sha256(hx, hz)
    if got_sha != obj["sha256"]:
        return False, "corrupt_sha256"

    # Check exact symplectic commutativity: H_X H_Z^T + H_Z H_X^T == 0 (mod 2)
    h_rows = [hx[i] + hz[i] for i in range(r)]
    for i in range(r):
        for j in range(i + 1, r):
            if symp_dot(h_rows[i], h_rows[j], n) != 0:
                return False, "non_commuting_stabilizers"

    # Check exact stabilizer rank == n - k
    rank_h = gf2_rank(h_rows, 2 * n)
    if rank_h != r:
        return False, "rank_deficient"

    # Check logical operator basis (X_L, Z_L)
    if len(xl) != k or len(zl) != k:
        return False, "wrong_logical_count"
    for i in range(k):
        if len(xl[i]) != 2 * n or len(zl[i]) != 2 * n:
            return False, "wrong_logical_length"
        for c in range(2 * n):
            if xl[i][c] not in (0, 1) or zl[i][c] not in (0, 1):
                return False, "non_binary_logical_entry"

    # Every logical commutes with every stabilizer
    for i in range(k):
        for j in range(r):
            if symp_dot(xl[i], h_rows[j], n) != 0 or symp_dot(zl[i], h_rows[j], n) != 0:
                return False, "logical_fails_stabilizer_commutation"

    # Canonical symplectic commutation among logicals
    for i in range(k):
        for j in range(k):
            if symp_dot(xl[i], xl[j], n) != 0 or symp_dot(zl[i], zl[j], n) != 0:
                return False, "invalid_logical_commutation"
            expected = 1 if i == j else 0
            if symp_dot(xl[i], zl[j], n) != expected:
                return False, "invalid_logical_commutation"

    # Full normalizer rank == n + k
    full_rank = gf2_rank(h_rows + xl + zl, 2 * n)
    if full_rank != n + k:
        return False, "logical_basis_rank_deficient"

    # Check exact minimum-weight logical witness (upper bound d <= d_claimed)
    if len(wit) != 2 * n:
        return False, "wrong_witness_length"
    for c in range(2 * n):
        if wit[c] not in (0, 1):
            return False, "non_binary_witness_entry"
    if pauli_weight(wit, n) != d:
        return False, "witness_wrong_weight"
    for j in range(r):
        if symp_dot(wit, h_rows[j], n) != 0:
            return False, "witness_not_in_normalizer"
    is_nontrivial = False
    for i in range(k):
        if symp_dot(wit, xl[i], n) != 0 or symp_dot(wit, zl[i], n) != 0:
            is_nontrivial = True
            break
    if not is_nontrivial:
        return False, "trivial_stabilizer_as_witness"

    # Check exact exhaustive minimum-distance lower bound (d >= d_claimed)
    syn, lsyn = build_syndrome_tables(hx, hz, xl, zl, n)
    ok_lb, info = check_distance_lower_bound(syn, lsyn, n, d, pure)
    if not ok_lb:
        return False, info

    return True, {
        "n": n,
        "k": k,
        "d": d,
        "pure": pure,
        "rank_H": rank_h,
        "rank_normalizer": full_rank,
        "sha256": got_sha,
        "distance_proof": info,
    }


def deep_copy_cert(obj):
    return json.loads(json.dumps(obj))


def run_negative_controls(base_cert):
    """Run 10 planted negative controls; every single one MUST be rejected."""
    controls = []

    # 1. non_commuting_stabilizers
    c1 = deep_copy_cert(base_cert)
    c1["H_X"][0][0] ^= 1
    c1["sha256"] = canonical_sha256(c1["H_X"], c1["H_Z"])
    controls.append(("non_commuting_stabilizers", c1, "non_commuting_stabilizers"))

    # 2. rank_deficient (replace last row with XOR of row 0 and row 1; still commutes!)
    c2 = deep_copy_cert(base_cert)
    r = len(c2["H_X"])
    n = c2["n"]
    c2["H_X"][r - 1] = [c2["H_X"][0][q] ^ c2["H_X"][1][q] for q in range(n)]
    c2["H_Z"][r - 1] = [c2["H_Z"][0][q] ^ c2["H_Z"][1][q] for q in range(n)]
    c2["sha256"] = canonical_sha256(c2["H_X"], c2["H_Z"])
    controls.append(("rank_deficient", c2, "rank_deficient"))

    # 3. planted_low_weight_logical (replace last stabilizer row with Z_0? No: construct
    #    a valid commuting full-rank code with a weight-1 logical by zeroing qubit 0 in all
    #    stabilizers? Easier: replace qubit 0 with isolated ancilla? Wait: take base_cert,
    #    keep all 22 stabilizers, add 1 isolated logical qubit (n -> n+1, k -> k+1) with
    #    X_{n}, Z_{n} as logicals of weight 1!)
    c3 = deep_copy_cert(base_cert)
    n3 = c3["n"] + 1
    c3["n"] = n3
    c3["k"] = c3["k"] + 1
    c3["H_X"] = [row + [0] for row in c3["H_X"]]
    c3["H_Z"] = [row + [0] for row in c3["H_Z"]]
    c3["X_L"] = [row[:n3 - 1] + [0] + row[n3 - 1:] + [0] for row in c3["X_L"]]
    c3["Z_L"] = [row[:n3 - 1] + [0] + row[n3 - 1:] + [0] for row in c3["Z_L"]]
    # Add weight-1 logical pair X_{n3-1}, Z_{n3-1}
    x_new = [0] * (2 * n3)
    x_new[n3 - 1] = 1
    z_new = [0] * (2 * n3)
    z_new[2 * n3 - 1] = 1
    c3["X_L"].append(x_new)
    c3["Z_L"].append(z_new)
    w_old = c3["min_weight_logical_witness"]
    c3["min_weight_logical_witness"] = w_old[:n3 - 1] + [0] + w_old[n3 - 1:] + [0]
    c3["sha256"] = canonical_sha256(c3["H_X"], c3["H_Z"])
    controls.append(("planted_low_weight_logical", c3, "low_weight_logical_in_w1_table"))

    # 4. overclaimed_d (claim d = 8 on [[33, 11, 7]]_2)
    c4 = deep_copy_cert(base_cert)
    c4["d"] = c4["d"] + 1
    controls.append(("overclaimed_d", c4, "witness_wrong_weight"))

    # 5. wrong_block_length
    c5 = deep_copy_cert(base_cert)
    c5["H_X"][0] = c5["H_X"][0][:-1]
    controls.append(("wrong_block_length", c5, "wrong_block_length"))

    # 6. corrupt_sha256
    c6 = deep_copy_cert(base_cert)
    first = "1" if c6["sha256"][0] == "0" else "0"
    c6["sha256"] = first + c6["sha256"][1:]
    controls.append(("corrupt_sha256", c6, "corrupt_sha256"))

    # 7. non_binary_entry
    c7 = deep_copy_cert(base_cert)
    c7["H_X"][0][0] = 2
    controls.append(("non_binary_entry", c7, "non_binary_entry"))

    # 8. invalid_logical_commutation (replace Z_L[0] with Z_L[1])
    c8 = deep_copy_cert(base_cert)
    c8["Z_L"][0] = c8["Z_L"][1][:]
    controls.append(("invalid_logical_commutation", c8, "invalid_logical_commutation"))

    # 9. trivial_stabilizer_as_witness (use stabilizer row 0 padded/exact if weight == d,
    #    or build a weight-d stabilizer? Even simpler: check row 0 XOR row 1? Wait:
    #    we need a stabilizer of weight == d, OR set d = weight(row 0) so witness_wrong_weight passes!)
    c9 = deep_copy_cert(base_cert)
    stab0 = c9["H_X"][0] + c9["H_Z"][0]
    c9["d"] = pauli_weight(stab0, c9["n"])
    c9["min_weight_logical_witness"] = stab0
    controls.append(("trivial_stabilizer_as_witness", c9, "trivial_stabilizer_as_witness"))

    # 10. logical_fails_stabilizer_commutation (flip 1 bit of X_L[0])
    c10 = deep_copy_cert(base_cert)
    c10["X_L"][0][0] ^= 1
    controls.append(("logical_fails_stabilizer_commutation", c10, "logical_fails_stabilizer_commutation"))

    all_rejected = True
    results = []
    for name, cert, expected_reason in controls:
        ok, reason = verify_certificate(cert)
        passed = (not ok) and (reason == expected_reason)
        if not passed:
            all_rejected = False
        results.append((name, passed, reason, expected_reason))
    return all_rejected, results


def main():
    t0 = time.perf_counter_ns()
    script_path = os.path.abspath(__file__)
    ast_ok, ast_stats = self_ast_audit(script_path)
    print("AST_AUDIT:", "PASS" if ast_ok else "FAIL", ast_stats)
    if not ast_ok:
        sys.exit(1)

    base_dir = os.path.dirname(script_path)
    cert_files = [
        os.path.join(base_dir, "record_33_11_7.json"),
        os.path.join(base_dir, "record_34_11_7.json"),
        os.path.join(base_dir, "record_55_33_6.json"),
        os.path.join(base_dir, "record_90_60_7.json"),
        os.path.join(base_dir, "record_99_67_7.json"),
        os.path.join(base_dir, "record_100_67_7.json"),
    ]
    if len(sys.argv) > 1:
        cert_files = sys.argv[1:]

    all_ok = True
    first_cert = None
    for path in cert_files:
        tc0 = time.perf_counter_ns()
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if first_cert is None:
            first_cert = obj
        ok, info = verify_certificate(obj)
        ms = (time.perf_counter_ns() - tc0) // 1000000
        print("VERIFY", obj.get("name", path), "PASS" if ok else "FAIL", "ms=" + str(ms), info)
        if not ok:
            all_ok = False

    neg_ok, neg_results = run_negative_controls(first_cert)
    print("NEGATIVE_CONTROLS:", "PASS" if neg_ok else "FAIL", "(" + str(len(neg_results)) + " controls)")
    for name, passed, got, exp in neg_results:
        print("  NEG", name, "PASS" if passed else "FAIL", "got=" + str(got), "expected=" + str(exp))
    if not neg_ok:
        all_ok = False

    total_ms = (time.perf_counter_ns() - t0) // 1000000
    print("OVERALL:", "PASS" if all_ok else "FAIL", "total_ms=" + str(total_ms))
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
