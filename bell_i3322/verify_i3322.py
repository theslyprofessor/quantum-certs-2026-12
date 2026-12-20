#!/usr/bin/env python3
"""
Harness^2 Zero-Float Exact Rational Verifier for the Collins-Gisin I_3322
Bell Inequality Quantum Bounds.

Strictly zero floats, zero asserts, zero numpy/scipy/math imports.
Uses ONLY Python 3 standard library (ast, collections, copy, fractions,
hashlib, itertools, json, pathlib, sys, time) plus python-flint exact
rational matrices (flint.fmpq, flint.fmpq_mat) for fast exact Q congruence.

Verifies:
  1. AST self-audit (0 asserts, 0 float literals, 0 float() calls, 0 banned imports).
  2. SHA-256 cryptographic checksums against SHA256SUMS.
  3. Exact classical local bound == 0 over all 2^6 = 64 deterministic assignments.
  4. Exact rational d = 1801 finite-dimensional quantum strategy lower bound:
     - Explicit 1801 x 1801 sparse Fraction matrices A_0, A_1, A_2 (B_x = A_x),
     - Symmetry A_x^T = A_x and involution A_x^2 = I_1801 (equivalently projector
       P_x = (I + A_x)/2 satisfies P_x^T = P_x and P_x^2 = P_x) on every entry,
     - Exact unit-norm state Tr(rho) = 1,
     - Exact full tensor-product Rayleigh quotient Tr(W_I3322 * rho) in Q,
     - Exact comparison against claimed 60-digit lower bound, Besevic (2026) d=501
       witness, and Krohn-Grimberghe (2026) 55-digit truncated floor.
  5. Exact rational NPA Level 3 (N = 88) dual NC-SOS upper bound over C_qc:
     - Symmetry Z = Z^T in Q,
     - Invertibility of lower-triangular L_inv (strictly positive diagonal in Q),
     - Exact rational congruence M = L_inv * Z * L_inv^T in flint.fmpq_mat and
       strict diagonal dominance M_ii > sum_{j != i} |M_ij| for all i (Gershgorin
       certificate proving Z > 0),
     - Independent non-commutative *-algebra expansion of sum_{i,j} Z_ij u_i^dag u_j
       modulo A_i^2 = B_j^2 = 1, [A_i, B_j] = 0 with identically zero residual on
       every reduced word against beta_UB * 1 - I_3322^sym.
  6. 10 planted negative controls (each strictly rejected).
"""

import ast
from collections import defaultdict
import copy
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import sys
import time

import flint


class VerificationError(Exception):
    """Raised when any mathematical, cryptographic, or structural check fails."""


# Exact symmetric +-1 correlation form of the Collins-Gisin I_3322 Bell inequality:
#   I_3322^sym = -1 + (1/4) * (-A0 - A1 - B0 - B1
#                              - A0*B0 - A0*B1 - A0*B2
#                              - A1*B0 - A1*B1 + A1*B2
#                              - A2*B0 + A2*B1)
I3322_SYM_TERMS = (
    ((), Fraction(-1, 1)),
    (((0, 0),), Fraction(-1, 4)),
    (((0, 1),), Fraction(-1, 4)),
    (((1, 0),), Fraction(-1, 4)),
    (((1, 1),), Fraction(-1, 4)),
    (((0, 0), (1, 0)), Fraction(-1, 4)),
    (((0, 0), (1, 1)), Fraction(-1, 4)),
    (((0, 0), (1, 2)), Fraction(-1, 4)),
    (((0, 1), (1, 0)), Fraction(-1, 4)),
    (((0, 1), (1, 1)), Fraction(-1, 4)),
    (((0, 1), (1, 2)), Fraction(1, 4)),
    (((0, 2), (1, 0)), Fraction(-1, 4)),
    (((0, 2), (1, 1)), Fraction(1, 4)),
)

# Exact rational benchmark thresholds (zero floats)
CLAIMED_LB_Q = Fraction(
    250875384513976535617336610945951298901321973971476475582238,
    10**60,
)
BESEVIC_D501_LB_Q = Fraction(2508753845139523, 10**16)
KG_55_FLOOR_Q = Fraction(
    2508753845139765356173366109459512989013219739714764755,
    10**55,
)
CLAIMED_UB_Q = Fraction(250875658826, 10**12)
EXPECTED_CLASSICAL_MAX_Q = Fraction(0, 1)


def ast_audit_self(script_path: Path) -> dict:
    """Audit this verifier script's AST for zero asserts and zero uncertified floats."""
    src = script_path.read_text(encoding="ascii")
    tree = ast.parse(src, filename=str(script_path))
    banned_imports = {"numpy", "scipy", "math", "mpmath", "cvxpy", "torch"}
    n_asserts = 0
    n_float_literals = 0
    n_float_calls = 0
    found_banned = []

    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            n_asserts += 1
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            n_float_literals += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            n_float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in banned_imports:
                    found_banned.append(root)
        elif isinstance(node, ast.ImportFrom) and node.module:
            root = node.module.split(".")[0]
            if root in banned_imports:
                found_banned.append(root)

    if n_asserts != 0 or n_float_literals != 0 or n_float_calls != 0 or found_banned:
        raise VerificationError(
            f"AST audit failed: asserts={n_asserts}, float_literals={n_float_literals}, "
            f"float_calls={n_float_calls}, banned_imports={found_banned}"
        )
    return {
        "asserts": n_asserts,
        "float_literals": n_float_literals,
        "float_calls": n_float_calls,
        "banned_imports": found_banned,
    }


def verify_sha256sums(base_dir: Path, sums_text: str | None = None) -> int:
    """Verify SHA-256 digests of all files listed in SHA256SUMS."""
    if sums_text is None:
        sums_path = base_dir / "SHA256SUMS"
        if not sums_path.exists():
            raise VerificationError(f"Missing checksum file: {sums_path}")
        sums_text = sums_path.read_text(encoding="ascii")
    checked = 0
    for line in sums_text.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            raise VerificationError(f"Malformed SHA256SUMS line: {line}")
        expected_hash, rel_name = parts
        target = base_dir / rel_name.strip()
        if not target.exists():
            raise VerificationError(f"Missing target file: {target}")
        actual_hash = hashlib.sha256(target.read_bytes()).hexdigest()
        if actual_hash != expected_hash:
            raise VerificationError(
                f"SHA-256 mismatch for {target.name}: expected {expected_hash}, got {actual_hash}"
            )
        checked += 1
    if checked < 2:
        raise VerificationError(f"Expected at least 2 checksum entries, got {checked}")
    return checked


def verify_classical_bound(bell_terms=I3322_SYM_TERMS, expected_max: Fraction = EXPECTED_CLASSICAL_MAX_Q) -> Fraction:
    """Exhaustively compute the exact local classical maximum over all 64 +-1 assignments."""
    best = None
    for a0, a1, a2 in itertools.product((-1, 1), repeat=3):
        for b0, b1, b2 in itertools.product((-1, 1), repeat=3):
            vals = ((a0, a1, a2), (b0, b1, b2))
            total = Fraction(0, 1)
            for word, coeff in bell_terms:
                prod = 1
                for party, idx in word:
                    prod *= vals[party][idx]
                total += coeff * prod
            if best is None or total > best:
                best = total
    if best != expected_max:
        raise VerificationError(
            f"Classical local bound mismatch: computed {best}, expected {expected_max}"
        )
    return best


def build_lower_ops(data: dict) -> tuple[int, list[list[dict[int, Fraction]]], list[int], int]:
    """Construct sparse exact Fraction observables A_0, A_1, A_2 from Pythagorean blocks."""
    m = int(data["m"])
    d = int(data["hilbert_dim_local"])
    if d != 2 * m + 1:
        raise VerificationError(f"Dimension mismatch: d={d}, expected {2 * m + 1}")
    blocks = data["pythagorean_blocks"]
    psi_int = [int(x) for x in data["psi_int"]]
    s_end = int(data["s_end"])
    if s_end not in (-1, 1):
        raise VerificationError(f"Invalid s_end={s_end}, expected -1 or 1")
    if len(blocks) != m or len(psi_int) != d:
        raise VerificationError("Invalid block or state vector length")

    ops = [[{} for _ in range(d)] for _ in range(3)]
    for j, (p_raw, q_raw, flip_raw) in enumerate(blocks):
        p = int(p_raw)
        q = int(q_raw)
        flip = int(flip_raw)
        den = q * q + p * p
        if den <= 0:
            raise VerificationError(f"Non-positive Pythagorean denominator at block {j}")
        c_num = (p * p - q * q) if flip else (q * q - p * p)
        s_num = (-2 * p * q) if flip else (2 * p * q)
        c = Fraction(c_num, den)
        s = Fraction(s_num, den)
        if c * c + s * s != Fraction(1, 1):
            raise VerificationError(f"Pythagorean identity failed at block {j}")
        i0, i1 = 2 * j, 2 * j + 1
        ops[0][i0][i0] = c
        ops[0][i0][i1] = s
        ops[0][i1][i0] = s
        ops[0][i1][i1] = -c

        ops[1][i0][i0] = c
        ops[1][i0][i1] = -s
        ops[1][i1][i0] = -s
        ops[1][i1][i1] = -c

    ops[0][2 * m][2 * m] = Fraction(s_end, 1)
    ops[1][2 * m][2 * m] = Fraction(s_end, 1)
    ops[2][0][0] = Fraction(1, 1)
    for j in range(m):
        i0, i1 = 2 * j + 1, 2 * j + 2
        ops[2][i0][i1] = Fraction(1, 1)
        ops[2][i1][i0] = Fraction(1, 1)

    denom = sum(v * v for v in psi_int)
    return d, ops, psi_int, denom


def verify_lower_strategy_objects(
    d: int,
    ops: list[list[dict[int, Fraction]]],
    psi_int: list[int],
    claimed_denom: int,
    claimed_lb: Fraction,
    bell_terms=I3322_SYM_TERMS,
) -> Fraction:
    """
    Independently verify:
      - Exact symmetry A_x^T = A_x and involution A_x^2 = I_d (equivalently
        P_x = (I + A_x)/2 is an exact orthogonal projector P_x^T = P_x, P_x^2 = P_x),
      - Exact unit normalization Tr(rho) = sum(psi_k^2) / claimed_denom == 1,
      - Exact full tensor-product Rayleigh quotient Tr(W_I3322 * rho) >= claimed_lb.
    """
    # 1. Exact symmetry and involution (projector condition) on every entry
    for x in range(3):
        mat = ops[x]
        for i in range(d):
            for j, vij in mat[i].items():
                if mat[j].get(i, Fraction(0, 1)) != vij:
                    raise VerificationError(f"Symmetry failed for A_{x}[{i},{j}]")
            row_sq = defaultdict(Fraction)
            for k, vik in mat[i].items():
                for j, vkj in mat[k].items():
                    row_sq[j] += vik * vkj
            # Check diagonal == 1 and all off-diagonals == 0
            if row_sq.get(i, Fraction(0, 1)) != Fraction(1, 1):
                raise VerificationError(
                    f"Involution/projector diagonal failed for A_{x}^2[{i},{i}] = {row_sq.get(i, 0)}"
                )
            for j, val in row_sq.items():
                if j != i and val != Fraction(0, 1):
                    raise VerificationError(
                        f"Involution/projector off-diagonal failed for A_{x}^2[{i},{j}] = {val}"
                    )

    # 2. Exact unit-norm check: Tr(rho) == 1
    actual_denom = sum(v * v for v in psi_int)
    if actual_denom <= 0:
        raise VerificationError("Zero quantum state vector (norm^2 <= 0)")
    if claimed_denom != actual_denom:
        raise VerificationError(
            f"State normalization mismatch: Tr(rho) = {Fraction(actual_denom, claimed_denom)} != 1"
        )
    denom_q = Fraction(actual_denom, 1)

    # 3. Exact tensor-product Rayleigh quotient:
    #    |psi> = sum_{k=0}^{d-1} psi_int[k] |k, d-1-k>
    numer_q = Fraction(0, 1)
    for word, coeff in bell_terms:
        if len(word) == 0:
            exp_val = denom_q
        elif len(word) == 1 and word[0][0] == 0:
            ax = ops[word[0][1]]
            exp_val = sum(
                Fraction(psi_int[k] * psi_int[k], 1) * ax[k].get(k, Fraction(0, 1))
                for k in range(d)
            )
        elif len(word) == 1 and word[0][0] == 1:
            by = ops[word[0][1]]
            exp_val = sum(
                Fraction(psi_int[k] * psi_int[k], 1) * by[d - 1 - k].get(d - 1 - k, Fraction(0, 1))
                for k in range(d)
            )
        elif len(word) == 2:
            ax = ops[word[0][1]]
            by = ops[word[1][1]]
            exp_val = Fraction(0, 1)
            for k in range(d):
                rk = d - 1 - k
                pk = psi_int[k]
                for l, av in ax[k].items():
                    bv = by[rk].get(d - 1 - l, Fraction(0, 1))
                    if bv != 0:
                        exp_val += Fraction(pk * psi_int[l], 1) * av * bv
        else:
            raise VerificationError(f"Unsupported word length in Bell operator: {word}")
        numer_q += coeff * exp_val

    beta_lb = numer_q / denom_q
    if beta_lb < claimed_lb:
        raise VerificationError(
            f"Lower bound overclaimed: exact beta_lb < claimed_lb"
        )
    return beta_lb


def parse_word(text: str) -> tuple:
    if text == "1":
        return ()
    out = []
    for tok in text.split("*"):
        if tok.startswith("A"):
            out.append((0, int(tok[1:])))
        elif tok.startswith("B"):
            out.append((1, int(tok[1:])))
        else:
            raise VerificationError(f"Unexpected operator token: {tok}")
    return tuple(out)


def reduce_party(seq: list) -> list:
    stack = []
    for x in seq:
        if stack and stack[-1] == x:
            stack.pop()
        else:
            stack.append(x)
    return stack


def mul_word(w1: tuple, w2: tuple) -> tuple:
    a = reduce_party([l for l in w1 if l[0] == 0] + [l for l in w2 if l[0] == 0])
    b = reduce_party([l for l in w1 if l[0] == 1] + [l for l in w2 if l[0] == 1])
    return tuple(a + b)


def adj_word(w: tuple) -> tuple:
    a = list(reversed([l for l in w if l[0] == 0]))
    b = list(reversed([l for l in w if l[0] == 1]))
    return tuple(a + b)


def verify_upper_certificate_dict(
    cert: dict,
    claimed_ub: Fraction,
    bell_terms=I3322_SYM_TERMS,
) -> tuple[Fraction, int, flint.fmpq]:
    """
    Independently verify an exact rational NPA dual NC-SOS certificate over C_qc:
      - Z = Z^T in Q,
      - L_inv is lower triangular with strictly positive diagonal in Q,
      - M = L_inv * Z * L_inv^T is strictly diagonally dominant in exact flint.fmpq
        (proving Z > 0 via Gershgorin's Circle Theorem),
      - sum_{i,j} Z_ij u_i^dag u_j == beta_ub * 1 - I_3322^sym with ZERO residual
        across all reduced words,
      - beta_ub <= claimed_ub.
    """
    N = int(cert["basis_size"])
    basis = [parse_word(s) for s in cert["basis_words"]]
    if len(basis) != N:
        raise VerificationError(f"Basis size mismatch: {len(basis)} vs {N}")

    beta_ub = Fraction(int(cert["beta_ub_num"]), int(cert["beta_ub_den"]))
    if beta_ub > claimed_ub:
        raise VerificationError(
            f"Upper bound underclaimed: certificate beta_ub = {beta_ub} > claimed_ub = {claimed_ub}"
        )

    Z_raw = cert["Z_num_den"]
    if len(Z_raw) != N:
        raise VerificationError("Invalid Z row count")
    Z_q = []
    for i in range(N):
        if len(Z_raw[i]) != N:
            raise VerificationError(f"Invalid Z col count at row {i}")
        row = [Fraction(int(Z_raw[i][j][0]), int(Z_raw[i][j][1])) for j in range(N)]
        Z_q.append(row)

    # 1. Exact symmetry Z = Z^T
    for i in range(N):
        for j in range(i + 1, N):
            if Z_q[i][j] != Z_q[j][i]:
                raise VerificationError(f"Dual matrix Z not symmetric at ({i},{j})")

    # 2. Exact rational Gershgorin congruence M = L_inv * Z * L_inv^T > 0 in flint.fmpq
    d_linv = int(cert["Linv_scale"])
    if d_linv <= 0:
        raise VerificationError("Non-positive Linv_scale")
    linv_int = cert["Linv_int"]
    if len(linv_int) != N:
        raise VerificationError("Invalid Linv_int row count")

    linv_rows = []
    for i in range(N):
        if len(linv_int[i]) != i + 1:
            raise VerificationError(f"Invalid lower-triangular row length at row {i}")
        if int(linv_int[i][i]) <= 0:
            raise VerificationError(f"Non-positive diagonal in L_inv at ({i},{i})")
        row = [flint.fmpq(int(linv_int[i][j]), d_linv) for j in range(i + 1)] + [
            flint.fmpq(0, 1) for _ in range(N - 1 - i)
        ]
        linv_rows.append(row)

    Z_fmpq = flint.fmpq_mat(
        [[flint.fmpq(Z_q[i][j].numerator, Z_q[i][j].denominator) for j in range(N)] for i in range(N)]
    )
    Linv_fmpq = flint.fmpq_mat(linv_rows)
    M_fmpq = Linv_fmpq * Z_fmpq * Linv_fmpq.transpose()

    min_margin = None
    for i in range(N):
        diag_i = M_fmpq[i, i]
        off_sum = flint.fmpq(0, 1)
        for j in range(N):
            if j != i:
                v = M_fmpq[i, j]
                off_sum += v if v >= 0 else -v
        margin = diag_i - off_sum
        if margin <= 0:
            raise VerificationError(
                f"PSD Gershgorin check failed at row {i}: margin = {margin} <= 0"
            )
        if min_margin is None or margin < min_margin:
            min_margin = margin

    # 3. Exact non-commutative *-algebra word-by-word identity check
    expanded = defaultdict(Fraction)
    for i in range(N):
        ui_dag = adj_word(basis[i])
        for j in range(N):
            val = Z_q[i][j]
            if val != 0:
                w = mul_word(ui_dag, basis[j])
                expanded[w] += val

    expected = {}
    for w, c in bell_terms:
        expected[w] = expected.get(w, Fraction(0, 1)) - c
    expected[()] = expected.get((), Fraction(0, 1)) + beta_ub

    all_words = set(expanded.keys()) | set(expected.keys())
    for w in all_words:
        got = expanded.get(w, Fraction(0, 1))
        exp = expected.get(w, Fraction(0, 1))
        if got != exp:
            raise VerificationError(
                f"NC-SOS algebraic residual nonzero on word {w}: got {got}, expected {exp}"
            )

    return beta_ub, len(all_words), min_margin


def format_fraction_decimal(q: Fraction, digits: int) -> str:
    """Exact decimal truncation of a non-negative Fraction using pure integer division."""
    if q < 0:
        return "-" + format_fraction_decimal(-q, digits)
    scale = 10**digits
    scaled = (q.numerator * scale) // q.denominator
    int_part = scaled // scale
    frac_part = scaled % scale
    return f"{int_part}.{frac_part:0{digits}d}"


def run_negative_controls(
    base_dir: Path,
    lower_data: dict,
    upper_cert: dict,
    d: int,
    ops: list[list[dict[int, Fraction]]],
    psi_int: list[int],
    denom: int,
    beta_lb: Fraction,
    beta_ub: Fraction,
) -> list[tuple[str, bool, str]]:
    """Run >= 8 planted negative controls and confirm every single one is rejected."""
    results = []

    def check_reject(name: str, fn):
        try:
            fn()
        except VerificationError as exc:
            results.append((name, True, str(exc)))
            return
        raise VerificationError(f"Negative control '{name}' was NOT rejected!")

    # 1. non_projector_measurement: perturb A_0[0,0] so A_0^2 != I_d (P_0^2 != P_0)
    def nc_non_projector():
        bad_ops = copy.deepcopy(ops)
        bad_ops[0][0][0] = bad_ops[0][0][0] + Fraction(1, 10**6)
        verify_lower_strategy_objects(d, bad_ops, psi_int, denom, CLAIMED_LB_Q)

    check_reject("non_projector_measurement", nc_non_projector)

    # 2. non_unit_norm_state: tamper state norm denominator so Tr(rho) != 1
    def nc_non_unit_norm():
        verify_lower_strategy_objects(d, ops, psi_int, denom - 1, CLAIMED_LB_Q)

    check_reject("non_unit_norm_state", nc_non_unit_norm)

    # 3. non_psd_dual: shift Z[0,0] down by 1 so Z is indefinite (not PSD)
    def nc_non_psd_dual():
        bad_cert = copy.deepcopy(upper_cert)
        num0 = int(bad_cert["Z_num_den"][0][0][0])
        den0 = int(bad_cert["Z_num_den"][0][0][1])
        bad_cert["Z_num_den"][0][0] = [str(num0 - den0), str(den0)]
        verify_upper_certificate_dict(bad_cert, CLAIMED_UB_Q)

    check_reject("non_psd_dual", nc_non_psd_dual)

    # 4. overclaimed_lb: claim LB higher than exact Rayleigh quotient by +10^-60
    def nc_overclaimed_lb():
        verify_lower_strategy_objects(d, ops, psi_int, denom, beta_lb + Fraction(1, 10**60))

    check_reject("overclaimed_lb", nc_overclaimed_lb)

    # 5. underclaimed_ub: claim UB lower than certified beta_ub by -10^-12
    def nc_underclaimed_ub():
        verify_upper_certificate_dict(upper_cert, beta_ub - Fraction(1, 10**12))

    check_reject("underclaimed_ub", nc_underclaimed_ub)

    # 6. sign_flip_bell_coeff: flip sign of +A1*B2 -> -A1*B2 in Bell functional
    def nc_sign_flip_bell():
        bad_terms = tuple(
            (w, -c if w == ((0, 1), (1, 2)) else c) for w, c in I3322_SYM_TERMS
        )
        verify_upper_certificate_dict(upper_cert, CLAIMED_UB_Q, bell_terms=bad_terms)

    check_reject("sign_flip_bell_coeff", nc_sign_flip_bell)

    # 7. corrupt_sha256: flip 1 hex character in SHA256SUMS
    def nc_corrupt_sha256():
        good_sums = (base_dir / "SHA256SUMS").read_text(encoding="ascii")
        first_ch = "0" if good_sums[0] != "0" else "1"
        bad_sums = first_ch + good_sums[1:]
        verify_sha256sums(base_dir, sums_text=bad_sums)

    check_reject("corrupt_sha256", nc_corrupt_sha256)

    # 8. classical_bound_tamper: claim classical local bound is -1 instead of 0
    def nc_classical_tamper():
        verify_classical_bound(I3322_SYM_TERMS, expected_max=Fraction(-1, 1))

    check_reject("classical_bound_tamper", nc_classical_tamper)

    # 9. asymmetric_dual_matrix: break symmetry Z[0,1] != Z[1,0]
    def nc_asymmetric_dual():
        bad_cert = copy.deepcopy(upper_cert)
        num01 = int(bad_cert["Z_num_den"][0][1][0])
        den01 = int(bad_cert["Z_num_den"][0][1][1])
        bad_cert["Z_num_den"][0][1] = [str(num01 + den01), str(den01)]
        verify_upper_certificate_dict(bad_cert, CLAIMED_UB_Q)

    check_reject("asymmetric_dual_matrix", nc_asymmetric_dual)

    # 10. non_commuting_word_tamper: corrupt one basis word in NPA certificate
    def nc_word_tamper():
        bad_cert = copy.deepcopy(upper_cert)
        bad_cert["basis_words"][1] = "A2"
        verify_upper_certificate_dict(bad_cert, CLAIMED_UB_Q)

    check_reject("non_commuting_word_tamper", nc_word_tamper)

    return results


def main() -> int:
    t0 = time.monotonic()
    script_path = Path(__file__).resolve()
    base_dir = script_path.parent

    # 1. AST self-audit
    audit = ast_audit_self(script_path)
    print(
        f"[PASS] AST self-audit: asserts={audit['asserts']}, "
        f"float_literals={audit['float_literals']}, float_calls={audit['float_calls']}, "
        f"banned_imports={audit['banned_imports']}"
    )

    # 2. SHA-256 checksums
    n_files = verify_sha256sums(base_dir)
    print(f"[PASS] SHA-256 verified for {n_files} certificate files.")

    # 3. Classical local bound
    c_max = verify_classical_bound()
    print(f"[PASS] Classical local bound verified exhaustively over 64 assignments: max = {c_max}")

    # 4. Lower bound (d = 1801)
    t_lb = time.monotonic()
    lower_data = json.loads((base_dir / "i3322_lower_d1801.json").read_text(encoding="ascii"))
    d, ops, psi_int, denom = build_lower_ops(lower_data)
    beta_lb = verify_lower_strategy_objects(d, ops, psi_int, denom, CLAIMED_LB_Q)
    lb_dec62 = format_fraction_decimal(beta_lb, 62)
    beats_besevic = beta_lb > BESEVIC_D501_LB_Q
    beats_kg55 = beta_lb > KG_55_FLOOR_Q
    if not beats_besevic or not beats_kg55:
        raise VerificationError("Benchmark comparison unexpectedly failed")
    print(
        f"[PASS] Lower bound (d={d}, exact Q) verified in {int((time.monotonic() - t_lb) * 1000)} ms:\n"
        f"       beta_LB = {lb_dec62}...\n"
        f"       > Besevic (2026, d=501) 0.2508753845139523: {beats_besevic}\n"
        f"       > Krohn-Grimberghe (2026) 55-digit floor:   {beats_kg55}"
    )

    # 5. Upper bound (NPA Level 3, N = 88)
    t_ub = time.monotonic()
    upper_cert = json.loads((base_dir / "i3322_upper_npa3.json").read_text(encoding="ascii"))
    beta_ub, n_words, min_margin = verify_upper_certificate_dict(upper_cert, CLAIMED_UB_Q)
    ub_dec16 = format_fraction_decimal(beta_ub, 16)
    print(
        f"[PASS] Upper bound (NPA-3, N={upper_cert['basis_size']}, exact Q + Gershgorin) "
        f"verified in {int((time.monotonic() - t_ub) * 1000)} ms:\n"
        f"       beta_UB = {ub_dec16} (exact across {n_words} reduced words, 0 residual)\n"
        f"       min Gershgorin margin > 0: {min_margin > 0}"
    )

    # 6. Sandwich consistency
    if not (c_max < beta_lb < beta_ub):
        raise VerificationError("Sandwich ordering 0 < beta_lb < beta_ub violated")
    width = beta_ub - beta_lb
    print(
        f"[PASS] Two-sided quantum sandwich consistent: 0 < beta_LB < beta_UB "
        f"(width = {format_fraction_decimal(width, 12)}...)"
    )

    # 7. Planted negative controls
    t_nc = time.monotonic()
    nc_results = run_negative_controls(
        base_dir, lower_data, upper_cert, d, ops, psi_int, denom, beta_lb, beta_ub
    )
    print(
        f"[PASS] Negative controls: {len(nc_results)}/{len(nc_results)} rejected "
        f"in {int((time.monotonic() - t_nc) * 1000)} ms:"
    )
    for name, ok, msg in nc_results:
        short_msg = msg[:90] + ("..." if len(msg) > 90 else "")
        print(f"       - {name}: REJECTED ({short_msg})")

    total_ms = int((time.monotonic() - t0) * 1000)
    print(f"\nALL CHECKS PASSED in {total_ms} ms (0 asserts, 0 floats).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
