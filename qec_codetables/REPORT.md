# Quantum Stabilizer Code Records on Markus Grassl's CodeTables (`codetables.de`)

## 1. Executive Summary

We audited Markus Grassl's live quantum error-correcting code tables (`http://www.codetables.de/QECC/`, qubit table `q=4`, `n <= 100`, queried live on 2026-12-20) and discovered **six strictly new, formally verified qubit stabilizer code records** (4 direct pure `GF(4)`-linear quasi-twisted/quasi-cyclic constructions plus 2 ancilla extensions) that strictly beat the live `codetables.de` lower bounds:

| Code | Live `codetables.de` `[d_LB, d_UB]` | New Certified `d` | Gain | Type | Construction | Primary Verifier | Clean-Room Verifier |
| :--- | :---: | :---: | :---: | :--- | :--- | :---: | :---: |
| **`[[33, 11, 7]]_2`** | `[6, 8]` | **`7`** | `+1` | Pure | 1-gen 3-QT (`x^11 - w`), `s = 11` | `PASS` (39 ms) | `PASS` (13 ms) |
| **`[[34, 11, 7]]_2`** | `[6, 9]` | **`7`** | `+1` | Degenerate | 1-qubit ancilla extension (`Z_33`) of `[[33, 11, 7]]_2` | `PASS` (35 ms) | `PASS` (27 ms) |
| **`[[55, 33, 6]]_2`** | `[5, 8]` | **`6`** | `+1` | Pure | 1-gen 5-QT (`x^11 - w`), `s = 11` | `PASS` (56 ms) | `PASS` (45 ms) |
| **`[[90, 60, 7]]_2`** | `[6, 10]` | **`7`** | `+1` | Pure | 1-gen 6-QC (`x^15 - 1`), `s = 15` | `PASS` (1190 ms) | `PASS` (935 ms) |
| **`[[99, 67, 7]]_2`** | `[6, 10]` | **`7`** | `+1` | Pure | 2-gen 9-QT (`x^11 - w`), `s = 11 + 5` | `PASS` (1606 ms) | `PASS` (1864 ms) |
| **`[[100, 67, 7]]_2`** | `[6, 10]` | **`7`** | `+1` | Degenerate | 1-qubit ancilla extension (`Z_99`) of `[[99, 67, 7]]_2` | `PASS` (1620 ms) | `PASS` (2612 ms) |

All six codes pass two completely independent, zero-float, AST-audited pure Python stdlib verifiers:
1. Primary verifier [`verify_qec_code.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_qec_code.py): `AST_AUDIT PASS` (`0` floats, `0` true divisions, `0` asserts), `6/6` records `PASS`, `10/10` planted negative controls rejected, total runtime `4,564 ms`.
2. Clean-room independent verifier [`verify_qec_independent.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_qec_independent.py) (zero shared code): `INDEPENDENT_AST_AUDIT PASS` (`0` floats, `0` true divisions, `0` asserts), direct `GF(4)` Hermitian inner-product check `sum a_i * b_i^2 = 0` and `GF(4)` RREF rank for all 4 pure codes, direct `GF(2)` matrix multiplication `H_X H_Z^T + H_Z H_X^T = 0 (mod 2)`, independent `C^perp / C` quotient construction ignoring `X_L, Z_L` from the JSON, and zero-hashing exact exhaustive syndrome collision proofs (flat `bytearray`/`array('I')` for `r <= 24`, exact `Timsort` adjacent scan for `r > 24`), `6/6` records `PASS`.

**Submission status:** No email or public push has been sent. All artifacts and the Magma verification script [`verify_records_magma.m`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_records_magma.m) await Nakul's review before any submission to `codes@codetables.de`.

---

## 2. Live `codetables.de` Audit & Submission Conventions

Queried live from `http://www.codetables.de/` on 2026-12-20:
- **Submission address:** `codes@codetables.de` (from `contact.html` and `main.html`; Markus Grassl personal contact `grassl@codetables.de` for full bound files).
- **Preferred verification format:** `codetables.de/QECC.php` notes that all lower-bound codes are verified and constructed in **Magma** (`LinearCode` over `GF(4)` / `QuantumCode(C)`). Providing both a self-contained Magma script ([`verify_records_magma.m`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_records_magma.m)) with explicit `GF(4)` generator matrices (plus polynomial generators) and binary `[H_X | H_Z]` certificates matches Markus Grassl's workflow directly.
- **Canonical citation (`citation.php`):**
  > Markus Grassl, "Bounds on the minimum distance of linear codes and quantum codes." Online available at http://www.codetables.de. Accessed on 2026-12-20.
- **Live table verification (`QECC.php?q=4&n=N&k=K`):**
  - `[[33, 11]]_2`: live lower bound `6`, upper bound `8` (previous construction: extended from `[[30, 11, 6]]` cyclic code).
  - `[[34, 11]]_2`: live lower bound `6`, upper bound `9` (previous construction: extended from `[[30, 11, 6]]` cyclic code).
  - `[[55, 33]]_2`: live lower bound `5`, upper bound `8` (previous construction: derived from `[[58, 30, 6]]` quasi-cyclic code).
  - `[[90, 60]]_2`: live lower bound `6`, upper bound `10` (previous construction: subcode of `[[90, 61, 6]]`; note `[[90, 59, 7]]` is from Ezerman-Grassl-Ling-Ozbudak-Ozkaya 2024 and `[[91, 60, 7]]` is from Guan-Li-Lu-Yao, leaving `[[90, 60]]` at `6`).
  - `[[99, 67]]_2`: live lower bound `6`, upper bound `10` (previous construction: derived from `[[99, 66, 7]]`).
  - `[[100, 67]]_2`: live lower bound `6`, upper bound `10` (previous construction: derived from `[[99, 66, 7]]`).
- **Propagation check:** Standard quantum propagation rules (ancilla extension `[[n+1, k, d]]`, subcode `[[n, k-1, >=d]]`, pure puncturing `[[n-1, k+1, d-1]]`) were checked exhaustively against the live `n <= 100` table (plus `n = 101, 102` for `k = 67`). Exactly 2 propagated children (`[[34, 11, 7]]_2` and `[[100, 67, 7]]_2`) strictly beat live `codetables.de`.

---

## 3. Search Methodology & Poisson-Orbit Scaling Law

For a `GF(4)`-linear `ell`-quasi-twisted (`x^m - lam`) code of length `n = ell * m` and stabilizer rank `r = 2s`, low-weight dual codewords in `C^perp` occur in orbits of size `3m` under `GF(4)^*` scaling and cyclic/constacyclic shifts. The expected number of dual orbits of weight `< d` is:

`mu = (1 / (3m)) * (1 / 2^r) * sum_{w=1}^{d-1} C(n, w) * 3^w`

Sampling uniformly from the exact CRT Hermitian self-orthogonal manifold (avoiding partial-rank `s < m` single-block annihilators and enforcing `m >= d` so degree-1 idempotent factors cannot create weight `< d` dual words) succeeds with probability `~ exp(-mu)`.

Ranking all realizable 1-generator and 2-generator full-rank targets for `n <= 100`, `d <= 7`, `m >= d` by `mu` yielded 4 targets with `mu < 10`:

| Target | Ring & Rank | `mu` (`exp(mu)`) | Trials | Wall Time | Result | Live `codetables.de` |
| :--- | :--- | :---: | :---: | :---: | :--- | :---: |
| `[[99, 67, >=7]]_2` | `9 x 11`, `x^11 - w`, 2-gen (`s=11+5`) | `5.89` (`360`) | `1,339` | `2.496 s` | **FOUND (`d = 7`)** | `[6, 10]` (**+1**) |
| `[[33, 11, >=7]]_2` | `3 x 11`, `x^11 - w`, 1-gen (`s=11`) | `6.28` (`531`) | `511` | `0.011 s` | **FOUND (`d = 7`)** | `[6, 8]` (**+1**) |
| `[[55, 33, >=6]]_2` | `5 x 11`, `x^11 - w`, 1-gen (`s=11`) | `6.31` (`551`) | `369` | `0.034 s` | **FOUND (`d = 6`)** | `[5, 8]` (**+1**) |
| `[[90, 60, >=7]]_2` | `6 x 15`, `x^15 - 1`, 1-gen (`s=15`) | `9.62` (`15,048`) | `9,139` | `9.394 s` | **FOUND (`d = 7`)** | `[6, 10]` (**+1**) |
| `[[54, 28, >=7]]_2` | `6 x 9`, `x^9 - 1`, 2-gen (`s=9+4`) | `10.83` (`50,499`) | `150,008` | `25.115 s` | `NOT_FOUND` | `[6, 9]` |
| `[[45, 25, >=6]]_2` | `5 x 9`, `x^9 - 1`, 2-gen (`s=9+1`) | `10.93` (`55,635`) | `150,008` | `15.203 s` | `NOT_FOUND` | `[5, 7]` |
| `[[35, 21, >=5]]_2` | `5 x 7`, `x^7 - 1/w`, 1-gen (`s=7`) | `12.86` (`383,134`) | `3,000,016` | `8.098 s` | `NOT_FOUND` | `[4, 5]` |

All 4 targets with `mu < 10` were found, yielding 4 direct pure records and 2 ancilla-extension records (6 total).

---

## 4. Certified Record Specifications

In `GF(4) = {0, 1, 2=w, 3=w^2}` with `w^2 + w + 1 = 0`, mapping `0 -> (0,0) (I)`, `1 -> (1,0) (X)`, `2 -> (0,1) (Z)`, `3 -> (1,1) (Y)`:

### 4.1 `[[33, 11, 7]]_2` (Pure, beats live `[6, 8]`)
- **Certificate:** [`record_33_11_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_33_11_7.json)
- **SHA-256 (`H_X | H_Z`):** `e4d0b13990e49d65308ceadc3c43c8841f14c639b79d04751ad5736869ffdd8f`
- **Generator** in `(GF(4)[x]/(x^11 - w))^3`:
  - `a_0 = [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  - `a_1 = [2, 2, 1, 2, 2, 0, 0, 1, 1, 2, 3]`
  - `a_2 = [1, 1, 2, 0, 1, 2, 2, 0, 1, 0, 2]`
- **Exact Distance Proof:** All `152,164` Paulis of weight `<= 3` have pairwise distinct 22-bit syndromes (`d_pure >= 7`). Weight-7 witness: `Y_4 X_10 Y_11 X_16 X_17 X_19 X_20`.

### 4.2 `[[34, 11, 7]]_2` (Degenerate extension, beats live `[6, 9]`)
- **Certificate:** [`record_34_11_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_34_11_7.json)
- **SHA-256 (`H_X | H_Z`):** `9f966e6bfa08cb3a6376fd5fb112142348c28679fb55e2c49b6982f2efa69ead`
- **Construction:** Extend `[[33, 11, 7]]_2` by 1 ancilla qubit (`q = 33`) stabilized by `Z_33`.
- **Exact Distance Proof:** Across all `166,720` weight `<= 3` Paulis (`157,016` distinct syndromes), all `9,704` collisions lie in `C` (`d >= 7`). Weight-7 witness: `Y_4 X_10 Y_11 X_16 X_17 X_19 X_20`.

### 4.3 `[[55, 33, 6]]_2` (Pure, beats live `[5, 8]`)
- **Certificate:** [`record_55_33_6.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_55_33_6.json)
- **SHA-256 (`H_X | H_Z`):** `db7b1fd0c15c80b0d445ef27d41e7611fc746a356b775e9fa2cca4f55a2a20d3`
- **Generator** in `(GF(4)[x]/(x^11 - w))^5`:
  - `a_0 = [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  - `a_1 = [0, 0, 3, 3, 2, 3, 2, 2, 0, 0, 1]`
  - `a_2 = [1, 0, 1, 1, 2, 0, 1, 3, 1, 1, 1]`
  - `a_3 = [2, 3, 1, 2, 3, 0, 1, 1, 0, 1, 1]`
  - `a_4 = [1, 2, 0, 3, 1, 3, 2, 2, 2, 2, 2]`
- **Exact Distance Proof:** All `13,531` weight `<= 2` Paulis have pairwise distinct 22-bit syndromes and all `708,345` weight-3 probes have zero collisions (`d_pure >= 6`). Weight-6 witness: `Z_7 Z_10 Y_14 X_27 X_28 Z_41`.

### 4.4 `[[90, 60, 7]]_2` (Pure, beats live `[6, 10]`)
- **Certificate:** [`record_90_60_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_90_60_7.json)
- **SHA-256 (`H_X | H_Z`):** `6d5f80f44ec2d1f5127810e9bad49e477dec5d01101de1069073a2a3fea58179`
- **Generator** in `(GF(4)[x]/(x^15 - 1))^6`:
  - `a_0 = [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  - `a_1 = [0, 0, 0, 2, 1, 0, 2, 1, 3, 0, 2, 0, 0, 3, 0]`
  - `a_2 = [1, 3, 0, 1, 3, 1, 1, 1, 1, 1, 0, 1, 0, 3, 1]`
  - `a_3 = [2, 0, 1, 1, 1, 2, 0, 3, 3, 0, 0, 0, 1, 2, 2]`
  - `a_4 = [0, 1, 1, 0, 3, 1, 1, 1, 3, 2, 1, 1, 1, 2, 1]`
  - `a_5 = [1, 1, 3, 1, 2, 1, 3, 3, 0, 2, 2, 0, 1, 3, 3]`
- **Exact Distance Proof:** All `3,208,276` weight `<= 3` Paulis have pairwise distinct 30-bit syndromes (`d_pure >= 7`). Weight-7 witness: `Z_37 Y_39 Y_48 Z_57 Y_73 X_84 Z_85`.

### 4.5 `[[99, 67, 7]]_2` (Pure, beats live `[6, 10]`)
- **Certificate:** [`record_99_67_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_99_67_7.json)
- **SHA-256 (`H_X | H_Z`):** `8c0f622bf039d646b4ad6361dd487d10b25dc39f5861a95e124e0620df7d7a7f`
- **Generators** in `(GF(4)[x]/(x^11 - w))^9` (11 shifts of `g^(1)` plus 5 shifts of `g^(2)`, `GF(4)`-rank 16):
  - `g^(1)_0 = [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]`
  - `g^(1)_1 = [0, 3, 0, 0, 0, 2, 0, 2, 1, 2, 3]`
  - `g^(1)_2 = [3, 2, 0, 3, 1, 3, 0, 1, 2, 2, 1]`
  - `g^(1)_3 = [2, 2, 3, 0, 3, 1, 1, 2, 3, 3, 3]`
  - `g^(1)_4 = [1, 2, 1, 0, 1, 0, 2, 2, 1, 1, 1]`
  - `g^(1)_5 = [0, 2, 2, 0, 2, 1, 1, 2, 2, 2, 3]`
  - `g^(1)_6 = [1, 2, 2, 1, 1, 1, 3, 3, 0, 0, 1]`
  - `g^(1)_7 = [1, 2, 2, 1, 1, 0, 0, 1, 1, 0, 2]`
  - `g^(1)_8 = [3, 1, 0, 1, 2, 3, 3, 0, 1, 1, 2]`
  - `g^(2)_0 = [1, 0, 0, 1, 3, 2, 2, 2, 2, 2, 1]`
  - `g^(2)_1 = [1, 3, 1, 1, 3, 0, 0, 1, 3, 3, 1]`
  - `g^(2)_2 = [1, 2, 3, 0, 0, 2, 3, 1, 3, 0, 1]`
  - `g^(2)_3 = [0, 1, 2, 2, 0, 2, 2, 3, 0, 2, 1]`
  - `g^(2)_4 = [0, 1, 3, 1, 3, 3, 1, 1, 3, 1, 3]`
  - `g^(2)_5 = [3, 3, 3, 2, 2, 2, 3, 1, 0, 3, 1]`
  - `g^(2)_6 = [0, 1, 3, 3, 3, 2, 0, 3, 1, 1, 2]`
  - `g^(2)_7 = [3, 3, 1, 0, 1, 3, 2, 1, 0, 1, 2]`
  - `g^(2)_8 = [1, 3, 0, 1, 3, 1, 2, 0, 0, 1, 2]`
- **Exact Distance Proof:** All `4,278,880` weight `<= 3` Paulis have pairwise distinct 32-bit syndromes (`d_pure >= 7`). Weight-7 witness: `Y_23 X_31 X_47 Y_68 Z_76 Y_85 X_94`.

### 4.6 `[[100, 67, 7]]_2` (Degenerate extension, beats live `[6, 10]`)
- **Certificate:** [`record_100_67_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_100_67_7.json)
- **SHA-256 (`H_X | H_Z`):** `af8f09f317254d08ab0d9262574d186c861ee20218f89cad485c83643bd0a625`
- **Construction:** Extend `[[99, 67, 7]]_2` by 1 ancilla qubit (`q = 99`) stabilized by `Z_99`.
- **Exact Distance Proof:** Across all `4,410,751` weight `<= 3` Paulis (`4,322,837` distinct syndromes), all `87,914` collisions lie in `C` (`d >= 7`). Weight-7 witness: `Y_23 X_31 X_47 Y_68 Z_76 Y_85 X_94`.

---

## 5. Independent Verification Commands

```bash
python3 /Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_qec_code.py
python3 /Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_qec_independent.py
```

Both scripts require only Python 3 standard library, pass AST self-audits (`0` floats, `0` true divisions, `0` asserts), and verify all 6 certificates in under 10 seconds total.

---

## 6. Workspace Artifacts

- [`PAPER_DRAFT.md`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/PAPER_DRAFT.md): Zenodo-ready technical note with exact matrices, Magma code, and AI disclosure
- [`verify_records_magma.m`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_records_magma.m): Self-contained Magma verification script for `codes@codetables.de`
- [`verify_qec_code.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_qec_code.py): Primary zero-float AST-audited verifier + 10 planted negative controls
- [`verify_qec_independent.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/verify_qec_independent.py): Clean-room independent zero-float verifier (direct GF(4) Hermitian + zero-hashing distance proof)
- Certificates: [`record_33_11_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_33_11_7.json), [`record_34_11_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_34_11_7.json), [`record_55_33_6.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_55_33_6.json), [`record_90_60_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_90_60_7.json), [`record_99_67_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_99_67_7.json), [`record_100_67_7.json`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/record_100_67_7.json)
- Search engines & exporters: [`qec_fullrank.c`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/qec_fullrank.c), [`qec_hunt.c`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/qec_hunt.c), [`qec_2gen.c`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/qec_2gen.c), [`gen_crt_params.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/gen_crt_params.py), [`gen_2gen_cfg.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/gen_2gen_cfg.py), [`export_records.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/export_records.py), [`export_new_records.py`](file:///Users/ntiruviluamala/math-wave/physics_qec_codetables/export_new_records.py)
