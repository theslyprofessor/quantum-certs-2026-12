# Fifty Verified Binary Quantum Stabilizer Code Records (`codetables.de`)

This repository contains **50 formally verified binary quantum stabilizer codes `[[n, k, d]]_2`** that strictly improve the live minimum-distance lower bounds in Markus Grassl's online quantum code tables (`https://www.codetables.de/QECC/`, qubit table `q = 4`, queried live on 2026-12-20):

- **29 primary pure `GF(4)`-linear codes** (`4` initial + `25` Wave 2): 1-generator and multi-generator Hermitian self-orthogonal quasi-twisted (`x^m - w`) and quasi-cyclic (`x^m - 1`, optionally `b`-bordered with `b in {0, 1, 2, 3}`) codes over `GF(4)`.
- **21 propagation records** (`2` initial + `19` Wave 2): direct 1-qubit ancilla extensions `[[n+1, k, d]]_2` and 1-qubit subcodes `[[n, k-1, >=d]]_2` whose `(n, k)` cells also strictly beat live `codetables.de` lower bounds.
- Distances span `d = 5, 6, 7, 8, 9`, including two new `d = 9` primary constructions (`[[44, 12, 9]]_2` and `[[48, 14, 9]]_2`) and seven new `d = 8` primary constructions (`[[61, 29, 8]]_2`, `[[75, 39, 8]]_2`, `[[75, 41, 8]]_2`, `[[76, 42, 8]]_2`, `[[77, 43, 8]]_2`, `[[78, 44, 8]]_2`, `[[81, 45, 8]]_2`).

## Quick Independent Verification

Both standalone Python 3 standard-library verifiers require zero third-party packages, pass automated AST self-audits (`0` floating-point constants, `0` true divisions `ast.Div`, `0` `assert` statements), and prove exact minimum distance with zero symmetry assumptions on the raw binary `[H_X | H_Z]` matrices:

```bash
python3 verify_qec_code.py
python3 verify_qec_independent.py
```

- **Primary verifier (`verify_qec_code.py`):** `AST_AUDIT PASS`, `50/50` records `PASS`, `10/10` planted negative controls rejected, total runtime `78615 ms`.
- **Clean-room verifier (`verify_qec_independent.py`):** zero shared code, direct `GF(4)` Hermitian orthogonality `G * G^dagger = 0` and `GF(4)` RREF rank for all `29` primary codes, independent `C^perp / C` quotient construction ignoring `X_L, Z_L` from JSON, zero-hashing flat-array / radix-sorted exact exhaustive distance proofs, `INDEPENDENT_AST_AUDIT PASS`, `50/50` records `PASS`, summed per-code runtime `197643 ms`.
- **Magma replay (`verify_records_magma.m`):** self-contained Magma script containing all `29` explicit `GF(4)` generator matrices for one-shot verification via `QuantumCode(C)` and `MinimumWeight(Q)`.

## Complete Record Table (50 Live `codetables.de` Improvements)

| # | Code `[[n,k,d]]_2` | Live `codetables.de` `[d_LB, d_UB]` | New `d` | Role | Purity | Construction | SHA-256 (16 hex) | Primary | Clean-Room |
| ---: | :--- | :---: | :---: | :--- | :--- | :--- | :--- | ---: | ---: |
| 1 | `[[33, 11, 7]]_2` | `[6, 8]` | **`7`** | Primary | Pure | 1-generator 3-quasi-twisted (w-constacyclic, x^11 - w) GF(4)-linear Hermitian self-orthogonal code | `e4d0b13990e49d65` | 16 ms | 16 ms |
| 2 | `[[34, 11, 7]]_2` | `[6, 9]` | **`7`** | Propagation | Degenerate | 1-qubit extension (ancilla Z_33) of [[33, 11, 7]]_2 | `9f966e6bfa08cb3a` | 20 ms | 32 ms |
| 3 | `[[34, 12, 7]]_2` | `[6, 8]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^11 - 1, 1-bordered, s=11) code | `b7c74a40c6ad6e5d` | 19 ms | 17 ms |
| 4 | `[[44, 11, 9]]_2` | `[8, 12]` | **`9`** | Propagation | Pure | 1-qubit subcode of [[44, 12, 9]]_2 (adding logical Z_L^(0) to stabilizer) | `11c4153e9d67a704` | 2376 ms | 3213 ms |
| 5 | `[[44, 12, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 4-quasi-cyclic (x^11 - 1, s=16) code | `ab6db6ba9a320673` | 2364 ms | 3171 ms |
| 6 | `[[45, 12, 9]]_2` | `[8, 12]` | **`9`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_44) of [[44, 12, 9]]_2 | `b8168e781e33344f` | 3255 ms | 6683 ms |
| 7 | `[[48, 13, 9]]_2` | `[8, 13]` | **`9`** | Propagation | Pure | 1-qubit subcode of [[48, 14, 9]]_2 (adding logical Z_L^(0) to stabilizer) | `8fa1d4c6ca56d092` | 3367 ms | 5800 ms |
| 8 | `[[48, 14, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^15 - 1, 3-bordered, s=17) code | `292360e644fae2be` | 3879 ms | 5946 ms |
| 9 | `[[49, 14, 9]]_2` | `[8, 13]` | **`9`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_48) of [[48, 14, 9]]_2 | `ed8f78efa4926adc` | 5278 ms | 19839 ms |
| 10 | `[[50, 24, 7]]_2` | `[6, 9]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 7-quasi-cyclic (x^7 - 1, 1-bordered, s=13) code | `ff7362fd74a8bf34` | 95 ms | 120 ms |
| 11 | `[[52, 30, 6]]_2` | `[5, 8]` | **`6`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 7-quasi-cyclic (x^7 - 1, 3-bordered, s=11) code | `ba6e2e2983a67040` | 45 ms | 43 ms |
| 12 | `[[53, 30, 6]]_2` | `[5, 8]` | **`6`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_52) of [[52, 30, 6]]_2 | `845d3748c47f93c1` | 50 ms | 65 ms |
| 13 | `[[55, 33, 6]]_2` | `[5, 8]` | **`6`** | Primary | Pure | 1-generator 5-quasi-twisted (w-constacyclic, x^11 - w) GF(4)-linear Hermitian self-orthogonal code | `db7b1fd0c15c80b0` | 56 ms | 51 ms |
| 14 | `[[57, 35, 6]]_2` | `[5, 8]` | **`6`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 6-quasi-cyclic (x^9 - 1, 3-bordered, s=11) code | `6a74c10fa1d469f8` | 65 ms | 56 ms |
| 15 | `[[61, 29, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 4-quasi-cyclic (x^15 - 1, 1-bordered, s=16) code | `89e6f2b69852e532` | 1245 ms | 2730 ms |
| 16 | `[[75, 39, 8]]_2` | `[7, 12]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, s=18) code | `a04bc4e10c395d22` | 2979 ms | 6171 ms |
| 17 | `[[75, 40, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Pure | 1-qubit subcode of [[75, 41, 8]]_2 (adding logical Z_L^(0) to stabilizer) | `81308cad163a72e7` | 2987 ms | 6307 ms |
| 18 | `[[75, 41, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, s=17) code | `e5163b578f9a3d39` | 3126 ms | 7109 ms |
| 19 | `[[76, 41, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_75) of [[75, 41, 8]]_2 | `5b6481f8892bb21e` | 3670 ms | 8801 ms |
| 20 | `[[76, 42, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, 1-bordered, s=17) code | `f57574dfca610a90` | 3013 ms | 7543 ms |
| 21 | `[[77, 42, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Pure | 1-qubit subcode of [[77, 43, 8]]_2 (adding logical Z_L^(0) to stabilizer) | `59db1b7ae091f531` | 3183 ms | 7604 ms |
| 22 | `[[77, 43, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, 2-bordered, s=17) code | `7e1cefcaad0aa81f` | 3220 ms | 7517 ms |
| 23 | `[[77, 47, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 11-quasi-cyclic (x^7 - 1, s=15) code | `6a74e91b982b6798` | 387 ms | 591 ms |
| 24 | `[[78, 43, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_77) of [[77, 43, 8]]_2 | `803d05430b8bdd7a` | 4153 ms | 9325 ms |
| 25 | `[[78, 44, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, 3-bordered, s=17) code | `db4d23c014531c4b` | 3379 ms | 7818 ms |
| 26 | `[[79, 44, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_78) of [[78, 44, 8]]_2 | `b4eb52b364d97594` | 4370 ms | 10069 ms |
| 27 | `[[79, 49, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 6-quasi-cyclic (x^13 - 1, 1-bordered, s=15) code | `898683567da7137e` | 411 ms | 621 ms |
| 28 | `[[81, 45, 8]]_2` | `[7, 12]` | **`8`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 9-quasi-cyclic (x^9 - 1, s=18) code | `5b01bad17b5f382f` | 4123 ms | 9027 ms |
| 29 | `[[90, 60, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | 1-generator 6-quasi-cyclic (x^15 - 1) GF(4)-linear Hermitian self-orthogonal code | `6d5f80f44ec2d1f5` | 689 ms | 967 ms |
| 30 | `[[99, 67, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | 2-generator 9-quasi-twisted (w-constacyclic, x^11 - w, s=11+5) GF(4)-linear Hermitian self-orthogonal code | `8c0f622bf039d646` | 922 ms | 1963 ms |
| 31 | `[[100, 67, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Degenerate | 1-qubit extension (ancilla Z_99) of [[99, 67, 7]]_2 | `af8f09f317254d08` | 1123 ms | 5938 ms |
| 32 | `[[100, 68, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 9-quasi-cyclic (x^11 - 1, 1-bordered, s=16) code | `5b062ad88363f405` | 963 ms | 7143 ms |
| 33 | `[[101, 68, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_100) of [[100, 68, 7]]_2 | `95f774a484f7d27b` | 1182 ms | 5758 ms |
| 34 | `[[104, 71, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Pure | 1-qubit subcode of [[104, 72, 7]]_2 (adding logical Z_L^(0) to stabilizer) | `cb60db58277116f5` | 1066 ms | 1782 ms |
| 35 | `[[104, 72, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^13 - 1, s=16) code | `73778e7212ff8069` | 1066 ms | 1847 ms |
| 36 | `[[107, 75, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 7-quasi-cyclic (x^15 - 1, 2-bordered, s=16) code | `1535eac0b54d6254` | 1242 ms | 2261 ms |
| 37 | `[[108, 75, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_107) of [[107, 75, 7]]_2 | `3e29eca02c93f577` | 1448 ms | 3300 ms |
| 38 | `[[123, 89, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^15 - 1, 3-bordered, s=17) code | `31e92aee9928e063` | 1885 ms | 7511 ms |
| 39 | `[[133, 111, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 12-quasi-cyclic (x^11 - 1, 1-bordered, s=11) code | `34b94d91515f240e` | 235 ms | 261 ms |
| 40 | `[[134, 111, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_133) of [[133, 111, 5]]_2 | `0e2da20b396462b3` | 237 ms | 202 ms |
| 41 | `[[135, 112, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Pure | 1-qubit subcode of [[135, 113, 5]]_2 (adding logical Z_L^(0) to stabilizer) | `4c6285139c3fdb26` | 246 ms | 415 ms |
| 42 | `[[135, 113, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 15-quasi-cyclic (x^9 - 1, s=11) code | `cee2850b9887ab54` | 248 ms | 304 ms |
| 43 | `[[136, 113, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_135) of [[135, 113, 5]]_2 | `3357223d618bbfb2` | 256 ms | 158 ms |
| 44 | `[[136, 114, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 15-quasi-cyclic (x^9 - 1, 1-bordered, s=11) code | `ab040da74d46c6fc` | 258 ms | 403 ms |
| 45 | `[[137, 103, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^17 - 1, 1-bordered, s=17) code | `145b362dd1a1a7e6` | 2718 ms | 20188 ms |
| 46 | `[[143, 120, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Pure | 1-qubit subcode of [[143, 121, 5]]_2 (adding logical Z_L^(0) to stabilizer) | `1962ddf4645240d3` | 326 ms | 170 ms |
| 47 | `[[143, 121, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 13-quasi-cyclic (x^11 - 1, s=11) code | `ef5e6523bea6e924` | 335 ms | 201 ms |
| 48 | `[[144, 121, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_143) of [[143, 121, 5]]_2 | `c618afb9d76e309a` | 327 ms | 211 ms |
| 49 | `[[144, 122, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | GF(4)-linear Hermitian self-orthogonal 13-quasi-cyclic (x^11 - 1, 1-bordered, s=11) code | `e1273119f2177410` | 331 ms | 208 ms |
| 50 | `[[145, 122, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | 1-qubit ancilla extension (Z_144) of [[144, 122, 5]]_2 | `3ba191b8b6c9735f` | 336 ms | 167 ms |

## Repository Files

- `record_<n>_<k>_<d>.json` (50 files): canonical certificates containing `H_X`, `H_Z`, canonical SHA-256, symplectic logical basis `(X_L, Z_L)`, and an explicit minimum-weight logical witness in `C^perp \ C`.
- `verify_qec_code.py`: primary zero-float AST-audited verifier with 10 planted negative controls.
- `verify_qec_independent.py`: clean-room zero-hashing AST-audited verifier.
- `verify_records_magma.m`: self-contained Magma verification script for all `29` primary `GF(4)`-linear codes.
- `qec_universal.c`, `gen_universal_cfg.py`, `hunt_batch.py`, `qec_witness.c`: multithreaded C99 CRT sampler and witness finder.
- `PAPER_DRAFT.md`: technical note detailing the bordered/multi-generator CRT construction and verification protocol.

## Citation

Live bounds referenced against:

> Markus Grassl, "Bounds on the minimum distance of linear codes and quantum codes." Online available at http://www.codetables.de. Accessed on 2026-12-20.
