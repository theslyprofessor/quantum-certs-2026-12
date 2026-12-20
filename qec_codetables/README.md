# 74 Verified Binary Quantum Stabilizer Code Records (`codetables.de`)

This repository contains **74 formally verified binary quantum stabilizer codes `[[n, k, d]]_2`** (`33 <= n <= 145`, `5 <= d <= 10`) that strictly improve the live minimum-distance lower bounds in Markus Grassl's online quantum code tables (`https://www.codetables.de/QECC/`, qubit table `q = 4`, queried live on 2026-12-20):

- **44 primary pure `GF(4)`-linear codes:** 1-generator and multi-generator Hermitian self-orthogonal quasi-twisted (`x^m - w`) and quasi-cyclic (`x^m - 1`) codes over `GF(4)`, including `b`-bordered variants (`b in {0, 1, 2, 3, 4}`) for both `lam = 1` (`x - 1`) and `lam = w` (`x - w` or `x - w^2` when `3` does not divide `m`), and zero-rank CRT components unlocking high-rate (`s < m`) codes.
- **30 propagation records:** direct 1-qubit ancilla extensions `[[n+1, k, d]]_2` and 1-qubit subcodes `[[n, k-1, >=d]]_2` whose `(n, k)` cells also strictly beat live `codetables.de` lower bounds.
- **Distance-10 and Distance-9 small-block breakthroughs (`n <= 52`):** includes **7 distance-10 records** (`[[46, 10, 10]]_2`, `[[46, 9, 10]]_2`, `[[47, 10, 10]]_2`, `[[47, 9, 10]]_2`, `[[48, 10, 10]]_2`, `[[48, 9, 10]]_2`, `[[49, 10, 10]]_2`) and **10 distance-9 records** at `34 <= n <= 49` (`[[34, 4, 9]]_2`, `[[38, 6, 9]]_2`, `[[40, 8, 9]]_2`, `[[41, 9, 9]]_2`, `[[44, 11, 9]]_2`, `[[44, 12, 9]]_2`, `[[45, 12, 9]]_2`, `[[48, 13, 9]]_2`, `[[48, 14, 9]]_2`, `[[49, 14, 9]]_2`).

## Literature Cross-Check (Nov-Dec 2026 Preprints)

Every single one of the 74 certificates was cross-checked (`literature_crosscheck_2026_12.json`) against both live `codetables.de` and the recent Nov-Dec 2026 public sweeps: Girard (`arXiv:2611.08744`, `n >= 53`, including official `raised_entries.csv` plus conservative pure puncturing), Marchesi (`marcomarchesi/qecc`, `n >= 83`, with full propagation), and Polloli (`Hugo-Polloli/codetables-records-2026`, `[[61, 33, 7]]_2`, with full propagation):

- **61 strict world-first records** (`49` completely untouched by any Nov-Dec 2026 preprint + `12` strictly beating Nov-Dec 2026 preprints).
- **35 records in the untouched small-block prestige regime `n <= 52`** (all `35/35` strict world-firsts, completely below Girard's `n >= 53` and Marchesi's `n >= 83`).
- **13 records at `n >= 53`** that strictly beat live `codetables.de` and tie a Nov 2026 preprint (`4` Girard, `8` Marchesi, `1` both; `0` beaten), provided here via compact algebraic `GF(4)`-linear quasi-cyclic/quasi-twisted constructions rather than dense random encoders.

## Quick Independent Verification

Both standalone Python 3 standard-library verifiers require zero third-party packages, pass automated AST self-audits (`0` floating-point constants, `0` true divisions `ast.Div`, `0` `assert` statements), and prove exact minimum distance with zero symmetry assumptions on the raw binary `[H_X | H_Z]` matrices:

```bash
python3 verify_qec_code.py
python3 verify_qec_independent.py
```

- **Primary verifier (`verify_qec_code.py`):** `AST_AUDIT PASS`, `74/74` records `PASS`, `10/10` planted negative controls rejected, total runtime `208685 ms`.
- **Clean-room verifier (`verify_qec_independent.py`):** zero shared code, direct `GF(4)` Hermitian orthogonality `G * G^dagger = 0` and `GF(4)` RREF rank for all `44` primary codes, independent `C^perp / C` quotient construction ignoring `X_L, Z_L` from JSON, zero-hashing flat-array / radix-sorted exact exhaustive distance proofs (including `w1 = 4, w2 = 5` for `d = 10`), `INDEPENDENT_AST_AUDIT PASS`, `74/74` records `PASS`, summed per-code runtime `510332 ms`.
- **Magma replay (`verify_records_magma.m`):** self-contained Magma script containing all `44` explicit `GF(4)` generator matrices for one-shot verification via `QuantumCode(C)` and `MinimumWeight(Q)`.

## Complete Record Table (74 Live `codetables.de` Improvements)

| # | Code `[[n,k,d]]_2` | Live `codetables.de` `[d_LB, d_UB]` | New `d` | Role | Purity | Literature Status | Construction | SHA-256 (16 hex) | Primary | Clean-Room |
| ---: | :--- | :---: | :---: | :--- | :--- | :--- | :--- | :--- | ---: | ---: |
| 1 | `[[33, 11, 7]]_2` | `[6, 8]` | **`7`** | Primary | Pure | World-First (n<=52) | 1-generator 3-quasi-twisted (w-constacyclic, x^11 - w) GF(4)-linear Hermitian self-orthogonal code | `e4d0b13990e49d65` | 17 ms | 16 ms |
| 2 | `[[34, 4, 9]]_2` | `[8, 11]` | **`9`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 6-quasi-cyclic (x^5 - 1, 4-bordered, s=15) code | `c348879143614b19` | 739 ms | 766 ms |
| 3 | `[[34, 11, 7]]_2` | `[6, 9]` | **`7`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit extension (ancilla Z_33) of [[33, 11, 7]]_2 | `9f966e6bfa08cb3a` | 22 ms | 35 ms |
| 4 | `[[34, 12, 7]]_2` | `[6, 8]` | **`7`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^11 - 1, 1-bordered, s=11) code | `b7c74a40c6ad6e5d` | 21 ms | 18 ms |
| 5 | `[[38, 6, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^7 - 1, 3-bordered, s=16) code | `fe2968578bfc347e` | 1276 ms | 1532 ms |
| 6 | `[[38, 14, 7]]_2` | `[6, 9]` | **`7`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^7 - 1, 3-bordered, s=12) code | `f244410ed5539dc6` | 30 ms | 36 ms |
| 7 | `[[40, 8, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 4-quasi-cyclic (x^9 - 1, 4-bordered, s=16) code | `8aa29703da70872c` | 1527 ms | 5088 ms |
| 8 | `[[40, 16, 7]]_2` | `[6, 9]` | **`7`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^5 - 1, s=12) code | `df16399f328fe7b6` | 36 ms | 71 ms |
| 9 | `[[41, 9, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^5 - 1, 1-bordered, s=16) code | `35d5a4566bccfa94` | 1852 ms | 6391 ms |
| 10 | `[[41, 16, 7]]_2` | `[6, 9]` | **`7`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_40) of [[40, 16, 7]]_2 | `d608d1083d6cd4f2` | 43 ms | 261 ms |
| 11 | `[[43, 23, 6]]_2` | `[5, 7]` | **`6`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 6-quasi-twisted (x^7 - w, 1-bordered, s=10) code | `17f6008d7bbb2d19` | 25 ms | 39 ms |
| 12 | `[[44, 11, 9]]_2` | `[8, 12]` | **`9`** | Propagation | Pure | World-First (n<=52) | 1-qubit subcode of [[44, 12, 9]]_2 (adding logical Z_L^(0) to stabilizer) | `11c4153e9d67a704` | 2481 ms | 8331 ms |
| 13 | `[[44, 12, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 4-quasi-cyclic (x^11 - 1, s=16) code | `ab6db6ba9a320673` | 2528 ms | 3332 ms |
| 14 | `[[45, 12, 9]]_2` | `[8, 12]` | **`9`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_44) of [[44, 12, 9]]_2 | `b8168e781e33344f` | 3750 ms | 6230 ms |
| 15 | `[[45, 17, 8]]_2` | `[7, 10]` | **`8`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^15 - 1, s=14) code | `bca92327e25216c0` | 262 ms | 841 ms |
| 16 | `[[45, 25, 6]]_2` | `[5, 7]` | **`6`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^15 - 1, s=10) code | `7a562f800ce3f737` | 29 ms | 29 ms |
| 17 | `[[46, 9, 10]]_2` | `[9, 14]` | **`10`** | Propagation | Pure | World-First (n<=52) | 1-qubit subcode of [[46, 10, 10]]_2 (adding logical Z_L^(0) to stabilizer) | `ec83650e65a83015` | 11637 ms | 34508 ms |
| 18 | `[[46, 10, 10]]_2` | `[9, 13]` | **`10`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 4-quasi-twisted (x^11 - w, 2-bordered, s=18) code | `6593a2fd48ad9abc` | 11468 ms | 32297 ms |
| 19 | `[[46, 17, 8]]_2` | `[7, 11]` | **`8`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_45) of [[45, 17, 8]]_2 | `e28ab254b2885fc3` | 280 ms | 929 ms |
| 20 | `[[47, 9, 10]]_2` | `[9, 14]` | **`10`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit subcode of [[47, 10, 10]]_2 (adding logical Z_L^(0) to stabilizer) | `afdc6aafe9dc3ed6` | 17323 ms | 39311 ms |
| 21 | `[[47, 10, 10]]_2` | `[9, 14]` | **`10`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_46) of [[46, 10, 10]]_2 | `12c81fe7010985f0` | 17678 ms | 40088 ms |
| 22 | `[[47, 17, 8]]_2` | `[7, 11]` | **`8`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_46) of [[46, 17, 8]]_2 | `22f4ade469cc9388` | 332 ms | 983 ms |
| 23 | `[[47, 27, 6]]_2` | `[5, 7]` | **`6`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^15 - 1, 2-bordered, s=10) code | `ed201ca73bbe3958` | 34 ms | 29 ms |
| 24 | `[[48, 9, 10]]_2` | `[9, 14]` | **`10`** | Propagation | Pure | World-First (n<=52) | 1-qubit subcode of [[48, 10, 10]]_2 (adding logical Z_L^(0) to stabilizer) | `a84d3d562c4bd731` | 13456 ms | 36934 ms |
| 25 | `[[48, 10, 10]]_2` | `[9, 14]` | **`10`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 4-quasi-cyclic (x^11 - 1, 4-bordered, s=19) code | `fd24ac938254bf76` | 13665 ms | 43114 ms |
| 26 | `[[48, 13, 9]]_2` | `[8, 13]` | **`9`** | Propagation | Pure | World-First (n<=52) | 1-qubit subcode of [[48, 14, 9]]_2 (adding logical Z_L^(0) to stabilizer) | `8fa1d4c6ca56d092` | 3479 ms | 15865 ms |
| 27 | `[[48, 14, 9]]_2` | `[8, 12]` | **`9`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^15 - 1, 3-bordered, s=17) code | `292360e644fae2be` | 3402 ms | 8543 ms |
| 28 | `[[49, 10, 10]]_2` | `[9, 14]` | **`10`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_48) of [[48, 10, 10]]_2 | `f49eb8d8309c05ac` | 20399 ms | 73664 ms |
| 29 | `[[49, 14, 9]]_2` | `[8, 13]` | **`9`** | Propagation | Degenerate | World-First (n<=52) | 1-qubit ancilla extension (Z_48) of [[48, 14, 9]]_2 | `ed8f78efa4926adc` | 4676 ms | 10260 ms |
| 30 | `[[49, 19, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 7-quasi-twisted (x^7 - w, s=15) code | `610f74d740c568e7` | 320 ms | 1097 ms |
| 31 | `[[50, 24, 7]]_2` | `[6, 9]` | **`7`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 7-quasi-cyclic (x^7 - 1, 1-bordered, s=13) code | `ff7362fd74a8bf34` | 93 ms | 148 ms |
| 32 | `[[51, 21, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 7-quasi-twisted (x^7 - w, 2-bordered, s=15) code | `1a7e2cf91a26ac8f` | 369 ms | 1448 ms |
| 33 | `[[52, 30, 6]]_2` | `[5, 8]` | **`6`** | Primary | Pure | World-First (n<=52, beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 7-quasi-cyclic (x^7 - 1, 3-bordered, s=11) code | `ba6e2e2983a67040` | 48 ms | 43 ms |
| 34 | `[[52, 31, 6]]_2` | `[5, 7]` | **`6`** | Propagation | Pure | World-First (n<=52, beats Nov 2026) | 1-qubit subcode of [[52, 32, 6]]_2 (adding logical Z_L^(0) to stabilizer) | `99b540829ad65a38` | 51 ms | 43 ms |
| 35 | `[[52, 32, 6]]_2` | `[5, 7]` | **`6`** | Primary | Pure | World-First (n<=52) | GF(4)-linear Hermitian self-orthogonal 3-quasi-cyclic (x^17 - 1, 1-bordered, s=10) code | `88ac3a17f8a5a469` | 50 ms | 42 ms |
| 36 | `[[53, 30, 6]]_2` | `[5, 8]` | **`6`** | Propagation | Degenerate | Ties Girard 2611.08744 | 1-qubit ancilla extension (Z_52) of [[52, 30, 6]]_2 | `845d3748c47f93c1` | 55 ms | 70 ms |
| 37 | `[[55, 33, 6]]_2` | `[5, 8]` | **`6`** | Primary | Pure | World-First (untouched) | 1-generator 5-quasi-twisted (w-constacyclic, x^11 - w) GF(4)-linear Hermitian self-orthogonal code | `db7b1fd0c15c80b0` | 61 ms | 55 ms |
| 38 | `[[57, 35, 6]]_2` | `[5, 8]` | **`6`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 6-quasi-cyclic (x^9 - 1, 3-bordered, s=11) code | `6a74c10fa1d469f8` | 69 ms | 62 ms |
| 39 | `[[61, 29, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 4-quasi-cyclic (x^15 - 1, 1-bordered, s=16) code | `89e6f2b69852e532` | 1005 ms | 3110 ms |
| 40 | `[[75, 39, 8]]_2` | `[7, 12]` | **`8`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, s=18) code | `a04bc4e10c395d22` | 2433 ms | 9038 ms |
| 41 | `[[75, 40, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Pure | World-First (untouched) | 1-qubit subcode of [[75, 41, 8]]_2 (adding logical Z_L^(0) to stabilizer) | `81308cad163a72e7` | 2475 ms | 8483 ms |
| 42 | `[[75, 41, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, s=17) code | `e5163b578f9a3d39` | 2538 ms | 9184 ms |
| 43 | `[[76, 41, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Degenerate | World-First (untouched) | 1-qubit ancilla extension (Z_75) of [[75, 41, 8]]_2 | `5b6481f8892bb21e` | 3187 ms | 11170 ms |
| 44 | `[[76, 42, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, 1-bordered, s=17) code | `f57574dfca610a90` | 4149 ms | 8812 ms |
| 45 | `[[77, 42, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Pure | World-First (untouched) | 1-qubit subcode of [[77, 43, 8]]_2 (adding logical Z_L^(0) to stabilizer) | `59db1b7ae091f531` | 6089 ms | 9003 ms |
| 46 | `[[77, 43, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, 2-bordered, s=17) code | `7e1cefcaad0aa81f` | 5673 ms | 8318 ms |
| 47 | `[[77, 47, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 11-quasi-cyclic (x^7 - 1, s=15) code | `6a74e91b982b6798` | 626 ms | 577 ms |
| 48 | `[[78, 43, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Degenerate | World-First (untouched) | 1-qubit ancilla extension (Z_77) of [[77, 43, 8]]_2 | `803d05430b8bdd7a` | 9188 ms | 9767 ms |
| 49 | `[[78, 44, 8]]_2` | `[7, 11]` | **`8`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 5-quasi-cyclic (x^15 - 1, 3-bordered, s=17) code | `db4d23c014531c4b` | 6184 ms | 8132 ms |
| 50 | `[[79, 44, 8]]_2` | `[7, 12]` | **`8`** | Propagation | Degenerate | World-First (untouched) | 1-qubit ancilla extension (Z_78) of [[78, 44, 8]]_2 | `b4eb52b364d97594` | 7683 ms | 10626 ms |
| 51 | `[[79, 49, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 6-quasi-cyclic (x^13 - 1, 1-bordered, s=15) code | `898683567da7137e` | 488 ms | 585 ms |
| 52 | `[[81, 45, 8]]_2` | `[7, 12]` | **`8`** | Primary | Pure | World-First (untouched) | GF(4)-linear Hermitian self-orthogonal 9-quasi-cyclic (x^9 - 1, s=18) code | `5b01bad17b5f382f` | 3787 ms | 9011 ms |
| 53 | `[[90, 60, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (untouched) | 1-generator 6-quasi-cyclic (x^15 - 1) GF(4)-linear Hermitian self-orthogonal code | `6d5f80f44ec2d1f5` | 812 ms | 959 ms |
| 54 | `[[99, 67, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (beats Nov 2026) | 2-generator 9-quasi-twisted (w-constacyclic, x^11 - w, s=11+5) GF(4)-linear Hermitian self-orthogonal code | `8c0f622bf039d646` | 1069 ms | 2032 ms |
| 55 | `[[100, 67, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Degenerate | Ties Girard 2611.08744 | 1-qubit extension (ancilla Z_99) of [[99, 67, 7]]_2 | `af8f09f317254d08` | 1352 ms | 2814 ms |
| 56 | `[[100, 68, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 9-quasi-cyclic (x^11 - 1, 1-bordered, s=16) code | `5b062ad88363f405` | 1102 ms | 2075 ms |
| 57 | `[[101, 68, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Degenerate | Ties Marchesi | 1-qubit ancilla extension (Z_100) of [[100, 68, 7]]_2 | `95f774a484f7d27b` | 1378 ms | 2838 ms |
| 58 | `[[104, 71, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Pure | Ties Marchesi | 1-qubit subcode of [[104, 72, 7]]_2 (adding logical Z_L^(0) to stabilizer) | `cb60db58277116f5` | 1219 ms | 1955 ms |
| 59 | `[[104, 72, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^13 - 1, s=16) code | `73778e7212ff8069` | 1221 ms | 2042 ms |
| 60 | `[[107, 75, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 7-quasi-cyclic (x^15 - 1, 2-bordered, s=16) code | `1535eac0b54d6254` | 1393 ms | 2486 ms |
| 61 | `[[108, 75, 7]]_2` | `[6, 10]` | **`7`** | Propagation | Degenerate | Ties Marchesi | 1-qubit ancilla extension (Z_107) of [[107, 75, 7]]_2 | `3e29eca02c93f577` | 1743 ms | 3547 ms |
| 62 | `[[123, 89, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | Ties Marchesi | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^15 - 1, 3-bordered, s=17) code | `31e92aee9928e063` | 2077 ms | 4026 ms |
| 63 | `[[133, 111, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | Ties Marchesi | GF(4)-linear Hermitian self-orthogonal 12-quasi-cyclic (x^11 - 1, 1-bordered, s=11) code | `34b94d91515f240e` | 236 ms | 77 ms |
| 64 | `[[134, 111, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | Ties Girard + Marchesi | 1-qubit ancilla extension (Z_133) of [[133, 111, 5]]_2 | `0e2da20b396462b3` | 233 ms | 89 ms |
| 65 | `[[135, 112, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Pure | Ties Girard 2611.08744 | 1-qubit subcode of [[135, 113, 5]]_2 (adding logical Z_L^(0) to stabilizer) | `4c6285139c3fdb26` | 242 ms | 80 ms |
| 66 | `[[135, 113, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 15-quasi-cyclic (x^9 - 1, s=11) code | `cee2850b9887ab54` | 238 ms | 80 ms |
| 67 | `[[136, 113, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | Ties Marchesi | 1-qubit ancilla extension (Z_135) of [[135, 113, 5]]_2 | `3357223d618bbfb2` | 249 ms | 90 ms |
| 68 | `[[136, 114, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 15-quasi-cyclic (x^9 - 1, 1-bordered, s=11) code | `ab040da74d46c6fc` | 249 ms | 82 ms |
| 69 | `[[137, 103, 7]]_2` | `[6, 10]` | **`7`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 8-quasi-cyclic (x^17 - 1, 1-bordered, s=17) code | `145b362dd1a1a7e6` | 3202 ms | 6200 ms |
| 70 | `[[143, 120, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Pure | Ties Marchesi | 1-qubit subcode of [[143, 121, 5]]_2 (adding logical Z_L^(0) to stabilizer) | `1962ddf4645240d3` | 293 ms | 94 ms |
| 71 | `[[143, 121, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 13-quasi-cyclic (x^11 - 1, s=11) code | `ef5e6523bea6e924` | 298 ms | 94 ms |
| 72 | `[[144, 121, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | Ties Girard 2611.08744 | 1-qubit ancilla extension (Z_143) of [[143, 121, 5]]_2 | `c618afb9d76e309a` | 307 ms | 105 ms |
| 73 | `[[144, 122, 5]]_2` | `[4, 6]` | **`5`** | Primary | Pure | World-First (beats Nov 2026) | GF(4)-linear Hermitian self-orthogonal 13-quasi-cyclic (x^11 - 1, 1-bordered, s=11) code | `e1273119f2177410` | 310 ms | 93 ms |
| 74 | `[[145, 122, 5]]_2` | `[4, 6]` | **`5`** | Propagation | Degenerate | Ties Marchesi | 1-qubit ancilla extension (Z_144) of [[144, 122, 5]]_2 | `3ba191b8b6c9735f` | 316 ms | 109 ms |

## Repository Files

- `record_<n>_<k>_<d>.json` (74 files): canonical certificates containing `H_X`, `H_Z`, canonical SHA-256, symplectic logical basis `(X_L, Z_L)`, and an explicit minimum-weight logical witness in `C^perp \ C`.
- `literature_crosscheck_2026_12.json`: full per-record cross-check against live `codetables.de`, Girard (`arXiv:2611.08744`), Marchesi (`marcomarchesi/qecc`), and Polloli (`Hugo-Polloli/codetables-records-2026`).
- `verify_qec_code.py`: primary zero-float AST-audited verifier (`d in {5..10}`) with 10 planted negative controls.
- `verify_qec_independent.py`: clean-room zero-hashing AST-audited verifier (`d in {5..10}`).
- `verify_records_magma.m`: self-contained Magma verification script for all `44` primary `GF(4)`-linear codes.
- `qec_universal.c`, `qec_universal_v2.c`, `gen_universal_cfg.py`, `gen_universal_cfg_v2.py`, `hunt_batch.py`, `hunt_wave2.py`, `qec_witness.c`: multithreaded C99 CRT samplers and witness finder.
- `PAPER_DRAFT.md`: technical note detailing the bordered/multi-generator CRT construction, literature cross-check, and verification protocol.

## Citation

Live bounds referenced against:

> Markus Grassl, "Bounds on the minimum distance of linear codes and quantum codes." Online available at http://www.codetables.de. Accessed on 2026-12-20.
