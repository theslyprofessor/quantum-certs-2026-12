# 74 New Binary Quantum Stabilizer Codes from Bordered and Multi-Generator Quasi-Twisted Codes over GF(4)

**Author:** Nakul Tiruviluamala
**Date:** December 20, 2026
**Status:** Technical Note (Draft for Review)

## Abstract

We construct 74 new binary quantum stabilizer codes `[[n, k, d]]_2` (`33 <= n <= 145`, `5 <= d <= 10`) that strictly improve the live minimum-distance lower bounds in Markus Grassl's online quantum code tables (`codetables.de`, accessed live on 2026-12-20). Of these, 44 are primary pure `GF(4)`-linear Hermitian self-orthogonal codes constructed as 1-generator and multi-generator quasi-twisted (`x^m - w`) or quasi-cyclic (`x^m - 1`) codes with optional shift-invariant or twist-invariant borders (`b in {0, 1, 2, 3, 4}`) via uniform Chinese Remainder Theorem (CRT) sampling on the Hermitian isotropic manifold, guided by an orbit-adjusted Poisson expectation model. The remaining 30 codes follow by single-qubit ancilla extension (`[[n+1, k, d]]_2`) or single-qubit subcode propagation (`[[n, k-1, >=d]]_2`). Cross-checking all 74 codes against live `codetables.de` and the November 2026 preprints of Girard (`arXiv:2611.08744`, `n >= 53`), Marchesi (`marcomarchesi/qecc`, `n >= 83`), and Polloli (`Hugo-Polloli/codetables-records-2026`) confirms **61 strict world-first records** (`49` untouched and `12` strictly beating Nov 2026 preprints), including **35 records in the untouched small-block frontier `33 <= n <= 52`**, **7 distance-10 records** (`[[46, 10, 10]]_2`, `[[46, 9, 10]]_2`, `[[47, 10, 10]]_2`, `[[47, 9, 10]]_2`, `[[48, 10, 10]]_2`, `[[48, 9, 10]]_2`, `[[49, 10, 10]]_2`), and **10 distance-9 records** (`34 <= n <= 49`). The remaining 13 records at `n >= 53` tie a Nov 2026 preprint while beating live `codetables.de` with compact algebraic `GF(4)`-linear generators; zero records are beaten. Every code is certified by two independent, zero-float, AST-audited exact Python verifiers and accompanied by a self-contained Magma verification script.

---

## 1. Summary of New Quantum Code Parameters and Literature Cross-Check

Table 1 lists all 74 verified binary quantum stabilizer codes alongside the live lower and upper bounds on `codetables.de` as of 2026-12-20 and their classification against the Nov-Dec 2026 literature (`literature_crosscheck_2026_12.json`). Each entry is labeled either **Primary** (a direct pure `GF(4)`-linear Hermitian self-orthogonal CRT construction) or **Propagation** (a direct ancilla extension or subcode of a primary code whose `(n, k)` cell also beats live `codetables.de`).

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

---

## 2. Algebraic Framework: Multi-Generator and Bordered Quasi-Twisted CRT Sampling

Let `GF(4) = {0, 1, w, w^2}` with `w^2 + w + 1 = 0`, encoded as integers `0 = 0`, `1 = 1`, `2 = w`, `3 = w^2`. The Hermitian inner product on `GF(4)^n` is `<u, v>_H = sum_{i=0}^{n-1} u_i * v_i^2`. By the Calderbank-Rains-Shor-Sloane (CRSS) correspondence [1], a `GF(4)`-linear `[n, s]` code `C subseteq GF(4)^n` satisfying `C subseteq C^{perp_H}` yields a binary quantum stabilizer code `[[n, n - 2s, d]]_2`, with `d = min { wt_H(v) : v in C^{perp_H} \ C }`.

### 2.1 CRT Decomposition, Twist-Invariant Borders, and Exact Hermitian Isotropic Sampling

Fix an odd block length `m`, index `ell >= 2`, twist scalar `lam in {1, w}`, and border width `b in {0, 1, 2, 3, 4}`. Let `R_lam = GF(4)[x]/(x^m - lam)`. Because `m` is odd, `x^m - lam` is squarefree over `GF(4)` and decomposes via the CRT into irreducible finite fields `R_lam ~= prod_u F_u`, where each factor is either self-conjugate (`F_u^dagger = F_u`) or paired with a conjugate factor `F_v = F_u^dagger`.

For a `b`-bordered code of length `n = ell * m + b`, the `b` border columns couple exclusively to a single linear self-conjugate eigenspace `(x - c)` dividing `x^m - lam` with `c * c^2 = 1`:
- When `lam = 1`, `(x - 1)` divides `x^m - 1` (`c = 1`, shift-invariant border).
- When `lam = w` and `3` does not divide `m`, `x^m - w` has the unique linear self-conjugate factor `(x - w)` when `m == 1 (mod 3)` (`c = w`) and `(x - w^2)` when `m == 2 (mod 3)` (`c = w^2`). Shifting every length-`m` block by `x mod (x^m - w)` while simultaneously scaling the `b` border columns by `c` preserves both the Hermitian inner product (`c * c^2 = 1`) and Hamming weight, yielding bordered quasi-twisted records such as `[[43, 23, 6]]_2` (`6x7+1`, `x^7 - w`), `[[46, 10, 10]]_2` (`4x11+2`, `x^11 - w`), and `[[51, 21, 8]]_2` (`7x7+2`, `x^7 - w`).

To prevent trivial low-weight dual codewords supported solely on the `b` border columns, we require the rank on the border eigenspace to satisfy `r_border >= b` and fix its `r_border x b` border submatrix to have full rank `b`. Allowing zero-rank assignments (`r_u = 0`) on non-border CRT units unlocks high-rate regimes with `s < m` as well as arbitrary `s <= floor(n/2)`.

On each CRT unit, we sample an exact uniform Hermitian isotropic subspace of prescribed rank:
- **Self-conjugate unit `F_u` of rank `r_u <= floor((ell + b_u)/2)`:** For `t = 0`, we sample from the exact norm preimage bucket. For each subsequent generator `t >= 1`, we compute the affine Hermitian orthogonal complement `W = {v : <v, v_p>_H = 0 for p < t}` via Gaussian elimination over `F_u`, draw a random base vector `x in W` and direction `y`, and solve `<x + alpha * y, x + alpha * y>_H = 0` in closed form by completing the Hermitian square (`N(alpha + (B/A)^dagger) = (C/A) + N(B/A)` when `A = <y, y>_H != 0`, or the exact linear trace equation when `A = 0`).
- **Conjugate pair `(F_u, F_v)` of ranks `(r_u, r_v)` with `r_u + r_v <= ell`:** We sample `r_u` linearly independent vectors in `F_u^ell`, compute their `(ell - r_u)`-dimensional right nullspace over `F_u`, conjugate to `F_v`, and sample `r_v` linearly independent vectors from that nullspace.

### 2.2 Orbit-Adjusted Poisson Target Selection

Because `GF(4)`-linear `b`-bordered `ell`-QT codes are invariant under `GF(4)^*` scaling and `m` block shifts (with border scaling by `c`), nonzero dual words appear in orbits of size `3m`, yielding the effective Poisson expectation `mu = (1 / (3m * 2^r)) * sum_{w=1}^{d-1} C(n, w) * 3^w`. Ranking realizable targets against live `codetables.de` and searching with multithreaded C99 (`qec_universal.c` and `qec_universal_v2.c`) produced 44 primary records (`33 <= n <= 145`, `5 <= d <= 10`) on a 10-core Apple Silicon workstation, which together with 30 direct propagation children give 74 live `codetables.de` improvements (61 strict world-firsts, 35 in `n <= 52`).

---

## 3. Exact Independent Verification Protocol

Every one of the 74 certificates (`record_<n>_<k>_<d>.json`) is verified deterministically by two independent pure Python 3 standard-library scripts with zero shared code, both passing automated AST self-audits (`0` floating-point constants, `0` true divisions, `0` `assert` statements):

1. **Primary Verifier (`verify_qec_code.py`):** Verifies canonical SHA-256, symplectic commutativity `H_X H_Z^T + H_Z H_X^T = 0 (mod 2)`, exact `GF(2)` stabilizer rank `n - k`, canonical symplectic logical pairs `(X_L, Z_L)` spanning `C^perp` (rank `n + k`), exact minimum-weight logical witness in `C^perp \ C`, exact zero-symmetry exhaustive syndrome-collision lower bound (`d >= d_claimed` for `d in {5, 6, 7, 8, 9, 10}`, including `w1 = 4, w2 = 5` exhaustive meet-in-the-middle for `d = 10`), and 10 planted negative controls (`10/10` rejected). Total runtime for all 74 codes plus negative controls: `208685 ms`.
2. **Clean-Room Verifier (`verify_qec_independent.py`):** Independently verifies `G * G^dagger = 0` and `rank_{GF(4)}(G) = s` directly over `GF(4)` for all 44 primary codes, independently constructs `C^perp / C` via `GF(2)` RREF without reading `X_L, Z_L` from the JSON certificate, verifies the witness against the independently computed quotient, and proves `d >= d_claimed` with zero hash tables (flat direct-addressed arrays for `r <= 24`, radix-bucketed Timsort and direct-addressed radix-index probing for `r > 24`, including 23-bit radix probing of all weight-5 syndromes for `d = 10`). Summed per-code runtime across all 74 codes: `510332 ms`.
3. **Magma Replay Script (`verify_records_magma.m`):** Contains explicit `GF(4)` generator matrices for all 44 primary codes for one-shot verification via `QuantumCode(C)` and `MinimumWeight(Q)` in Magma.

---

## 4. AI Assistance Disclosure

AI coding and mathematical search assistants were used to implement the multithreaded C99 CRT samplers (`qec_universal.c`, `qec_universal_v2.c`) and witness finder (`qec_witness.c`), automate live bound queries against `codetables.de`, perform the Nov-Dec 2026 literature cross-check, write the two independent exact Python verifiers, and draft this technical note. All mathematical claims (stabilizer commutativity, `GF(4)` Hermitian self-orthogonality, stabilizer rank, and exact minimum distance) are established deterministically by exact integer and finite-field computation in the accompanying standalone verification scripts and Magma input file.

---

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, "Quantum error correction via codes over GF(4)," *IEEE Transactions on Information Theory*, vol. 44, no. 4, pp. 1369-1387, July 1998.
2. Markus Grassl, "Bounds on the minimum distance of linear codes and quantum codes." Online available at `http://www.codetables.de`. Accessed on 2026-12-20.
3. M. F. Ezerman, M. Grassl, S. Ling, F. Ozbudak, and B. Ozkaya, "Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes," arXiv:2405.15057 [quant-ph], 2024.
4. M. Girard, "Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables," arXiv:2611.08744 [quant-ph], November 2026.
