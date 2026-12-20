# Fifty New Binary Quantum Stabilizer Codes from Bordered and Multi-Generator Quasi-Twisted Codes over GF(4)

**Author:** Nakul Tiruviluamala
**Date:** December 20, 2026
**Status:** Technical Note (Draft for Review)

## Abstract

We construct 50 new binary quantum stabilizer codes `[[n, k, d]]_2` (`33 <= n <= 145`, `5 <= d <= 9`) that strictly improve the known minimum-distance lower bounds in Markus Grassl's online quantum code tables (`codetables.de`, accessed live on 2026-12-20). Of these, 29 are primary pure `GF(4)`-linear Hermitian self-orthogonal codes constructed as 1-generator and multi-generator quasi-twisted (`x^m - w`) or optionally `b`-bordered quasi-cyclic (`x^m - 1`, `b in {0, 1, 2, 3}`) codes via uniform Chinese Remainder Theorem (CRT) sampling on the Hermitian isotropic manifold, guided by an orbit-adjusted Poisson expectation model. The remaining 21 codes follow by single-qubit ancilla extension (`[[n+1, k, d]]_2`) or single-qubit subcode propagation (`[[n, k-1, >=d]]_2`). Highlights include two `d = 9` primary codes (`[[44, 12, 9]]_2` and `[[48, 14, 9]]_2`) and seven `d = 8` primary codes (`[[61, 29, 8]]_2`, `[[75, 39, 8]]_2`, `[[75, 41, 8]]_2`, `[[76, 42, 8]]_2`, `[[77, 43, 8]]_2`, `[[78, 44, 8]]_2`, `[[81, 45, 8]]_2`). Every code is certified by two independent, zero-float, AST-audited exact Python verifiers and accompanied by a self-contained Magma verification script.

---

## 1. Summary of New Quantum Code Parameters

Table 1 lists all 50 verified binary quantum stabilizer codes alongside the live lower and upper bounds on `codetables.de` as of 2026-12-20. Each entry is labeled either **Primary** (a direct pure `GF(4)`-linear Hermitian self-orthogonal CRT construction) or **Propagation** (a direct ancilla extension or subcode of a primary code whose `(n, k)` cell also beats live `codetables.de`).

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

---

## 2. Algebraic Framework: Multi-Generator and Bordered Quasi-Twisted CRT Sampling

Let `GF(4) = {0, 1, w, w^2}` with `w^2 + w + 1 = 0`, encoded as integers `0 = 0`, `1 = 1`, `2 = w`, `3 = w^2`. The Hermitian inner product on `GF(4)^n` is `<u, v>_H = sum_{i=0}^{n-1} u_i * v_i^2`. By the Calderbank-Rains-Shor-Sloane (CRSS) correspondence [1], a `GF(4)`-linear `[n, s]` code `C subseteq GF(4)^n` satisfying `C subseteq C^{perp_H}` yields a binary quantum stabilizer code `[[n, n - 2s, d]]_2`, with `d = min { wt_H(v) : v in C^{perp_H} \ C }`.

### 2.1 CRT Decomposition and Exact Hermitian Isotropic Sampling

Fix an odd block length `m`, index `ell >= 3`, twist scalar `lam in {1, w}`, and border width `b in {0, 1, 2, 3}` (with `b = 0` when `lam = w`). Let `R_lam = GF(4)[x]/(x^m - lam)`. Because `m` is odd, `x^m - lam` is squarefree over `GF(4)` and decomposes via the CRT into irreducible finite fields `R_lam ~= prod_u F_u`, where each factor is either self-conjugate (`F_u^dagger = F_u`) or paired with a conjugate factor `F_v = F_u^dagger`.

For a `b`-bordered quasi-cyclic code (`lam = 1`, length `n = ell * m + b`), the `b` border columns are invariant under cyclic block shifts and therefore couple exclusively to the `(x - 1)` CRT eigenspace (where `m == 1 (mod 2)` preserves the standard Hermitian form on `GF(4)^{ell + b}`). To avoid trivial low-weight dual codewords supported solely on the `b` border columns, we require the rank on the `(x - 1)` factor to satisfy `r_{x-1} >= max(1, b)` and fix the `r_{x-1} x b` border submatrix to have full rank `b`.

On each CRT unit, we sample an exact uniform Hermitian isotropic subspace of prescribed rank:
- **Self-conjugate unit `F_u` of rank `r_u <= floor((ell + b_u)/2)`:** For `t = 0`, we sample from the exact norm preimage bucket. For each subsequent generator `t >= 1`, we compute the affine Hermitian orthogonal complement `W = {v : <v, v_p>_H = 0 for p < t}` via Gaussian elimination over `F_u`, draw a random base vector `x in W` and direction `y`, and solve `<x + alpha * y, x + alpha * y>_H = 0` in closed form by completing the Hermitian square (`N(alpha + (B/A)^dagger) = (C/A) + N(B/A)` when `A = <y, y>_H != 0`, or the exact linear trace equation when `A = 0`).
- **Conjugate pair `(F_u, F_v)` of ranks `(r_u, r_v)` with `r_u + r_v <= ell`:** We sample `r_u` linearly independent vectors in `F_u^ell`, compute their `(ell - r_u)`-dimensional right nullspace over `F_u`, conjugate to `F_v`, and sample `r_v` linearly independent vectors from that nullspace.

### 2.2 Orbit-Adjusted Poisson Target Selection

Because `GF(4)`-linear `b`-bordered `ell`-QT codes are invariant under `GF(4)^*` scaling and `m` block shifts, nonzero dual words appear in orbits of size `3m`, yielding the effective Poisson expectation `mu = (1 / (3m * 2^r)) * sum_{w=1}^{d-1} C(n, w) * 3^w`. Ranking all realizable full-rank targets (`r_{x-1} >= b`, `mu <= 10.5`) against live `codetables.de` and searching with multithreaded C99 (`qec_universal.c`) produced 25 new primary records in under 10 minutes of wall time on a 10-core Apple Silicon workstation, which together with our 4 initial primary records and 21 direct propagation children give 50 live `codetables.de` improvements.

---

## 3. Exact Independent Verification Protocol

Every one of the 50 certificates (`record_<n>_<k>_<d>.json`) is verified deterministically by two independent pure Python 3 standard-library scripts with zero shared code, both passing automated AST self-audits (`0` floating-point constants, `0` true divisions, `0` `assert` statements):

1. **Primary Verifier (`verify_qec_code.py`):** Verifies canonical SHA-256, symplectic commutativity `H_X H_Z^T + H_Z H_X^T = 0 (mod 2)`, exact `GF(2)` stabilizer rank `n - k`, canonical symplectic logical pairs `(X_L, Z_L)` spanning `C^perp` (rank `n + k`), exact minimum-weight logical witness in `C^perp \ C`, exact zero-symmetry exhaustive syndrome-collision lower bound (`d >= d_claimed` for `d in {5, 6, 7, 8, 9}`), and 10 planted negative controls (`10/10` rejected). Total runtime for all 50 codes plus negative controls: `78615 ms`.
2. **Clean-Room Verifier (`verify_qec_independent.py`):** Independently verifies `G * G^dagger = 0` and `rank_{GF(4)}(G) = s` directly over `GF(4)` for all 29 primary codes, independently constructs `C^perp / C` via `GF(2)` RREF without reading `X_L, Z_L` from the JSON certificate, verifies the witness against the independently computed quotient, and proves `d >= d_claimed` with zero hash tables (flat direct-addressed arrays for `r <= 24`, radix-bucketed Timsort and direct-addressed radix-index probing for `r > 24`). Summed per-code runtime across all 50 codes: `197643 ms`.
3. **Magma Replay Script (`verify_records_magma.m`):** Contains explicit `GF(4)` generator matrices for all 29 primary codes for one-shot verification via `QuantumCode(C)` and `MinimumWeight(Q)` in Magma.

---

## 4. AI Assistance Disclosure

AI coding and mathematical search assistants were used to implement the multithreaded C99 CRT sampler (`qec_universal.c`) and witness finder (`qec_witness.c`), automate live bound queries against `codetables.de`, write the two independent exact Python verifiers, and draft this technical note. All mathematical claims (stabilizer commutativity, `GF(4)` Hermitian self-orthogonality, stabilizer rank, and exact minimum distance) are established deterministically by exact integer and finite-field computation in the accompanying standalone verification scripts and Magma input file.

---

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, "Quantum error correction via codes over GF(4)," *IEEE Transactions on Information Theory*, vol. 44, no. 4, pp. 1369-1387, July 1998.
2. Markus Grassl, "Bounds on the minimum distance of linear codes and quantum codes." Online available at `http://www.codetables.de`. Accessed on 2026-12-20.
3. M. F. Ezerman, M. Grassl, S. Ling, F. Ozbudak, and B. Ozkaya, "Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes," arXiv:2405.15057 [quant-ph], 2024.
