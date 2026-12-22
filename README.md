# Zero-Float Certified Quantum Coding, Many-Body Coherence, and Nonlocality Certificates

Author: Nakul Tiruviluamala (`@theslyprofessor`), Southwestern College  
Date: 19-22 December 2026  
AI Disclosure: Prepared with AI assistance under Nakul Tiruviluamala's direction, audit, and independent zero-float verification. All claims are machine-checkable via the standalone verifiers below.

## Contents

### 1. One Hundred Sixty-Seven New Qubit Stabilizer Code Records (`qec_codetables/` + `optimal_closures_pg44/` + `wave5_d11/` + `wave6_d12/` + `wave7_d13/` + `wave8_d14/` + `wave9_d15/`)
One hundred sixty-seven strictly new `[[n, k, d]]_2` quantum stabilizer codes beating Markus Grassl's live `codetables.de` lower bounds (114 in `qec_codetables/` + 3 optimal `PG(4,4)` closures in `optimal_closures_pg44/` + 6 distance-11 records in `wave5_d11/` + 9 distance-12 records in `wave6_d12/` + 21 Wave 7 `d = 12, 13` records in `wave7_d13/` + 8 Wave 8 `d = 13, 14` records in `wave8_d14/` + 6 Wave 9 first-ever `d = 15` records in `wave9_d15/`: **94** primary pure `GF(4)`-linear constructions + **73** ancilla-extension/subcode propagation records, spanning `n = 23..145` and `d = 4..15`, all checked live against `codetables.de` on 20-22 Dec 2026):
- **Literature Cross-Check (`literature_crosscheck_2026_12.json` + `wave5_d11/wave5_manifest.json` + `wave6_d12/wave6_manifest.json` + `wave7_d13/wave7_manifest.json` + `wave8_d14/wave8_manifest.json` + `wave9_d15/wave9_manifest.json` + Hostile Red-Team Audit):** Checked against Bartoli, Faina, Marcugini & Pambianco (`arXiv:0905.1059`, 2010), Girard (`arXiv:2611.08744`, `n >= 53`), Marchesi (`marcomarchesi/qecc`, `n >= 83`), Polloli (`Hugo-Polloli/codetables-records-2026`), Luo et al. (`arXiv:2611.07962`), Drake Stapleton (2026 Zenodo `W7242593786`, `W7242598372`, proactively deduplicated by excluding our independent `[[66, 4, 15]]_2` hit), `OpenRSI-Foundation/physics-commons`, and `elder-plinius/V3R1T4S`:
  - **147 / 167** are strict world-firsts with zero prior public hits (including all 6 first-ever distance-15 7-error-correcting records `[[62, 4, 15]]_2`, `[[63, 4, 15]]_2`, `[[64, 4, 15]]_2`, `[[65, 4, 15]]_2`, `[[68, 6, 15]]_2`, `[[69, 6, 15]]_2`, all 5 first-ever distance-14 records `[[60, 5, 14]]_2`, `[[60, 6, 14]]_2`, `[[61, 5, 14]]_2`, `[[61, 6, 14]]_2`, `[[63, 7, 14]]_2`, all 15 distance-13 6-error-correcting records `[[55, 4, 13]]_2` through `[[62, 10, 13]]_2`, all 18 distance-12 records `[[47, 3, 12]]_2` through `[[61, 12, 12]]_2`, all 6 distance-11 5-error-correcting records `[[44, 4, 11]]_2` through `[[50, 8, 11]]_2`, plus untouched flagship records `[[34, 4, 9]]_2`, `[[36, 6, 9]]_2`, `[[44, 12, 9]]_2`, `[[45, 13, 9]]_2`, `[[46, 10, 10]]_2`, `[[48, 10, 10]]_2`, `[[48, 20, 8]]_2`, `[[56, 30, 7]]_2`, `[[58, 18, 10]]_2`, `[[59, 19, 10]]_2`).
  - **`PG(4,4)` Quantum Caps Prior Credit (Bartoli et al., 2010):** We transparently credit **Bartoli, Faina, Marcugini & Pambianco (`arXiv:0905.1059`, 2010)** for `PG(4,4)` quantum caps of sizes 36 and 38. Our `[[36, 26, 4]]_2` and `[[38, 28, 4]]_2` are independent constructions that beat live `codetables.de` (`[3, 4] -> [4, 4]`), credited transparently alongside their 1-ancilla extensions `[[37, 26, 4]]_2` and `[[39, 28, 4]]_2` rather than claimed as world-firsts.
  - **3** small-block independent `GF(4)`-linear rediscoveries at `n <= 25` (`[[23, 9, 5]]_2`, `[[24, 4, 7]]_2`, `[[25, 7, 6]]_2`) still beat live `codetables.de` (untouched since 2005) but have prior Oct-Dec 2026 public claims (`elder-plinius/V3R1T4S #509`, `OpenRSI-Foundation/physics-commons #823`, and Luo et al. `arXiv:2611.07962`) and are credited transparently as independent constructions rather than world-firsts.
  - **13** tie Nov 2026 preprints at `n >= 53` while still beating live `codetables.de`; **0** are beaten.
- **Distance `d = 15` (6 records, all strict world-firsts, 7-error-correcting, in `wave9_d15/`):** `[[62, 4, 15]]_2`, `[[63, 4, 15]]_2`, `[[64, 4, 15]]_2`, `[[65, 4, 15]]_2`, `[[68, 6, 15]]_2`, `[[69, 6, 15]]_2` (3 primary pure `GF(4)`-linear bordered quasi-cyclic / quasi-twisted + 3 ancilla-extension propagation records; all beat live `d_LB = 14`; discovered via the 128-bit bit-sliced ISD+CRT engine `wave9_d15/qec_wave9_isd.c`; dual-verified by both independent 128-bit zero-float C99 Brouwer-Zimmermann verifiers over `GF(4)` (`wave8_d14/verify_exact_bz.c`) and binary symplectic `GF(2)^{2n}` (`wave8_d14/verify_exact_symp_gf2.c`), with `9/9` planted negative controls rejected across all 3 Wave 9 primaries; proactively deduplicated against Drake Stapleton 2026 Zenodo).
- **Distance `d = 14` (5 records, all strict world-firsts, in `wave8_d14/`):** `[[60, 5, 14]]_2`, `[[60, 6, 14]]_2`, `[[61, 5, 14]]_2`, `[[61, 6, 14]]_2`, `[[63, 7, 14]]_2` (3 primary pure `GF(4)`-linear quasi-cyclic / quasi-twisted + 2 propagation records; all beat live `d_LB = 13`; discovered via the 128-bit bit-sliced ISD+CRT engine `wave8_d14/qec_wave8_isd.c`; dual-verified by two independent 128-bit zero-float C99 Brouwer-Zimmermann verifiers over `GF(4)` (`wave8_d14/verify_exact_bz.c`) and binary symplectic `GF(2)^{2n}` (`wave8_d14/verify_exact_symp_gf2.c`), with `15/15` planted negative controls rejected across all 5 Wave 8 primaries).
- **Distance `d = 13` (15 records, all strict world-firsts, 6-error-correcting, in `wave7_d13/` + `wave8_d14/`):** `[[55, 4, 13]]_2`, `[[55, 5, 13]]_2`, `[[56, 5, 13]]_2`, `[[56, 6, 13]]_2`, `[[57, 6, 13]]_2`, `[[58, 6, 13]]_2`, `[[59, 6, 13]]_2`, `[[59, 7, 13]]_2`, `[[60, 7, 13]]_2`, `[[60, 8, 13]]_2`, `[[61, 8, 13]]_2`, `[[61, 9, 13]]_2`, `[[62, 8, 13]]_2`, `[[62, 9, 13]]_2`, `[[62, 10, 13]]_2` (8 primary pure bordered quasi-cyclic/quasi-twisted `GF(4)`-linear + 7 propagation records; all beat live `d_LB = 12`; dual-verified by both independent zero-float C99 Brouwer-Zimmermann verifiers over `GF(4)` and binary symplectic `GF(2)^{2n}`, with `33/33` Wave 7 and `15/15` Wave 8 planted negative controls rejected).
- **Distance `d = 12` (18 records, all strict world-firsts, in `wave6_d12/` + `wave7_d13/`):** `[[47, 3, 12]]_2`, `[[52, 5, 12]]_2`, `[[52, 6, 12]]_2`, `[[53, 6, 12]]_2`, `[[55, 9, 12]]_2`, `[[56, 9, 12]]_2`, `[[56, 10, 12]]_2`, `[[57, 9, 12]]_2`, `[[57, 10, 12]]_2`, `[[57, 11, 12]]_2`, `[[58, 9, 12]]_2`, `[[58, 10, 12]]_2`, `[[58, 11, 12]]_2`, `[[59, 9, 12]]_2`, `[[59, 10, 12]]_2`, `[[59, 11, 12]]_2`, `[[60, 12, 12]]_2`, `[[61, 12, 12]]_2` (10 primary pure bordered quasi-cyclic `GF(4)`-linear + 8 propagation records; all beat live `d_LB = 11`; dual-verified by both independent zero-float C99 Brouwer-Zimmermann verifiers over `GF(4)` and `GF(2)^{2n}`, with `17/17` Wave 6 and `33/33` Wave 7 planted negative controls rejected).
- **Distance `d = 11` (6 records, all strict world-firsts, 5-error-correcting, in `wave5_d11/`):** `[[44, 4, 11]]_2`, `[[46, 6, 11]]_2`, `[[47, 6, 11]]_2`, `[[49, 7, 11]]_2`, `[[50, 7, 11]]_2`, `[[50, 8, 11]]_2` (4 primary pure `GF(4)`-linear + 2 propagation records; all beat live `d_LB = 10` in the untouched small-block regime `44 <= n <= 50`; verified via exact Brouwer-Zimmermann minimum-distance proofs in `wave5_d11/verify_exact_bz.c`, `8/8` planted negative controls rejected, and standalone Magma replay `wave5_d11/verify_wave5_magma.m`).
- **Provably Optimal `d = 4` Cell Closures (`d_LB = d_UB`, 4 live `codetables.de` records, `[3, 4] -> [4, 4]`):**
  - `[[36, 26, 4]]_2` (in `qec_codetables/`, independent of Bartoli et al. `arXiv:0905.1059`)
  - `[[38, 28, 4]]_2` (in `optimal_closures_pg44/record_38_28_4.json`, pure `GF(4)`-linear, independent of Bartoli et al. `arXiv:0905.1059`)
  - `[[39, 28, 4]]_2` (in `optimal_closures_pg44/record_39_28_4.json`, impure 1-ancilla extension of `[[38, 28, 4]]_2`)
  - `[[37, 26, 4]]_2` (in `optimal_closures_pg44/record_37_26_4.json`, impure 1-ancilla extension of `[[36, 26, 4]]_2`)
- **Distance `d = 10` (11 records, all strict world-firsts):** `[[46, 9..10, 10]]_2`, `[[47, 9..10, 10]]_2`, `[[48, 9..10, 10]]_2`, `[[49, 10, 10]]_2`, `[[58, 18, 10]]_2`, `[[59, 18..19, 10]]_2`, `[[60, 19, 10]]_2` (beat live `d_LB = 9`, untouched since 2006)
- **Distance `d = 9` (22 records, all strict world-firsts):** `[[34, 4, 9]]_2` (untouched since 2005) through `[[59, 22, 9]]_2`, including `[[45, 13, 9]]_2`..`[[47, 13, 9]]_2`
- **Distance `d = 8` (20 records):** `[[45, 17, 8]]_2` through `[[81, 45, 8]]_2`, including Dihedral `D_{11}` `[[48, 19..20, 8]]_2` and `[[49, 20, 8]]_2`
- **Distance `d = 7` (32 records):** `[[24, 4, 7]]_2` through `[[137, 103, 7]]_2`, including `[[60, 33..34, 7]]_2`, `[[61, 34, 7]]_2`, `[[62, 34, 7]]_2`
- **Distance `d = 6` (15 records):** `[[25, 7, 6]]_2` through `[[61, 39, 6]]_2`, including `[[53, 32, 6]]_2`
- **Distance `d = 5` (13 records):** `[[23, 9, 5]]_2`, `[[53, 37, 5]]_2`, and `[[133, 111, 5]]_2` through `[[145, 122, 5]]_2`

Full parameter table, constructions, literature cross-check, and Magma replay scripts in `qec_codetables/README.md`, `qec_codetables/literature_crosscheck_2026_12.json`, `qec_codetables/verify_records_magma.m`, `optimal_closures_pg44/verify_optimal_closures.m`, `wave5_d11/wave5_manifest.json`, `wave5_d11/verify_wave5_magma.m`, `wave6_d12/wave6_manifest.json`, `wave7_d13/wave7_manifest.json`, `wave8_d14/wave8_manifest.json`, and `wave9_d15/wave9_manifest.json`.

Verify all 114 records in `qec_codetables/` (zero floats, zero asserts, two independent verifiers + 10/10 negative controls), the 3 `PG(4,4)` closures in `optimal_closures_pg44/`, the 6 `d = 11` records in `wave5_d11/`, the 9 `d = 12` records in `wave6_d12/`, the 21 `d = 12, 13` records in `wave7_d13/`, the 8 `d = 13, 14` records in `wave8_d14/`, and the 6 `d = 15` records in `wave9_d15/` (release `v1.5.0`):
```bash
python3 -W error qec_codetables/verify_qec_code.py
python3 -W error qec_codetables/verify_qec_independent.py
python3 -W error optimal_closures_pg44/build_and_verify_certs.py
cc -O3 -pthread -o /tmp/verify_exact_bz wave8_d14/verify_exact_bz.c
cc -O3 -pthread -o /tmp/verify_exact_symp_gf2 wave8_d14/verify_exact_symp_gf2.c
```

### 2. Strict Sharpenings of Gopalakrishnan & Vasseur `arXiv:2610.20724` (`gopalakrishnan_2610_20724/`)
- **Theorem 1 (All finite `q >= 1`, `U_q(sl_2)`-symmetric chains, zero new assumptions):** Strictly sharpens SM Eq. (15) and Main Text Eq. (4) for every `L >= 2`, every site `1 <= x <= L`, and every finite `q >= 1` (`324/169 = 1.917x` exact rational Mazur boost at the paper's `q = 5` benchmark; `4.0x` at `q = 1`).
- **Theorem 2 (Crystal limit `q = infinity`):** Multi-charge Mazur-Suzuki bound raises the exact asymptotic center constant from `4/pi^2 ~= 0.405285` to `(sqrt(3) + (3/sqrt(2)) ln(sqrt(3) + sqrt(2))) / pi ~= 1.3252965` (`3.270038x` exact sharpening).

Verify (`278 ms`, zero floats, zero asserts, `10/10` negative controls rejected):
```bash
python3 -W error gopalakrishnan_2610_20724/verify_sarang_bound.py
```

### 3. Exact Rational `d = 1801` Witness for the Collins-Gisin `I_3322` Bell Inequality (`bell_i3322/`)
- Explicit finite-dimensional rational Pythagorean-triple quantum strategy (`d = 1801`) achieving `0.25087538451397653561733661094595129890132197397147647558223828...` (~48 orders of magnitude tighter gap to `q_dagger` than Besevic Dec 2026 `d = 501`, strictly exceeding Krohn-Grimberghe's 55-digit truncated floor by `+8.22e-56`), paired with an exact rational NPA-3 upper-bound certificate (`10/10` negative controls rejected).

Verify:
```bash
python3 -W error bell_i3322/verify_i3322.py
```
