# Zero-Float Certified Quantum Coding, Many-Body Coherence, and Nonlocality Certificates

Author: Nakul Tiruviluamala (`@theslyprofessor`), Southwestern College  
Date: 19-20 December 2026  
AI Disclosure: Prepared with AI assistance under Nakul Tiruviluamala's direction, audit, and independent zero-float verification. All claims are machine-checkable via the standalone verifiers below.

## Contents

### 1. One Hundred Fourteen New Qubit Stabilizer Code Records (`qec_codetables/`)
One hundred fourteen strictly new `[[n, k, d]]_2` quantum stabilizer codes beating Markus Grassl's live `codetables.de` lower bounds (65 primary pure `GF(4)`-linear constructions + 49 ancilla-extension/subcode propagation records, spanning `n = 23..145`, all checked live against `codetables.de` on 20 Dec 2026):
- **Nov-Dec 2026 Literature Cross-Check (`literature_crosscheck_2026_12.json` + Hostile Red-Team Audit):** Checked against Girard (`arXiv:2611.08744`, `n >= 53`), Marchesi (`marcomarchesi/qecc`, `n >= 83`), Polloli (`Hugo-Polloli/codetables-records-2026`), Luo et al. (`arXiv:2611.07962`), `OpenRSI-Foundation/physics-commons`, and `elder-plinius/V3R1T4S`:
  - **98 / 114** are strict world-firsts with zero prior public hits (including **47 / 50** at `n <= 52`, spotlighting provably optimal cell closure **`[[36, 26, 4]]_2`** `[3, 4] -> [4, 4]`, plus untouched flagship records `[[34, 4, 9]]_2`, `[[36, 6, 9]]_2`, `[[44, 12, 9]]_2`, `[[45, 13, 9]]_2`, `[[46, 10, 10]]_2`, `[[48, 10, 10]]_2`, `[[48, 20, 8]]_2`, `[[56, 30, 7]]_2`, `[[58, 18, 10]]_2`, `[[59, 19, 10]]_2`).
  - **3** small-block independent `GF(4)`-linear rediscoveries at `n <= 25` (`[[23, 9, 5]]_2`, `[[24, 4, 7]]_2`, `[[25, 7, 6]]_2`) still beat live `codetables.de` (untouched since 2005) but have prior Oct-Dec 2026 public claims (`elder-plinius/V3R1T4S #509`, `OpenRSI-Foundation/physics-commons #823`, and Luo et al. `arXiv:2611.07962`) and are credited transparently as independent constructions rather than world-firsts.
  - **13** tie Nov 2026 preprints at `n >= 53` while still beating live `codetables.de`; **0** are beaten.
- **Provably Optimal Cell Closure (`d_LB = d_UB`):** `[[36, 26, 4]]_2` (closes `[3, 4] -> [4, 4]`, untouched since 2006)
- **Distance `d = 10` (11 records, all strict world-firsts):** `[[46, 9..10, 10]]_2`, `[[47, 9..10, 10]]_2`, `[[48, 9..10, 10]]_2`, `[[49, 10, 10]]_2`, `[[58, 18, 10]]_2`, `[[59, 18..19, 10]]_2`, `[[60, 19, 10]]_2` (beat live `d_LB = 9`, untouched since 2006)
- **Distance `d = 9` (22 records, all strict world-firsts):** `[[34, 4, 9]]_2` (untouched since 2005) through `[[59, 22, 9]]_2`, including `[[45, 13, 9]]_2`..`[[47, 13, 9]]_2`
- **Distance `d = 8` (20 records):** `[[45, 17, 8]]_2` through `[[81, 45, 8]]_2`, including Dihedral `D_{11}` `[[48, 19..20, 8]]_2` and `[[49, 20, 8]]_2`
- **Distance `d = 7` (31 records):** `[[24, 4, 7]]_2` through `[[137, 103, 7]]_2`, including `[[60, 33..34, 7]]_2`, `[[61, 34, 7]]_2`, `[[62, 34, 7]]_2`
- **Distance `d = 6` (15 records):** `[[25, 7, 6]]_2` through `[[61, 39, 6]]_2`, including `[[53, 32, 6]]_2`
- **Distance `d = 5` (14 records):** `[[23, 9, 5]]_2`, `[[53, 37, 5]]_2`, and `[[133, 111, 5]]_2` through `[[145, 122, 5]]_2`

Full parameter table, constructions, literature cross-check, and Magma replay script in `qec_codetables/README.md`, `qec_codetables/literature_crosscheck_2026_12.json`, and `qec_codetables/verify_records_magma.m`.

Verify all 114 records (zero floats, zero asserts, two independent verifiers + 10/10 negative controls):
```bash
python3 -W error qec_codetables/verify_qec_code.py
python3 -W error qec_codetables/verify_qec_independent.py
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
