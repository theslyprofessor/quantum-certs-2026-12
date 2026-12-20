# Zero-Float Certified Quantum Coding, Many-Body Coherence, and Nonlocality Certificates

Author: Nakul Tiruviluamala (`@theslyprofessor`), Southwestern College  
Date: 19-20 December 2026  
AI Disclosure: Prepared with AI assistance under Nakul Tiruviluamala's direction, audit, and independent zero-float verification. All claims are machine-checkable via the standalone verifiers below.

## Contents

### 1. Seventy-Four New Qubit Stabilizer Code Records (`qec_codetables/`)
Seventy-four strictly new `[[n, k, d]]_2` quantum stabilizer codes beating Markus Grassl's live `codetables.de` lower bounds (44 brand-new primary pure `GF(4)`-linear constructions + 30 ancilla-extension/subcode propagation records, all checked live against `codetables.de` on 20 Dec 2026):
- **Nov-Dec 2026 Literature Cross-Check (`literature_crosscheck_2026_12.json`):** **61 / 74** are strict world-firsts even beyond Girard (`arXiv:2611.08744`, `n >= 53`), Marchesi (`marcomarchesi/qecc`, `n >= 83`), and Polloli (`Hugo-Polloli/codetables-records-2026`); **35 / 35** at `n <= 52` are strict world-firsts; **13** tie Nov 2026 preprints while still beating live `codetables.de`; **0** are beaten.
- **Distance `d = 10` (7 records, all `n <= 49` world-firsts):** `[[46, 9..10, 10]]_2`, `[[47, 9..10, 10]]_2`, `[[48, 9..10, 10]]_2`, `[[49, 10, 10]]_2` (beat live `d_LB = 9`, untouched since 2006)
- **Distance `d = 9` (10 records, all `n <= 49` world-firsts):** `[[34, 4, 9]]_2` (untouched since 2005), `[[38, 6, 9]]_2`, `[[40, 8, 9]]_2`, `[[41, 9, 9]]_2`, `[[44, 11..12, 9]]_2`, `[[45, 12, 9]]_2`, `[[48, 13..14, 9]]_2`, `[[49, 14, 9]]_2` (beat live `d_LB = 8`)
- **Distance `d = 8` (17 records):** `[[45, 17, 8]]_2`, `[[46, 17, 8]]_2`, `[[47, 17, 8]]_2`, `[[49, 19, 8]]_2`, `[[51, 21, 8]]_2`, `[[61, 29, 8]]_2`, `[[75, 39..41, 8]]_2`, `[[76, 41..42, 8]]_2`, `[[77, 42..43, 8]]_2`, `[[78, 43..44, 8]]_2`, `[[79, 44, 8]]_2`, `[[81, 45, 8]]_2` (beat live `d_LB = 7`)
- **Distance `d = 7` (19 records):** `[[33, 11, 7]]_2`, `[[34, 11..12, 7]]_2`, `[[38, 14, 7]]_2`, `[[40, 16, 7]]_2`, `[[41, 16, 7]]_2`, `[[50, 24, 7]]_2`, `[[77, 47, 7]]_2`, `[[79, 49, 7]]_2`, `[[90, 60, 7]]_2`, `[[99, 67, 7]]_2`, `[[100, 67..68, 7]]_2`, `[[101, 68, 7]]_2`, `[[104, 71..72, 7]]_2`, `[[107, 75, 7]]_2`, `[[108, 75, 7]]_2`, `[[123, 89, 7]]_2`, `[[137, 103, 7]]_2` (beat live `d_LB = 6`)
- **Distance `d = 6` (9 records):** `[[43, 23, 6]]_2`, `[[45, 25, 6]]_2`, `[[47, 27, 6]]_2`, `[[52, 30..32, 6]]_2`, `[[53, 30, 6]]_2`, `[[55, 33, 6]]_2`, `[[57, 35, 6]]_2` (beat live `d_LB = 5`)
- **Distance `d = 5` (12 records):** `[[133, 111, 5]]_2` through `[[145, 122, 5]]_2` (beat live `d_LB = 4`)

Full parameter table, constructions, literature cross-check, and Magma replay script in `qec_codetables/README.md`, `qec_codetables/literature_crosscheck_2026_12.json`, and `qec_codetables/verify_records_magma.m`.

Verify all 74 records (zero floats, zero asserts, two independent verifiers + 10/10 negative controls):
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
