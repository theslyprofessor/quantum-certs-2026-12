# Zero-Float Certified Quantum Coding, Many-Body Coherence, and Nonlocality Certificates

Author: Nakul Tiruviluamala (`@theslyprofessor`), Southwestern College  
Date: 19-20 December 2026  
AI Disclosure: Prepared with AI assistance under Nakul Tiruviluamala's direction, audit, and independent zero-float verification. All claims are machine-checkable via the standalone verifiers below.

## Contents

### 1. Six New Qubit Stabilizer Code Records (`qec_codetables/`)
Six strictly new `[[n, k, d]]_2` quantum stabilizer codes beating Markus Grassl's live `codetables.de` lower bounds (checked 20 Dec 2026):
- `[[33, 11, 7]]_2` (pure, beats live `d_LB = 6`)
- `[[34, 11, 7]]_2` (degenerate extension, beats live `d_LB = 6`)
- `[[55, 33, 6]]_2` (pure, beats live `d_LB = 5`)
- `[[90, 60, 7]]_2` (pure, beats live `d_LB = 6`)
- `[[99, 67, 7]]_2` (pure, beats live `d_LB = 6`)
- `[[100, 67, 7]]_2` (degenerate extension, beats live `d_LB = 6`)

Verify (zero floats, zero asserts, two independent verifiers + Magma script):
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
