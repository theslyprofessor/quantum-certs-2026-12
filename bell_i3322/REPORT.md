# Certified Quantum Bounds for the Collins-Gisin I_3322 Bell Inequality

**Directory:** `/Users/ntiruviluamala/math-wave/physics_bell_i3322/`
**Date:** 2026-12-20
**Status:** Verified locally (zero-float exact rational verifier, 0 asserts, 10/10 planted negative controls rejected). Not published or submitted.

## 1. Bell Functional Convention

We use the standard symmetric +/-1 correlation form of the Collins-Gisin `I_3322` Bell inequality for 3 binary projective observables per party (`A_0, A_1, A_2` for Alice and `B_0, B_1, B_2` for Bob, satisfying `A_x^2 = B_y^2 = I`, `[A_x, B_y] = 0`):

```text
I_3322^sym = -1 + (1/4) * ( -A0 - A1 - B0 - B1
                            - A0*B0 - A0*B1 - A0*B2
                            - A1*B0 - A1*B1 + A1*B2
                            - A2*B0 + A2*B1 )
```

Exhaustive exact evaluation over all `2^6 = 64` deterministic local assignments `a_x, b_y in {-1, +1}` certifies the classical local bound `beta_L(I_3322) = 0`.

## 2. Live 2024-2026 Literature Record

A wave of breakthroughs in August-December 2026 resolved the 2010 Pal-Vertesi conjecture (proving finite-dimensional non-attainment and spatial attainment in infinite dimension) and dramatically tightened certified numerical bounds on `I_3322^Q`:

| Work | Citation / Identifier | Scope | Certified Lower Bound | Certified Upper Bound |
| :--- | :--- | :--- | :--- | :--- |
| Pal & Vertesi (2010) | `arXiv:1006.3032`, Phys. Rev. A 82, 022116 | Numerical tridiagonal family | `~0.250875384514` (numerical) | `~0.25087556` (NPA-3) |
| Pauwels (Aug 2026) | `arXiv:2608.29734` | Non-attainment in finite dim (Lean 4 core) | `n = 399` numerical | `0.25087540` (NPA-4) |
| Krohn-Grimberghe (Aug 2026) | `arXiv:2609.29693`, Zenodo `10.5281/zenodo.22160086` | Exact Jacobi-map + 3-remainder commuting bound | `0.2508753845139765356173366109459512989013219739714764755` (width `10^-55`) | Same interval (width `10^-55`) |
| Douglas (Sep 2026) | `arXiv:2609.05555` | Spatial attainment + `D(eps) = Theta(log(1/eps))` | `0.2508753845015185` | `0.250875388108398` |
| Coladangelo (Sep 2026) | `arXiv:2609.06038` | Infinite-dimension requirement proof | N/A (structural proof) | N/A |
| Besevic (Dec 2026) | `hexagon:2612.01128`, Zenodo `10.5281/zenodo.25068509`, `ivan-fr/i3322-quantum-sandwich-lean4` | Pure-kernel Lean 4.36.0 exact Q two-sided sandwich | `0.2508753845139523` (explicit `d = 501` rational Pythagorean witness) | `0.2508753845157764` (Full NPA-4 NC-SOS over `C_qc`, `N = 244`) |

## 3. Our Certified Exact Results

### 3.1 Explicit Finite-Dimensional Exact Rational Lower Bound (`d = 1801`)

Using a folded-chain ordering of the Pal-Vertesi tridiagonal strategy (`d = 2m + 1`, `B_x = A_x`, `m` shifted `2x2` reflection blocks plus anti-diagonal state `|psi> = sum_k psi_k |k, d-1-k>`), the coupled eigenpair + angle stationarity Jacobian is strictly banded (half-bandwidth `<= 11`) with a 1-dimensional Schur border for `(lambda, ||psi||^2 = 1)`. Running arbitrary-precision banded Newton (`mpmath`, 85 decimal digits) converges quadratically in 3 iterations (`max|F_sc| < 3e-85`), after which each angle `tan(theta_j / 2)` is rounded via continued fractions to an exact rational Pythagorean triple `(p_j, q_j)` satisfying `c_j^2 + s_j^2 = 1` identically in `Q`.

Dimension ladder results (all exact rational Rayleigh quotients verified in `Q`):

| Local Dim `d` (`m`) | Exact Rational Lower Bound (truncated) | Gap to `q_dagger` | Comparison |
| :--- | :--- | :--- | :--- |
| `501` (`250`) | `0.250875384513976535501961660276...` | `1.15e-19` | `210,000x` tighter than Besevic (`d=501`, gap `2.42e-14`) |
| `1001` (`500`) | `0.25087538451397653561733661094595129347...` | `5.42e-36` | 35 exact digits of `q_dagger` |
| `1801` (`900`) | `0.25087538451397653561733661094595129890132197397147647558223828...` | `~4.1e-62` | **60 exact digits of `q_dagger`** (confirmed via `d=2001`: `...5822383263...`) |

Certified lower-bound comparison:
- **Beats Besevic (Dec 2026) explicit finite-dimensional rational witness** (`d = 501`, `0.2508753845139523`) by `+2.42356e-14` (reducing the gap to `q_dagger` by ~48 orders of magnitude, from `2.42e-14` to `~4.1e-62`).
- **Matches all 55 published digits of Krohn-Grimberghe (`arXiv:2609.29693`)** and strictly exceeds the 55-digit truncated floor (`0.2508753845139765356173366109459512989013219739714764755`) by `+8.223828e-56` via an explicit finite-dimensional rational quantum strategy in `Q^1801 x Q^1801`.

### 3.2 Dual NPA Level 3 Exact Rational Upper Bound (`N = 88`, over `C_qc`)

We solved the dual NPA Level 3 SDP (`N = 88` reduced monomials, 868 canonical words, 1,241 reduced words) with Clarabel, projected the dual matrix `Z` exactly onto the rational affine subspace matching `beta_UB * 1 - I_3322^sym` with zero algebraic residual, shifted by `eps_q * I_88` (`eps_q = 1.1e-9`) for strict positive definiteness, and certified `Z > 0` via exact rational Gershgorin congruence:

```text
M = L_inv * Z * L_inv^T    (computed in exact flint.fmpq_mat)
M_ii - sum_{j != i} |M_ij| > 0  for all i = 0..87   (min margin = 1.000000 > 0)
```

Certified exact rational upper bound over all commuting-operator Hilbert spaces `C_qc`:

```text
beta_UB(NPA-3) = 10035026353 / 40000000000 = 0.250875658825
```

### 3.3 Honest Record Framing

- **Lower bound (explicit finite-dimensional constructive witness):** **NEW RECORD** for an explicit finite-dimensional exact rational quantum strategy (`d = 1801`, 60 exact digits of `q_dagger`, improving on Besevic's Dec 2026 `d = 501` rational witness by ~48 orders of magnitude in gap to `q_dagger`, and exceeding the 55-digit truncated floor of Krohn-Grimberghe `arXiv:2609.29693` by `+8.22e-56`).
- **Upper bound (`C_qc`):** **DOES NOT BEAT** the 2026 live upper-bound records. Our exact rational NPA Level 3 certificate (`0.250875658825`) is a self-contained, zero-float commuting-operator proof, but lies above Full NPA Level 4 (`0.2508753845157764`, Besevic Dec 2026) and Krohn-Grimberghe's `10^-55` operator-positive three-remainder upper bound (`arXiv:2609.29693`).

## 4. Harness^2 Zero-Float Verification & Negative Controls

Verifier: `/Users/ntiruviluamala/math-wave/physics_bell_i3322/verify_i3322.py`
Command: `/Users/ntiruviluamala/math-wave/C_36a_v1/.venv/bin/python -u /Users/ntiruviluamala/math-wave/physics_bell_i3322/verify_i3322.py`

- **AST self-audit:** `0` `assert` statements, `0` float literals, `0` `float()` calls, `0` banned imports (`numpy`, `scipy`, `math`, `mpmath`, `cvxpy`, `torch`).
- **SHA-256 verification:** Passed for both `i3322_lower_d1801.json` and `i3322_upper_npa3.json`.
- **Classical bound:** `0` verified exhaustively over all 64 assignments.
- **Lower bound (`d = 1801`):** Full sparse `1801 x 1801` exact `Fraction` symmetry (`A_x^T = A_x`), involution/projector (`A_x^2 = I`), unit-norm (`Tr(rho) = 1`), and exact tensor-product Rayleigh quotient verified in `8,826 ms`.
- **Upper bound (`NPA-3`, `N = 88`):** Exact `Q` symmetry (`Z = Z^T`), invertible `L_inv`, exact `flint.fmpq_mat` Gershgorin strict diagonal dominance (`Z > 0`), and exact zero-residual word expansion across all 1,241 reduced words verified in `40 ms`.
- **Planted negative controls:** **10/10 strictly rejected** in `8,507 ms`:
  1. `non_projector_measurement` (rejected on `A_0^2[0,0] != 1`)
  2. `non_unit_norm_state` (rejected on `Tr(rho) != 1`)
  3. `non_psd_dual` (rejected on Gershgorin margin `< 0`)
  4. `overclaimed_lb` (rejected on `beta_lb < claimed_lb`)
  5. `underclaimed_ub` (rejected on `beta_ub > claimed_ub`)
  6. `sign_flip_bell_coeff` (rejected on NC-SOS word residual)
  7. `corrupt_sha256` (rejected on SHA-256 mismatch)
  8. `classical_bound_tamper` (rejected on exhaustive classical max `0 != -1`)
  9. `asymmetric_dual_matrix` (rejected on `Z[0,1] != Z[1,0]`)
  10. `non_commuting_word_tamper` (rejected on NC-SOS word residual)
- **Total verifier runtime:** `17.38 s` (`17,381 ms`).

## 5. Artifact Manifest

- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/solve_lb_highprec.py` (banded-Newton arbitrary-precision solver)
- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/solve_ub_npa.py` (NPA Level 3 dual SDP + exact rational Gershgorin certifier)
- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/i3322_lower_d1801.json` (`sha256: 1837f74d0e434e338c647cbd2223165e720faea740d05afa8dcd6e87ad4f2fd0`)
- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/i3322_upper_npa3.json` (`sha256: 152ceb75b52d42f693cf4fe40e2c9600414ca28435a48bf4f22495b83739eac5`)
- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/SHA256SUMS`
- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/verify_i3322.py` (Harness^2 zero-float exact rational verifier)
- `/Users/ntiruviluamala/math-wave/physics_bell_i3322/REPORT.md` (this report)
