# Strict Certified Sharpenings of arXiv:2610.20724

**Target Paper:** S. Gopalakrishnan and R. Vasseur, *Long-lived local coherences at high temperature from frozen domain walls*, `arXiv:2610.20724` (Oct. 2026).

**Summary:** We establish two complementary, strictly stronger rigorous bounds that sharpen the finite-size static overlap bound, the finite-size Mazur plateau bound, and (under the paper's same Lieb-Robinson + non-undershoot assumption) the finite-time autocorrelation bound of `arXiv:2610.20724`:

1. **Theorem 1 (Finite $q \ge 1$, all $U_q(sl_2)$-symmetric chains):** Sharpens SM Eq. (15), SM Eq. (17), Main Text Eq. (4) (`\label{eq:plateau}`), and Main Text Eq. (5) (`\label{eq:lcbound}`) using only the authors' own proved (and Lean 4-verified) Appendix A inequalities Eq. (A23) and Eq. (A28) together with an elementary 5-line algebraic lemma. At finite $q \ge 1$, the overlap bound increases by an exact rational factor $\frac{(q+1)^2}{q^2+1} > 1$ (on odd-$\ell$ centered windows and asymptotically for all bulk sites), and the Mazur plateau and finite-time bounds increase by $\left(\frac{(q+1)^2}{q^2+1}\right)^2 > 1$ (e.g., $\frac{324}{169} \approx 1.917\times$ at the paper's benchmark $q = 5$, $\frac{81}{25} = 3.24\times$ at $q = 2$, and $4\times$ at $q = 1$; keeping the full $O_{a,0}(q)$ series gives $1.942\times$ at $q = 5$ and $(\pi/2)^4 \approx 6.088\times$ at $q = 1$).
2. **Theorem 2 (Crystal limit $q = \infty$: Fredkin chain and $U_q(sl_2)$-symmetric folded XXZ chain):** Sharpens Main Text Eq. (4) (`\label{eq:plateau}`), Main Text Eq. (5) (`\label{eq:lcbound}`), and SM Eq. (17)-(18) via the mutually orthogonal crystal-sector Mazur operators $\mathcal{R}_{d,u} = \tilde{e} P_{d,u}$. Strictly improves the finite-size Mazur bound for every $L \ge 2$ and every site $1 \le x \le L$, and raises the exact asymptotic center constant from
   $$\frac{4}{\pi^2} \approx 0.405285 \qquad \text{to} \qquad C_{\mathrm{sec}} = \frac{\sqrt{3} + \frac{3}{\sqrt{2}} \ln(\sqrt{3} + \sqrt{2})}{\pi} = \frac{\sqrt{3}}{\pi}\left(1 + \sum_{n=0}^{\infty} \frac{(2/3)^n}{2n+1}\right) \approx 1.325297,$$
   an exact **$3.270038\times$** sharpening.

Both theorems are certified by a Harness^2 zero-float pure-Python verifier ([verify_sarang_bound.py](file:///Users/ntiruviluamala/math-wave/sarang_2610_20724/verify_sarang_bound.py)) with AST self-audit (`0` floats, `0` true divisions, `0` asserts) and `10/10` planted negative controls rejected in ~300 ms.

---

## 1. Exact Quoted Equations from `arXiv:2610.20724`

- **SM Eq. (15) (Static Overlap Inequality, Lean 4-verified in Appendix A):**
  For every chain length $L \ge 1$, site $1 \le x \le L$, and $q \ge 1$,
  $$\langle \sigma_x^- \mathcal{R}_q \rangle \ge p_{L,x} \equiv 2^{-L} \binom{x-1}{\lfloor (x-1)/2 \rfloor} \binom{L-x}{\lfloor (L-x)/2 \rfloor}.$$
- **Main Text Eq. (4) (`\label{eq:plateau}`) / SM Eq. (17)-(18) (Finite-Size Mazur Bound):**
  $$\overline{C} \ge B_{\mathrm{GV}}(L, x) \equiv \frac{p_{L,x}^2}{1 - 2^{-L}\binom{L}{\lfloor L/2 \rfloor}} \sim \frac{4}{\pi^2 L^2} \approx \frac{0.405285}{L^2} \qquad (x = \lfloor L/2 \rfloor).$$
- **Main Text Eq. (5) (`\label{eq:lcbound}`) / SM Eq. (24) (Finite-Time Bound under Lieb-Robinson + Non-Undershoot):**
  $$\tilde{C}(t) \equiv \frac{1}{t}\int_t^{2t} C(\tau)\,d\tau \gtrsim \frac{1}{4\pi^2 v^2 t^2} \approx \frac{0.025330}{v^2 t^2}.$$
- **Appendix A Eq. (A23) and Eq. (A28) (Key Intermediate Inequalities):**
  For all half-integers $a, b \ge 0$ and all $q \ge 1$,
  $$O_{a,b}(q) \ge O_{a,0}(q) O_{0,b}(q) \ge 1, \qquad \mathrm{Tr}(\sigma_x^- \mathcal{R}_q) = \sum_{a,b} m_a^{(x-1)} m_b^{(L-x)} O_{a,b}(q),$$
  where $m_j^{(n)} = \binom{n}{n/2 - j} - \binom{n}{n/2 - j - 1}$ (SM Eq. (A29)) and $O_{0,b}(q) = O_{b,0}(q)$ (SM Eq. (A22)).

---

## 2. Theorem 1: Strict Finite-$q$ Sharpening for All $U_q(sl_2)$-Symmetric Chains

### Statement

**Lemma 1 (Uniform Lower Bound on $O_{a,0}(q)$ for $a \ge 1/2$).**
Let $O_{a,0}(q)$ be defined as in SM Eq. (A16)-(A21), with $r = 2a + 1 \ge 2$ and $q \ge 1$. Then
$$O_{a,0}(q) \ge O_{1/2, 0}(q) = \frac{q + 1}{\sqrt{q^2 + 1}} > 1.$$

**Theorem 1 (Finite-$q$ Static Overlap and Mazur Sharpening).**
Under the exact same hypotheses as SM Eq. (15) and Eq. (17) (any open spin-$1/2$ chain of length $L \ge 1$ with a Hermitian $U_q(sl_2)$-symmetric Hamiltonian, any site $1 \le x \le L$, and any $q \ge 1$),
$$\langle \sigma_x^- \mathcal{R}_q \rangle \ge \Phi_{L,x}(q) \equiv 2^{-L} \left(\sum_a m_a^{(x-1)} O_{a,0}(q)\right)\left(\sum_b m_b^{(L-x)} O_{b,0}(q)\right) \ge p_{L,x}\,\gamma_{x-1}(q)\,\gamma_{L-x}(q),$$
where
$$\gamma_n(q) \equiv r_n + (1 - r_n)\frac{q+1}{\sqrt{q^2+1}}, \qquad r_n \equiv \frac{m_0^{(n)}}{\binom{n}{\lfloor n/2 \rfloor}} = \begin{cases} 0 & \text{if } n \text{ is odd,} \\ \frac{2}{n+2} & \text{if } n \text{ is even.} \end{cases}$$
In particular:
1. For every $L \ge 2$, every $1 \le x \le L$, and every finite $q \ge 1$, $\gamma_{x-1}(q)\gamma_{L-x}(q) > 1$ strictly.
2. Whenever both $x - 1$ and $L - x$ are odd (including every centered window $W = [x-\ell, x+\ell]$ of length $L = 2\ell + 1$ with odd $\ell$), $r_{x-1} = r_{L-x} = 0$, giving the exact rational enhancement with no $O(1/L)$ correction:
   $$\langle \sigma_x^- \mathcal{R}_q \rangle \ge \frac{(q+1)^2}{q^2+1}\,p_{L,x}, \qquad \overline{C} \ge \left(\frac{(q+1)^2}{q^2+1}\right)^2 B_{\mathrm{GV}}(L, x).$$
3. As $L \to \infty$ at fixed $q \ge 1$, the centered Mazur bound and (under the paper's same Lieb-Robinson + non-undershoot assumption) finite-time bound sharpen to:
   $$\overline{C} \ge \left(\frac{(q+1)^2}{q^2+1}\right)^2 \frac{4}{\pi^2 L^2} + o(L^{-2}), \qquad \tilde{C}(t) \gtrsim \left(\frac{(q+1)^2}{q^2+1}\right)^2 \frac{1}{4\pi^2 v^2 t^2}.$$
   Keeping the full $\Phi_{L,x}(q)$ gives the asymptotic factor $O_{\infty,0}(q)^4$, where
   $$O_{\infty,0}(q) = \sum_{k=0}^{\infty} \left(q^{-k}\sqrt{1 - q^{-2(k+1)}} - q^{-(k+1)}\sqrt{1 - q^{-2k}}\right).$$

### Proof of Lemma 1 (5-Line Elementary Algebraic Core)

Set $\varrho = q^{-1} \in (0, 1]$, $x = \varrho^2 \in (0, 1]$, and $[n]_x = 1 + x + \dots + x^{n-1}$ (which is continuous at $x = 1$, where $[n]_1 = n$). From SM Eq. (A17)-(A21), $u_k = \sqrt{[k]_x / [r]_x}$, $v_k = x^{k/2}\sqrt{[r-k]_x / [r]_x}$, $\cos\theta_k = u_k$, $\sin\theta_k = v_k$ with $\pi/2 = \theta_0 > \theta_1 > \dots > \theta_r = 0$, and $O_{a,0}(q) = \sum_{k=0}^{r-1} \sin(\Delta\theta_k)$ where $\Delta\theta_k = \theta_k - \theta_{k+1} \in (0, \pi/2)$ and $\sin(\Delta\theta_k) = U_k - V_k$.

We show $\sin(\Delta\theta_k) \le \frac{1}{\sqrt{1+x}} = \sin(\frac{\pi}{2} - \arctan\varrho)$ for every $0 \le k \le r-1$:
- For $k = 0$: $(U_0 - V_0)^2 = u_1^2 = 1/[r]_x \le 1/[2]_x = 1/(1+x)$ since $r \ge 2$.
- For $k = r - 1$: $(U_{r-1} - V_{r-1})^2 = v_{r-1}^2 = x^{r-1}/[r]_x \le x/(1+x) \le 1/(1+x)$.
- For $1 \le k \le r - 2$: let $m = r - k \ge 2$. Then $[k]_x \ge 1$, $[k+1]_x \ge [k]_x$, and $[m]_x = 1 + x[m-1]_x \le (1+x)[m-1]_x$ (since $[m-1]_x \ge 1$). Therefore
  $$\sqrt{[k]_x [k+1]_x} \ge [k]_x > \sqrt{\frac{x}{1+x}}[k]_x, \qquad x^{k+1/2}\sqrt{[m]_x [m-1]_x} \ge \sqrt{\frac{x}{1+x}}\,x^k [m]_x.$$
  Summing and dividing by $[r]_x = [k]_x + x^k [m]_x$ gives $u_{k+1}u_k + v_{k+1}v_k > \sqrt{x/(1+x)}$, so
  $$(U_k - V_k)^2 = 1 - (u_{k+1}u_k + v_{k+1}v_k)^2 < 1 - \frac{x}{1+x} = \frac{1}{1+x}.$$

Hence $0 \le \Delta\theta_k \le M \equiv \frac{\pi}{2} - \arctan\varrho \in [\frac{\pi}{4}, \frac{\pi}{2})$ for all $k$, with $\sum_{k=0}^{r-1} \Delta\theta_k = \frac{\pi}{2}$. Because $\sin$ is concave on $[0, \pi/2]$, replacing any pair of interior entries $(s, t) \in (0, M)^2$ by $(0, s+t)$ (if $s+t \le M$) or $(M, s+t-M)$ (if $s+t > M$) never increases $\sum \sin(\Delta\theta_k)$. At termination the vector has at most one interior entry and must equal $(M, \frac{\pi}{2} - M, 0, \dots, 0)$ up to permutation, yielding
$$O_{a,0}(q) \ge \sin M + \sin\left(\frac{\pi}{2} - M\right) = \frac{1+\varrho}{\sqrt{1+\varrho^2}} = \frac{q+1}{\sqrt{q^2+1}}. \qquad \square$$

### Benchmark Comparison (Theorem 1 vs. `arXiv:2610.20724` Main Text Eq. (4))

| $q$ | Rational overlap factor $\frac{(q+1)^2}{q^2+1}$ | Rational Mazur factor $\left(\frac{(q+1)^2}{q^2+1}\right)^2$ | Full $\Phi$ Mazur factor $O_{\infty,0}(q)^4$ |
|---:|---:|---:|---:|
| $1$ | $2$ | $4$ (`4.000x`) | $(\pi/2)^4 \approx 6.088\times$ |
| $2$ | $9/5 = 1.800$ | $81/25$ (`3.240x`) | $3.689\times$ |
| $3$ | $8/5 = 1.600$ | $64/25$ (`2.560x`) | $2.689\times$ |
| $5$ (paper benchmark) | $18/13 \approx 1.385$ | $324/169$ (`1.917x`) | $1.942\times$ |
| $10$ | $121/101 \approx 1.198$ | $14641/10201$ (`1.435x`) | $1.438\times$ |
| $q \to \infty$ | $1 + 2/q + O(q^{-2})$ | $1 + 4/q + O(q^{-2})$ | $1 + 4/q + O(q^{-2})$ |

---

## 3. Theorem 2: Exact Sector-Resolved Mazur Bound in the Crystal Limit ($q = \infty$)

At $q = \infty$, $O_{a,0}(\infty) = 1$, so the static overlap inequality $\langle \sigma_x^- \tilde{e} \rangle = p_{L,x}$ is exact with zero slack. However, the single-charge Mazur bound in Main Text Eq. (4) (`\label{eq:plateau}`) has large slack because every $q = \infty$ quantum-group-symmetric Hamiltonian (specifically the Fredkin spin chain $H_{\mathrm{F}}$ and the $q \to \infty$ quantum-group folded XXZ chain $H_{\mathrm{f}}^{\mathrm{QG}}$ with peak-preserving boundary conditions) commutes not only with $\tilde{e}$, but with every crystal-sector projector $P_{d,u}$ onto configurations with $d$ unmatched down spins and $u$ unmatched up spins (equivalently $U_q(sl_2)$ Casimir + $S^z$ sectors with $2j = d+u, 2m = u-d$ as $q \to \infty$).

### Statement

**Theorem 2 (Crystal Sector-Resolved Mazur Bound).**
Let $H_L$ be any Hermitian Hamiltonian on an open chain of length $L$ that commutes with $\tilde{e}$ and every crystal-sector projector $P_{d,u}$ (verified explicitly for the Fredkin chain $H_{\mathrm{F}}$ and the quantum-group folded XXZ chain $H_{\mathrm{f}}^{\mathrm{QG}}$). Define the mutually Hilbert-Schmidt orthogonal conserved charges $\mathcal{R}_{d,u} = \tilde{e} P_{d,u}$ for $d \ge 1, u \ge 0$. Then by the multi-charge Mazur-Suzuki bound:
$$\overline{C} \ge B_{\mathrm{sec}}(L, x) \equiv \sum_{d \ge 1, \, u \ge 0} \frac{|\langle \sigma_x^- \mathcal{R}_{d,u} \rangle|^2}{\langle \mathcal{R}_{d,u}^\dagger \mathcal{R}_{d,u} \rangle} = 2^{-L} \sum_{\substack{d \ge 1, \, u \ge 0 \\ d-1 \equiv x-1 \pmod 2 \\ u \equiv L-x \pmod 2}} \frac{\left(m_{(d-1)/2}^{(x-1)}\, m_{u/2}^{(L-x)}\right)^2}{m_{(d+u)/2}^{(L)}}.$$
Moreover:
1. **Strict finite-size dominance:** $B_{\mathrm{sec}}(L, x) > B_{\mathrm{GV}}(L, x)$ strictly for every $L \ge 2$ and every $1 \le x \le L$ (with equality only at $L = 1$).
2. **Exact asymptotic constant at the center ($x = \lfloor L/2 \rfloor$):**
   $$\lim_{L \to \infty} L^2 B_{\mathrm{sec}}(L, \lfloor L/2 \rfloor) = C_{\mathrm{sec}} \equiv \frac{\sqrt{3} + \frac{3}{\sqrt{2}} \ln(\sqrt{3} + \sqrt{2})}{\pi} = \frac{\sqrt{3}}{\pi}\left(1 + \sum_{n=0}^{\infty} \frac{(2/3)^n}{2n+1}\right) \approx 1.325296508840,$$
   strictly improving Gopalakrishnan and Vasseur's $\frac{4}{\pi^2} \approx 0.405284734569$ by a factor of **$3.270038\times$**.
3. **Finite-time bound consequence:** Under the paper's exact same Lieb-Robinson + non-undershoot assumption on window $W = [x-\ell, x+\ell]$ of length $L = 2\ell + 1 \simeq 4vt$, Main Text Eq. (5) (`\label{eq:lcbound}`) sharpens for $q = \infty$ chains from $\frac{1}{4\pi^2 v^2 t^2} \approx \frac{0.025330}{v^2 t^2}$ to
   $$\tilde{C}(t) \gtrsim \frac{C_{\mathrm{sec}}}{16 v^2 t^2} = \frac{\sqrt{3} + \frac{3}{\sqrt{2}}\ln(\sqrt{3}+\sqrt{2})}{16\pi v^2 t^2} \approx \frac{0.082831}{v^2 t^2}.$$

### Derivation of $C_{\mathrm{sec}}$

Setting $n_1 = n_2 = L/2$, $d = x_1\sqrt{L}$, $u = x_2\sqrt{L}$ ($\Delta d = \Delta u = 2$) and applying the Ballot asymptotic $m_{h/2}^{(n)} \sim 2^n \sqrt{\frac{2}{\pi n}} \frac{2h}{n} e^{-h^2/(2n)}$ yields
$$\lim_{L \to \infty} L^2 B_{\mathrm{sec}}(L, L/2) = \frac{32}{\pi^{3/2}\sqrt{2}} \int_0^\infty \int_0^\infty \frac{x_1^2 x_2^2}{x_1 + x_2} e^{-2x_1^2 - 2x_2^2 + (x_1+x_2)^2/2}\,dx_1\,dx_2.$$
In polar coordinates $(x_1, x_2) = (r\cos\theta, r\sin\theta)$, the radial integral evaluates to $\frac{3\sqrt{\pi}}{8 A(\theta)^{5/2}}$ with $A(\theta) = \frac{3 - \sin(2\theta)}{2}$. Substituting $u = \sin\theta + \cos\theta$, $t = u^2 \in [1, 2]$, and $w = \sqrt{\frac{2-t}{4-t}} \in [0, 1/\sqrt{3}]$ reduces the remaining integral to a rational function:
$$C_{\mathrm{sec}} = \frac{48}{\pi} \int_0^{1/\sqrt{3}} \frac{(1 - 3w^2)^2}{4(1 - 2w^2)}\,dw = \frac{12}{\pi} \int_0^{1/\sqrt{3}} \left(-\frac{9}{2}w^2 + \frac{3}{4} + \frac{1}{4(1 - 2w^2)}\right) dw = \frac{\sqrt{3} + \frac{3}{\sqrt{2}}\ln(\sqrt{3}+\sqrt{2})}{\pi}.$$
Using $\ln(\sqrt{3}+\sqrt{2}) = \operatorname{artanh}(\sqrt{2/3}) = \sqrt{2/3}\sum_{n=0}^{\infty} \frac{(2/3)^n}{2n+1}$ gives the strictly positive rational series $C_{\mathrm{sec}} = \frac{\sqrt{3}}{\pi}\left(1 + \sum_{n=0}^\infty \frac{(2/3)^n}{2n+1}\right)$.

### Important Boundary & Finite-$q$ Scope Notes (Zero Overclaiming)

1. **Boundary conditions for folded XXZ:** The crystal operator $\tilde{e}$ and sector projectors $P_{d,u}$ commute with the exact $q \to \infty$ limit of the open quantum-group XXZ chain (nearest-neighbor hopping projected onto fixed $\uparrow\downarrow$-peak number, which includes the quantum-group boundary fields), and with the open Fredkin chain $H_{\mathrm{F}}$. They do *not* commute with the bare bulk-only 4-site folded XXZ Hamiltonian without boundary terms (detected and verified by our exact commutation check at $L = 4$).
2. **Sector-resolved overlaps at finite $q$:** Individual $(j, m)$-sector overlaps $\mathrm{Tr}(\sigma_x^- \mathcal{R}_{j,m}(q))$ and even $S^z$-sector overlaps $\mathrm{Tr}(\sigma_x^- \mathcal{R}_M(q))$ can dip strictly below their $q = \infty$ crystal values (e.g., at $L = 2, x = 2, S^z = -1, q = 1$, the overlap is $1/\sqrt{2} < 1$, captured by negative control `nc8`). Thus Theorem 2 is stated strictly for the crystal limit $q = \infty$, while Theorem 1 holds rigorously for all finite $q \ge 1$. (Numerically, the total finite-$q$ sector-resolved Mazur sum $B_{\mathrm{sec}}(q)$ still appears to exceed $B_{\mathrm{sec}}(\infty)$ for all $q \ge 1$ on $L \le 6$, which is a natural open problem for future work.)

---

## 4. Harness^2 Zero-Float Exact Verification

Running `python3 /Users/ntiruviluamala/math-wave/sarang_2610_20724/verify_sarang_bound.py` produces:

- **AST self-audit:** `float_literals=0`, `float_names=0`, `true_divs=0`, `asserts=0`, `forbidden_imports=0`.
- **Theorem 1:** `1,463` exact rational step certificates (`r = 2..20`, `q in {1, 3/2, 2, 3, 5, 10, 20}`), `2,093` exact finite-`(L, x, q)` strict-improvement certificates (`L = 2..24`), and exact rational Mazur factors verified (`q=1: 4`, `q=2: 81/25`, `q=3: 64/25`, `q=5: 324/169`, `q=10: 14641/10201`).
- **Theorem 2:** Exact integer commutation `[H_F, R_{d,u}] = 0` and `[H_f^QG, R_{d,u}] = 0` on all $2^L$ states for `L = 3..8`; `54` exact exhaustive-enumeration == Ballot-formula checks (`L = 2..10`, all `x`); `665` strict `B_sec(L, x) > B_GV(L, x)` certificates (`L = 2..36`, all `x`); exact rational polynomial-division and Machin-formula `pi` + positive-series certificate proving `C_sec > 1.325296` and `C_sec / (4/pi^2) > 3.270`.
- **Negative controls:** `10/10` planted errors rejected with `VerificationError`.
- **Runtime:** `297 ms` (pure Python stdlib).
