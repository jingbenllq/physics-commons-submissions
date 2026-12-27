# Resolution of OpenRSI Physics Commons PC-2368: Obstruction Theorems for the Half-Space Fixed-$w_\parallel$ Crossing-Symmetric Dispersion Relation

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a technical research note prepared for OpenRSI Physics Commons (`PC-2368`, evaluated by `Expert review`). Automated verification and Physics Commons status listings do **not** constitute formal peer review or journal publication.
> - **Rigor Tiers**: All algebraic decompositions, Laplace-uniqueness arguments, Cauchy–Schwarz operator collapses, forward-endpoint dichotomy identities, Poisson/Stieltjes–Perron proofs, and the Catalan–Chebyshev zero-mean induction are analytic mathematical arguments; the 50-digit `mpmath` Cauchy contour checks (`err = 4.176e-51` for `1/sigma^3`, `err = 1.27e-52` for eq. (5.40)), $10{,}000$-point kinematic scan, $2 \times 2$ Gram-matrix tables, and Gaussian wall-layer integrals are finite numerical checks verifying those formulas (`check_output.txt`, `EXIT=0`, `10.10s`).
> - **Non-Claims & Uncovered Boundaries**: Both obstruction theorems apply **strictly** to the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) prescription posed in Dong (2026, v1) and updated in closed challenge `#7613`. They do **not** obstruct compact $t_\parallel$-channel $R$-curve moment functionals with finite-cutoff EFT truncation used in Dong (2026, v2), nor do they claim impossibility of all infrared-finite 4D gravitational positivity bounds. Specifically: (i) Theorem 1 is restricted to the canonical subtraction point $s_0 = c$ ($\Omega = 1/(s_\parallel - c)^3$, the half-space analogue of `Dong:2025dpy` Appendix A eq. (A.6)) and is **not** claimed for general signed measures with $s_0 \neq c$; (ii) for the literal `arXiv:2610.19149v1` eq. (5.40) kernel $-1/(s_h^2 u_h)$ at fixed $w_\parallel$ (Section 6), obstruction is proved for all factorized/boundary-reaching measures, all nonnegative measures, all zero-mean signed measures, and the $t\leftrightarrow u$-symmetrized variant, while non-factorized signed measures with $W_0 \neq 0$ remain outside the proof.
> - **Revision 2 Note (Addressing `#10329`)**: This revision withdraws the overbroad claim that Theorem 1 extends to every real subtraction point $s_0 \in \mathbb{R}$, explains the exact origin of $1/(s_\parallel - c)^3$ in `Dong:2025dpy` (`arXiv:2510.12138`) Appendix A eq. (A.6), and adds Section 6 extending the obstruction directly to the literal `arXiv:2610.19149v1` eq. (5.40) kernel $-1/(s_h^2 u_h)$.
> - **AI-Assisted Workflow Disclosure**: Proof drafting, literature organization, and verification scripting were carried out with AI research/coding assistance; all formulas, edge cases, and verification replays were subsequently audited and patched against explicit counterexamples.

## Executive Verdict

**Verdict: NO (Obstruction).** Under the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) prescription conjectured in version 1 of [Dong (2026, v1)](https://arxiv.org/abs/2610.19149v1) and left open in [Dong (2026, v2)](https://arxiv.org/abs/2610.19149v2), **no nonzero smearing over $\mathrm{d}q_w$ and the Dirichlet normal-mode labels exists** that simultaneously satisfies:
1. $ISO(1,2)$ ultraviolet (UV) positivity on each physical $s_\parallel$ and $u_\parallel$ cut for every positive-semidefinite (PSD) absorptive block allowed by $ISO(1,2)$ unitarity, and
2. Finite bulk-EFT isolation, whereby the local bulk EFT part of the low-energy moment depends on a **nonempty finite set** of bulk Wilson coefficients.

We prove this negative answer via **two independent, complementary obstruction theorems**, together with a complete classification of the kinematic/propagator measure cuts and an explicit quantitative specification of boundary-local accuracy:

- **Obstruction Theorem 1 (Bulk EFT Infinite-Tower Obstruction — Canonical Kernel $\Omega = 1/(s_\parallel - c)^3$, All Measures):** For the canonical fixed-$w_\parallel$ 2SDR kernel $\Omega(s_\parallel; q_w, k_i) = 1/(s_\parallel - c)^3 \equiv 1/\sigma^3$ — the direct half-space analogue of `Dong:2025dpy` (`arXiv:2510.12138`) Appendix A eq. (A.6) (`1/s'^3`) — the universal $q_w^2$-degree bound ($\deg_{q_w^2}[\sigma^2](X^p Y^q)_{\rm even} \le 2$ for all $p, q \ge 0$) collapses the entire local bulk EFT functional onto three normal-mode operators $(W_0, W_2, W_4)$. Combining $ISO(1,2)$ UV positivity on the $s_\parallel$-cut ($\ell = 0, 2$) and $u_\parallel$-cut ($\ell = 0$) with Laplace uniqueness for a massive bulk scalar resonance ($M \ge \Lambda$) and diagonal-maximum dominance of the $[q_w^4]$ bulk EFT coefficients $C_4(p; k_t^2, k_u^2) > 0$ forces $W_0 = W_0^{\rm cross} = W_2 = W_2^{\rm cross} = W_4^{\rm cross} = 0$ on the symmetric two-particle Hilbert space $\mathcal{H}_{\rm sym}$, annihilating the entire bulk EFT moment ($\mathcal{F}[\mathcal{M}_h^{\rm loc}] \equiv 0$). This theorem holds strictly at **$s_0 = c$**, in both the continuous half-space $y > 0$ and the two-wall Dirichlet–Dirichlet (DD) strip $y \in (0, Y_0)$, and even for zero-mean signed $q_w$-measures ($W_0 = 0$) and contact-vanishing symmetric states ($\hat{\psi}(y,y) \equiv 0$). *(For $s_0 \neq c$, Lemma 1 fails and Section 3.1 establishes only unsmeared / $W_0 > 0$ scalar-probe poles.)*
- **Obstruction Theorem 2 ($ISO(1,2)$ UV-Positivity Obstruction for Factorized and Boundary-Reaching Smearings):** For any factorized smearing $\mathrm{d}\nu(q_w) \otimes \mathrm{d}W(k_1, k_2, k_3, k_4)$ (or any joint measure reaching $q_w = 0$ on off-diagonal mode tuples), the **Exact Forward-Endpoint Dichotomy Identities** show that at $q_w = 0$ ($t_\parallel = 0$), $\cos\theta > 1$ on an open interval $q_w \in [0, q_*)$ on at least one cut whenever $(k_1, k_2) \neq (k_3, k_4)$ or $k_1 \neq k_2$. Because $ISO(1,2)$ positivity on diagonal modes forces $0 \in \operatorname{supp}(\nu)$ (shifted Poisson-kernel lemma) while off-diagonal Chebyshev blocks $T_\ell(\cos\theta) = \cosh(\ell\eta)$ diverge exponentially on $[0, q_*)$, $ISO(1,2)$ positivity forces $\operatorname{supp}(W) \subset \{k_1 = k_2 = k_3 = k_4\}$ — delocalized standing waves whose tree-level graviton-to-local IR ratio diverges as $\frac{15 + 2\pi^2}{36\pi^2} Y_0^2 \approx 0.09777\,Y_0^2 \to \infty$. Even non-factorized v2-inspired shifted cutoffs supported strictly on $q_w \ge q_*$ (keeping $|\cos\theta_s| \le 1$ everywhere) still violate $2 \times 2$ $ISO(1,2)$ PSD at $\ell \ge 20$ due to the vanishing Jacobian $\mathrm{d}q_w/\mathrm{d}\theta_s \propto \theta_s$ at $\theta_s = 0$.
- **Extension to Literal `arXiv:2610.19149v1` Eq. (5.40) Kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$ (Section 6):** Replacing $1/(s_\parallel - c)^3$ by the literal eq. (5.40) denominator $-1/(s_h^2 u_h)$ at fixed $w_\parallel$ does **not** rescue the conjecture: (a) Theorem 2 extends verbatim to all factorized/boundary-reaching smearings (2×2 Gram matrix fails at $\ell = 0$ on $s$-cut and $\ell = 4$ on $u$-cut); (b) the unsymmetrized kernel fails finite bulk-EFT isolation **even in flat space** (infinite Catalan series $\sum_{n \ge 0} C_n q_w^{2n} M^{-6-2n}$) and has strictly positive $M^2 > 0$ singularities in half-space, obstructing all nonnegative measures; (c) zero-mean signed measures collapse completely via the exact Catalan–Chebyshev induction ($\ell = 0: +C_m > 0$, $\ell = 2: -\frac{4m+10}{m+1}C_{m-1} < 0$); and (d) symmetrizing the kernel under $(t_\parallel, k_3)\leftrightarrow(u_\parallel, k_4)$ breaks $u$-cut UV positivity even in flat space (`UV_u_sym = -0.50169 < 0`). Non-factorized signed measures with $W_0 \neq 0$ for $-1/(s_h^2 u_h)$ are explicitly marked uncovered.
- **Measure Cuts & Boundary-Local Accuracy:** We explicitly catalog all four measure/kinematic cuts of the fixed-$w_\parallel$ prescription — including the pure half-space graviton continuum branch point $\sqrt{-t_\parallel} \sim \sigma^{1/4}$ at $\sigma = 0$ (absent in the meromorphic two-wall DD strip) — and prove that for localized Dirichlet Gaussian wavepackets of momentum width $\sigma_{\rm wp} = 0.1\Lambda$ centered at $y_0$, boundary-local wall-layer ($y \in [0, \Lambda^{-1}]$) contaminations are suppressed super-exponentially as $O(e^{-2\sigma_{\rm wp}^2 y_0^2})$, reaching $3.241 \times 10^{-11}$ ($g_2$) and $2.203 \times 10^{-8}$ ($g_3$) at $\sigma_{\rm wp} y_0 = 3.0$, and $3.417 \times 10^{-24}$ ($g_2$) and $2.444 \times 10^{-21}$ ($g_3$) at $\sigma_{\rm wp} y_0 = 5.0$.

All symbolic theorems, algebraic identities, 50-digit Cauchy contour integrals, $2 \times 2$ $ISO(1,2)$ Gram-matrix counterexamples, and boundary-layer integrals are independently verified with exit code `0` in `verify_pc2368.py` (see `check_output.txt`).

---

## 1. Exact Half-Space Kinematics, Dirichlet Projection, and Fixed-$w_\parallel$ Mapping

### 1.1 Kinematics and Normal-Mode Conventions
We adopt the conventions of [Dong (2026, v1)](https://arxiv.org/abs/2610.19149v1) and [Dong (2026, v2)](https://arxiv.org/abs/2610.19149v2): 4D Minkowski half-space $y > 0$ with mostly-minus metric $\eta_{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$, Dirichlet reflection $\phi(x_\parallel, y = 0) = 0$, and standing-wave normal modes $u_k(y) = 2\mathrm{i}\sin(ky) = e^{\mathrm{i}ky} - e^{-\mathrm{i}ky}$ ($k > 0$; in the two-wall DD strip $y \in (0, Y_0)$, $k_n = n\pi/Y_0$ with $u_n(y) = \sqrt{2/Y_0}\sin(k_n y)$).

For four incoming massless scalars with 4-momenta $p_i = (p_{i\parallel}, \epsilon_i k_i)$ ($\epsilon_i \in \{+1, -1\}$), the 4D mass-shell condition $p_i^2 = 0$ becomes effective 3D massive kinematics for the conserved wall-parallel momenta $p_{i\parallel} \in \mathbb{R}^{1,2}$:
$$p_{i\parallel}^2 = k_i^2 > 0, \qquad \sum_{i=1}^4 p_{i\parallel} = 0,$$
with wall-parallel Mandelstam invariants
$$s_\parallel = (p_{1\parallel} + p_{2\parallel})^2, \qquad t_\parallel = (p_{1\parallel} + p_{3\parallel})^2, \qquad u_\parallel = (p_{1\parallel} + p_{4\parallel})^2, \qquad s_\parallel + t_\parallel + u_\parallel = c \equiv \sum_{i=1}^4 k_i^2.$$
In the Dirichlet image-charge decomposition, each 4D bulk local interaction projects onto the 16 sign tuples $\epsilon = (\epsilon_1, \epsilon_2, \epsilon_3, \epsilon_4) \in \{\pm 1\}^4$ weighted by $\epsilon_1 \epsilon_2 \epsilon_3 \epsilon_4$. Bulk translation invariance away from $y = 0$ imposes normal-momentum conservation on the bulk-local piece via $\pi \delta(k_0)$, where the Hadamard normal-momentum combinations are
$$k_0 \equiv \sum_{i=1}^4 \epsilon_i k_i = 0, \qquad k_s \equiv \epsilon_1 k_1 + \epsilon_2 k_2, \qquad k_t \equiv \epsilon_1 k_1 + \epsilon_3 k_3, \qquad k_u \equiv \epsilon_1 k_1 + \epsilon_4 k_4.$$
On the bulk-conserving slice $k_0 = 0$, note that $k_s^2 + k_t^2 + k_u^2 = \sum_{i=1}^4 k_i^2 = c$ identically, so the 4D bulk Mandelstam invariants $s = s_\parallel - k_s^2$, $t = t_\parallel - k_t^2$, $u = u_\parallel - k_u^2$ satisfy
$$s = \sigma + k_t^2 + k_u^2, \qquad t = t_\parallel - k_t^2, \qquad u = u_\parallel - k_u^2, \qquad s + t + u = 0,$$
where we define the shifted variable $\sigma \equiv s_\parallel - c = -(t_\parallel + u_\parallel)$.

### 1.2 The Fixed-$w_\parallel$ Slice and Symmetrized Bulk EFT Algebra
Following [Dong, Jeong, Pomarol (2025)](https://arxiv.org/abs/2510.12138v1) [2] and [Dong (2026, v1)](https://arxiv.org/abs/2610.19149v1) [1], define $w_\parallel = -q_w^2$ by
$$\frac{1}{w_\parallel} = \frac{1}{t_\parallel} + \frac{1}{u_\parallel} \iff t_\parallel + u_\parallel = -\sigma, \qquad t_\parallel u_\parallel = q_w^2 \sigma.$$
Solving the quadratic yields
$$t_\parallel(\sigma, q_w) = \frac{-\sigma + D}{2}, \qquad u_\parallel(\sigma, q_w) = \frac{-\sigma - D}{2}, \qquad D \equiv \sqrt{\sigma(\sigma - 4q_w^2)}.$$
For $\sigma \ge 4q_w^2$ (ensured on the entire UV $s_\parallel$-cut $s_\parallel \ge \Lambda^2$ whenever $4q_w^2 \le \Lambda^2 - c$), both $t_\parallel$ and $u_\parallel$ are real and strictly negative.

The general symmetric 4D bulk local EFT amplitude for identical massless scalars is a polynomial in the two elementary $S_3$-invariant generators
$$X \equiv s^2 + t^2 + u^2, \qquad Y \equiv s t u, \qquad \mathcal{M}_{\rm bulk}^{\rm loc}(s,t,u) = \sum_{p,q \ge 0} c_{p,q}\, X^p Y^q$$
(with $g_2 = c_{1,0}$, $g_3 = c_{0,1}$, $g_4 = c_{2,0}$, etc.). Substituting $(s, t, u)$ on the $k_0 = 0$ slice at fixed $w_\parallel = -q_w^2$ and reducing $D^2 = \sigma(\sigma - 4q_w^2)$ yields the exact algebraic decomposition (verified symbolically in `verify_pc2368.py`):
$$X = A(\sigma) + B D, \qquad Y = C(\sigma) + E(\sigma) D,$$
where
$$A(\sigma) = 2(k_t^4 + k_t^2 k_u^2 + k_u^4) + \big(3(k_t^2 + k_u^2) - 2q_w^2\big)\sigma + 2\sigma^2, \qquad B = k_u^2 - k_t^2,$$
$$C(\sigma) = k_t^2 k_u^2(k_t^2 + k_u^2) + \left(\frac{k_t^4 + k_u^4}{2} + 2 k_t^2 k_u^2 + (k_t^2 + k_u^2)q_w^2\right)\sigma + \left(\frac{k_t^2 + k_u^2}{2} + q_w^2\right)\sigma^2,$$
$$E(\sigma) = \frac{k_t^2 - k_u^2}{2}\big(\sigma + k_t^2 + k_u^2\big).$$
Under the crossing transformation $(t_\parallel, k_3) \leftrightarrow (u_\parallel, k_4)$, we have $(D \to -D, k_t^2 \leftrightarrow k_u^2)$. Because $A(\sigma)$ and $C(\sigma)$ are strictly even under $k_t \leftrightarrow k_u$ while $B$ and $E(\sigma)$ are strictly odd, every $X^p Y^q$ decomposes into a $D$-even part (even under $k_t \leftrightarrow k_u$) and a $D$-odd part (odd under $k_t \leftrightarrow k_u$). Symmetrizing the amplitude under $(t_\parallel, k_3) \leftrightarrow (u_\parallel, k_4)$ therefore **exactly cancels the odd-$D$ branch cut** $\sigma \in [0, 4q_w^2]$ for all local bulk interactions, leaving the analytic function $(X^p Y^q)_{\rm even}(\sigma, q_w^2; k_t^2, k_u^2)$.

### 1.3 Universal $q_w^2$-Degree Bound (Lemma 1)
**Lemma 1 (Universal $q_w^2$-Degree Bound).** *For every $(p, q) \in \mathbb{Z}_{\ge 0}^2$ and every conserving normal-mode tuple $(k_t, k_u)$, the $O(\sigma^2)$ Taylor coefficient $[\sigma^2](X^p Y^q)_{\rm even}$ is a polynomial in $q_w^2$ of degree at most $2$:*
$$\deg_{q_w^2}\!\left([\sigma^2](X^p Y^q)_{\rm even}\right) \le 2.$$

*Proof.* Observe that in $A(\sigma)$, $C(\sigma)$, $E(\sigma)$, and $D^2 = \sigma^2 - 4q_w^2 \sigma$, **every single appearance of $q_w^2$ is multiplied by at least one power of $\sigma$** ($A$ has $-2q_w^2 \sigma$; $C$ has $(k_t^2+k_u^2)q_w^2\sigma + q_w^2\sigma^2$; $B$ and $E$ are independent of $q_w^2$; $D^2$ has $-4q_w^2\sigma$). Hence in the formal power series expansion of $(X^p Y^q)_{\rm even}$ in $\sigma$, any monomial containing $q_w^{2m}$ necessarily carries a factor $\sigma^{\ge m}$. Consequently, extracting the coefficient of $\sigma^2$ retains only $m \in \{0, 1, 2\}$. $\square$

**Exact Closed Form for $X^p$ and Positivity of $C_4(p)$.** Expanding $(X^p)_{\rm even} = \sum_{j \ge 0} \binom{p}{2j} A(\sigma)^{p-2j} B^{2j} (\sigma^2 - 4q_w^2 \sigma)^j$, only $j = 0, 1, 2$ contribute at $O(\sigma^2)$. Writing $a_0 \equiv 2(k_t^4 + k_t^2 k_u^2 + k_u^4)$ and $a_1 \equiv 3(k_t^2 + k_u^2) - 2q_w^2$, the $[q_w^4]$ coefficient of $[\sigma^2](X^p)_{\rm even}$ is (verified symbolically for $p = 1, \dots, 5$):
$$C_4(p; k_t^2, k_u^2) = 2p(p-1) a_0^{p-2} + 4p(p-1)(p-2)(k_u^2 - k_t^2)^2 a_0^{p-3} + \frac{2}{3}p(p-1)(p-2)(p-3)(k_u^2 - k_t^2)^4 a_0^{p-4},$$
which is **strictly positive** for every $p \ge 2$ and every $(k_t, k_u) \neq (0, 0)$!

By contrast, in **4D flat space** ($k_t = k_u = 0$), $a_0 = B = 0$ and $C(0) = 0$, so $X = 2\sigma^2 - 2q_w^2\sigma$ and $Y = q_w^2\sigma^2$, which makes $[\sigma^2](X^p Y^q)$ vanish identically for all $p + 2q > 2$ (isolating only $g_2, g_3, g_4$). In **4D half-space** ($k_i > 0$), $a_0 > 0$ injects non-vanishing $\sigma^0$ constants into $X$ and $Y$, activating an **infinite tower** of bulk Wilson coefficients. For illustration, on equal external modes $k_1 = k_2 = k_3 = k_4 = k$ ($K^2 \equiv 4k^2$), summing over the three parity-distinct conserving channels $(k_t, k_u) \in \{(0,0), (K,0), (0,K)\}$ yields (verified in `verify_pc2368.py`):

| $p$ | $[\sigma^2](X^p)_{\rm Dir}$ ($\Omega = 1/\sigma^3$) | $[s_\parallel^2](X^p)_{\rm Dir}$ ($\Omega = 1/s_\parallel^3$) |
|---:|---|---|
| 1 | $6$ | $6$ |
| 2 | $12(3K^4 - 2K^2 q_w^2 + q_w^4)$ | $12(K^2 + q_w^2)(3K^2 + q_w^2)$ |
| 3 | $24K^4(7K^4 - 9K^2 q_w^2 + 4q_w^4)$ | $24K^2(7K^6 + 18K^4 q_w^2 + 13K^2 q_w^4 + 3q_w^6)$ |
| 4 | $32K^8(19K^4 - 36K^2 q_w^2 + 19q_w^4)$ | $32K^4(19K^8 + 72K^6 q_w^2 + 100K^4 q_w^4 + 54K^2 q_w^6 + 9q_w^8)$ |
| 5 | $960K^{12}(K - q_w)(K + q_w)(2K^2 - 3q_w^2)$ | all monomial coefficients strictly positive |
| 6 | $192K^{16}(29K^4 - 90K^2 q_w^2 + 60q_w^4)$ | all monomial coefficients strictly positive |

---

## 2. Exact Fixed-$w_\parallel$ Twice-Subtracted Dispersion Relation (2SDR) & Bulk Scalar Probe

Under the assumed analyticity and twice-subtracted Regge boundedness $|\mathcal{M}(s_\parallel; w_\parallel)| = o(s_\parallel^2)$ [3] for fixed $w_\parallel = -q_w^2$ with $4q_w^2 \le \Lambda^2 - c$, Cauchy's theorem applied to $\oint_{\Gamma_{\rm EFT}} \frac{\mathrm{d}\sigma}{2\pi\mathrm{i}}\, \frac{\mathcal{M}_{\rm sym}(\sigma; q_w)}{\sigma^3}$ (with $\Gamma_{\rm EFT}$ encircling $\sigma \in [0, 4q_w^2]$ inside the low-energy disk $|\sigma| < \Lambda^2 - c$) yields the exact fixed-$w_\parallel$ 2SDR:
$$\mathcal{M}_{\rm low}^{(2)}(q_w; k_i) = \int_{\Lambda^2}^{\infty} \frac{\mathrm{d}x}{\pi}\, \frac{\mathrm{Im}_s \mathcal{M}(x, t_\parallel^{(s)}(x, q_w); k_i)}{(x - c)^3} + \int_{\Lambda^2}^{\infty} \frac{\mathrm{d}x}{\pi}\, \Omega_u(x; q_w)\, \mathrm{Im}_u \mathcal{M}_{\rm sym}(x, t_\parallel^{(u)}(x, q_w); k_i),$$
where:
- On the $s_\parallel$-cut ($s_\parallel' = x \ge \Lambda^2$), $\sigma' = x - c$, the kernel is $(x - c)^{-3}$, and $t_\parallel^{(s)}(x, q_w) = \frac{-(x-c) + \sqrt{(x-c)(x-c-4q_w^2)}}{2}$.
- On the $u_\parallel$-cut ($u_\parallel' = x \ge \Lambda^2$), the relation $1/w_\parallel = 1/t_\parallel + 1/u_\parallel = -1/q_w^2$ maps $u_\parallel' = x$ to $t_\parallel^{(u)}(x, q_w) = -\frac{q_w^2 x}{x + q_w^2}$ and $\sigma'(x) = -(t_\parallel^{(u)} + x) = -\frac{x^2}{x + q_w^2}$. Computing the Jacobian $-\frac{\mathrm{d}\sigma'/\mathrm{d}x}{(\sigma')^3}$ gives the exact $u_\parallel$-cut dispersive kernel:
  $$\Omega_u(x; q_w) = \frac{\mathrm{d}}{\mathrm{d}x}\!\left(-\frac{x^2}{x + q_w^2}\right) \cdot \left(\frac{x + q_w^2}{x^2}\right)^3 = \frac{x + 2q_w^2}{x^4}(x + q_w^2) = \frac{1}{x^3} + \frac{3q_w^2}{x^4} + \frac{2q_w^4}{x^5}.$$

Testing this 2SDR on a unitary bulk massive scalar resonance of mass $M \ge \Lambda$,
$$\mathcal{M}_h^{\rm dir}(M) = \Pi_h^{\otimes 2}\!\left[\pi\delta(k_0)\left(\frac{1}{M^2 - s} + \frac{1}{M^2 - t} + \frac{1}{M^2 - u}\right)\right]\!\Pi_h^{\otimes 2},$$
we verified in `verify_pc2368.py` both symbolically and by 50-digit `mpmath` Cauchy contour integration ($|\text{LHS} - \text{RHS}| = 4.17619 \times 10^{-51}$ at $M = 2.3, k_t = 0.17, k_u = 0.29, q_w = 0.19$) that:
- **Flat-space limit ($k_t = k_u = 0$):** $\mathcal{M}_{\rm low}^{(2)} = \frac{2}{M^6} + \frac{3q_w^2}{M^8} + \frac{2q_w^4}{M^{10}}$, a **finite** polynomial terminating at $1/M^{10}$.
- **Equal-mode Dirichlet half-space ($k_1 = k_2 = k_3 = k_4 = k$, $K^2 = 4k^2$):**
  $$\mathcal{M}_{\rm low}^{(2),\mathrm{Dir}}(M^2) = \frac{3}{M^6} + \frac{6q_w^2}{M^8} + \frac{4q_w^4}{M^{10}} + \frac{2}{(M^2 - K^2)^3} + \frac{1}{(M^2 + K^2)^3} + \frac{3q_w^2}{(M^2 + K^2)^4} + \frac{2q_w^4}{(M^2 + K^2)^5},$$
  which exhibits poles at $M^2 = +K^2 > 0$ (from the $s_\parallel$-cut!) and $M^2 = -K^2 < 0$ (from the $u_\parallel$-cut!), generating an **infinite $1/M^2$ series**!

---

## 3. Obstruction Theorem 1: Bulk EFT Infinite-Tower Obstruction

**Theorem 1 (Bulk EFT Infinite-Tower Obstruction).** *Let $\mathcal{F}$ be any linear functional obtained by integrating the fixed-$w_\parallel$ 2SDR with kernel $\Omega = 1/\sigma^3 = 1/(s_\parallel - c)^3$ against a finite Borel measure $\mathrm{d}\mu(q_w; k_1, k_2, k_3, k_4)$ (possibly signed, possibly non-factorized between $q_w$ and $k_i$, on either the continuous half-space $k_i \in (0, k_{\max}]$ or the discrete two-wall DD strip $k_i \in \{\pi n/Y_0\}$) supported on $4q_w^2 \le \Lambda^2 - c$. Assume:*
1. *(UV positivity)* $\mathcal{F}$ is nonnegative on every positive-semidefinite $ISO(1,2)$ partial-wave block on both the physical $s_\parallel$-cut ($x \ge \Lambda^2$) and the physical $u_\parallel$-cut ($x \ge \Lambda^2$).
2. *(Finite bulk EFT isolation)* The action of $\mathcal{F}$ on the local bulk EFT amplitude $\mathcal{M}_h^{\rm loc} = \sum_{p,q} c_{p,q} \mathcal{M}_h^{\rm loc}[X^p Y^q]$ depends on only finitely many Wilson coefficients $c_{p,q}$.

*Then $\mathcal{F}[\mathcal{M}_h^{\rm loc}] \equiv 0$ identically (the set of isolated bulk Wilson coefficients is empty).*

### Proof of Theorem 1
By **Lemma 1**, the action of $\mathcal{F}$ on every bulk EFT operator $X^p Y^q$ depends exclusively on the three normal-mode operators on $\mathcal{H}_{\rm sym}$ (the symmetric two-particle normal-mode Hilbert space for identical scalars):
$$W_{2m}(k_1, k_2; k_3, k_4) \equiv \int_{0}^{q_{\max}(k_i)} q_w^{2m}\,\mathrm{d}\mu(q_w; k_1, k_2, k_3, k_4), \qquad m \in \{0, 1, 2\},$$
together with their $u$-channel crossed pairings $W_{2m}^{\rm cross}(k_1, k_4; k_3, k_2) \equiv W_{2m}(k_1, k_2; k_3, k_4)$. Note that $s_\parallel$-cut UV positivity requires the kernel $K_\ell^{(s)}(x)$ to be a PSD operator on $\mathcal{H}_{\rm sym}$ for every $\ell \ge 0$ and every $x \ge \Lambda^2$, and $u_\parallel$-cut UV positivity requires $K_\ell^{(u)}(x)$ to be a PSD operator on $\mathcal{H}_{\rm sym}$ for every $\ell \ge 0$ and every $x \ge \Lambda^2$.

#### Step 1: Proof that $W_0 = 0$ on $\mathcal{H}_{\rm sym}$
On the $s_\parallel$-cut at spin $\ell = 0$ ($T_0 = 1$), the UV kernel is
$$K_0^{(s)}(x; k_1, k_2; k_3, k_4) = \frac{W_0(k_1, k_2; k_3, k_4)}{(x - k_1^2 - k_2^2 - k_3^2 - k_4^2)^3} \succeq 0 \qquad (\forall x \ge \Lambda^2).$$
Multiplying by $x^3$ and letting $x \to \infty$ gives $W_0 \succeq 0$ on $\mathcal{H}_{\rm sym}$. Hence $W_0$ admits a PSD spectral decomposition $W_0 = \sum_\alpha |\psi_\alpha\rangle\langle\psi_\alpha|$.

Now evaluate $\mathcal{F}$ on the unitary bulk massive scalar resonance $\mathcal{M}_h^{\rm dir}(M)$ ($M \ge \Lambda$). Because its low-energy expansion $\sum_{n \ge 0} M^{-2n-2}(s^n + t^n + u^n)$ expresses every $1/M^{2n+2}$ coefficient as a linear combination of the bulk local EFT monomials $X^p Y^q$, hypothesis (2) implies that $\mathcal{F}[\mathcal{M}_h^{\rm dir}(M)]$ **must be a finite polynomial in $1/M^2$**.

By the exact 2SDR (Section 2), $\mathcal{F}[\mathcal{M}_h^{\rm dir}(M)] = \Lambda_s(M^2) + \Lambda_u(M^2)$. Using $\frac{1}{(M^2 - \gamma)^3} = \int_0^\infty \frac{\tau^2}{2} e^{-\tau(M^2 - \gamma)}\,\mathrm{d}\tau$ for $M^2 > \gamma$, the $s_\parallel$-cut contribution admits the one-sided Laplace representation $\Lambda_s(M^2) = \int_0^\infty e^{-\tau M^2} \Phi_s(\tau)\,\mathrm{d}\tau$ with **nonnegative** Laplace density:
$$\Phi_s(\tau) = \frac{\tau^2}{2} \int_{-\infty}^\infty \mathrm{d}K\, e^{-\tau K^2} \sum_\alpha \left|\langle v_K \mid e^{\tau(k_1^2 + k_2^2)} \psi_\alpha \rangle\right|^2 \ge 0,$$
where $\langle v_K|$ projects onto the conserving slice $\epsilon_1 k_1 + \epsilon_2 k_2 = K$ (with Dirichlet sign weights $\epsilon_1 \epsilon_2$). On the opposite-sign conserving branch ($\epsilon_1 = +1, \epsilon_2 = -1$, $K = k_1 - k_2$), the exponential exponent is
$$\tau\big(k_1^2 + k_2^2 - (k_1 - k_2)^2\big) = +2\tau k_1 k_2 > 0$$
everywhere on $(0, k_{\max}]^2$ (verified symbolically in `verify_pc2368.py`). Therefore, whenever $W_0 \neq 0$, $\Phi_s(\tau)$ grows **exponentially** as $\tau \to +\infty$ (at least as $e^{2\gamma \tau}$ where $\gamma = \operatorname{ess\,sup} k_1 k_2 > 0$ on the non-vanishing support of $\sum_\alpha |\psi_\alpha|^2$; note that in position space, the $K = k_1 - k_2$ branch has strictly positive bulk overlap with the Dirichlet modes and cannot cancel identically against the $K = k_1 + k_2$ branch because the latter carries the strictly negative exponent $-2\tau k_1 k_2 < 0$).

Conversely, on the $u_\parallel$-cut, every pole of $\Omega_u(M^2 + k_u^2)$ sits at $M^2 = -k_u^2 \le 0$. Its inverse Laplace density $\Phi_u(\tau)$ therefore consists solely of exponentially **decaying** terms $e^{-\tau k_u^2}$ multiplied by polynomials of degree $\le 4$ in $\tau$:
$$|\Phi_u(\tau)| \le C\,(1 + \tau^4) \qquad (\tau \ge 0).$$
By uniqueness of the one-sided Laplace transform, $\Lambda_s(M^2) + \Lambda_u(M^2)$ is a finite polynomial in $1/M^2$ if and only if $\Phi_s(\tau) + \Phi_u(\tau)$ is a polynomial in $\tau$. An exponentially growing $\Phi_s(\tau) \ge 0$ cannot be cancelled by $O(\tau^4)$. Hence **$W_0 \equiv 0$ on $\mathcal{H}_{\rm sym}$**. To deduce $W_0^{\rm cross} \equiv 0$ on $\mathcal{H}_{\rm sym}$ as well (which is not automatic for a general non-factorized four-index kernel without $u_\parallel$-positivity), apply $u_\parallel$-cut spin-0 UV positivity ($T_0 = 1$): $K_0^{(u)}(x) = x^{-3} W_0^{\rm cross} + 3x^{-4} W_2^{\rm cross} + 2x^{-5} W_4^{\rm cross} \succeq 0$ for all $x \ge \Lambda^2$; multiplying by $x^3$ and letting $x \to \infty$ gives $W_0^{\rm cross}|_{\mathcal{H}_{\rm sym}} \succeq 0$ (PSD Hermitian on $\mathcal{H}_{\rm sym}$). For every real $g$, the $2 \leftrightarrow 4$ invariance of $g(k_1)g(k_2)g(k_3)g(k_4)$ gives $\langle g\otimes g \mid W_0^{\rm cross} \mid g\otimes g\rangle = \langle g\otimes g \mid W_0 \mid g\otimes g\rangle = 0$. By Cauchy–Schwarz for PSD Hermitian forms, $W_0^{\rm cross}|g\otimes g\rangle = 0$ for all real $g$, and since $\{g\otimes g: g \text{ real}\}$ spans $\mathcal{H}_{\rm sym}$ via polarization ($u\otimes v + v\otimes u = \frac{1}{2}[(u+v)^{\otimes 2} - (u-v)^{\otimes 2}]$), we conclude **$W_0^{\rm cross}|_{\mathcal{H}_{\rm sym}} \equiv 0$**.

#### Step 2: Proof that $W_0 = 0 \implies W_2|_{\mathcal{H}_{\rm sym}} = 0$ and $W_2^{\rm cross}|_{\mathcal{H}_{\rm sym}} = 0$
*(Note: A zero-mean signed measure $\nu = \delta_0 - \delta_\varepsilon$ has $W_0 = 0$ while remaining $s_\parallel$-cut positive at $\ell = 0$, so Step 2 is essential and cannot be skipped.)*

On the $s_\parallel$-cut at spin $\ell = 2$, expanding $T_2(\cos\theta_s(x, t_\parallel^{(s)}(x, q_w); k_i))$ at large $x$ for **arbitrary** $(k_1, k_2, k_3, k_4)$ yields (verified symbolically in `verify_pc2368.py`):
$$T_2(\cos\theta_s) = 1 - \frac{8 q_w^2}{x} + O(x^{-2}).$$
Because $W_0 \equiv 0$, the leading $O(x^{-3})$ term drops out of $K_2^{(s)}(x)$, leaving
$$K_2^{(s)}(x) = -\frac{8}{x^4} W_2 + O(x^{-5}) \succeq 0 \implies -W_2 \succeq 0 \quad (\text{i.e., } W_2 \preceq 0 \text{ on } \mathcal{H}_{\rm sym}).$$
Simultaneously, on the $u_\parallel$-cut at spin $\ell = 0$ ($T_0 = 1$), since $W_0^{\rm cross} \equiv 0$,
$$K_0^{(u)}(x) = \frac{3}{x^4} W_2^{\rm cross} + \frac{2}{x^5} W_4^{\rm cross} \succeq 0 \implies W_2^{\rm cross} \succeq 0 \quad \text{on } \mathcal{H}_{\rm sym}.$$
Now evaluate both quadratic forms on any real factorized symmetric state $|g \otimes g\rangle \in \mathcal{H}_{\rm sym}$. Because $g(k_1) g(k_2) g(k_3) g(k_4)$ is invariant under $2 \leftrightarrow 4$, we have the exact identity
$$\langle g \otimes g \mid W_2 \mid g \otimes g \rangle = \langle g \otimes g \mid W_2^{\rm cross} \mid g \otimes g \rangle.$$
Since the left-hand side is $\le 0$ and the right-hand side is $\ge 0$, both vanish identically for every real $g$. Because $-W_2 \succeq 0$ and $W_2^{\rm cross} \succeq 0$ are PSD Hermitian operators on $\mathcal{H}_{\rm sym}$, Cauchy–Schwarz implies $W_2 |g \otimes g\rangle = 0$ and $W_2^{\rm cross}|g \otimes g\rangle = 0$ for all real $g$. Since $\{g \otimes g: g \text{ real}\}$ spans $\mathcal{H}_{\rm sym}$ (via $u \otimes v + v \otimes u = \frac{1}{2}[(u+v)^{\otimes 2} - (u-v)^{\otimes 2}]$ and $\mathbb{C}$-linearity), we conclude **$W_2|_{\mathcal{H}_{\rm sym}} \equiv 0$ and $W_2^{\rm cross}|_{\mathcal{H}_{\rm sym}} \equiv 0$**.

#### Step 3: Proof that $W_0 = W_2 = 0 \implies W_4^{\rm cross}|_{\mathcal{H}_{\rm sym}} = 0$
With $W_0^{\rm cross} = W_2^{\rm cross} = 0$, the $u_\parallel$-cut spin-0 kernel reduces exactly to
$$K_0^{(u)}(x)\big|_{\mathcal{H}_{\rm sym}} = \frac{2}{x^5} W_4^{\rm cross} \succeq 0 \implies W_4^{\rm cross} = \sum_\alpha |\psi_\alpha\rangle\langle\psi_\alpha| \succeq 0.$$
Evaluate $\mathcal{F}$ on the bulk EFT sequence $\mathcal{M}_h^{\rm loc}[X^p]$ ($p = 1, 2, 3, \dots$). Since $W_0 = W_2 = 0$, only the $[q_w^4]$ coefficient $C_4(p; k_t^2, k_u^2)$ survives. Parameterize the conserving $u$-channel slice ($\tilde{k}_i = \epsilon_i k_i$, $\sum \tilde{k}_i = 0$) by
$$K \equiv \tilde{k}_1 + \tilde{k}_4 = -(\tilde{k}_3 + \tilde{k}_2), \qquad r \equiv \tilde{k}_1 - \tilde{k}_4, \qquad r' \equiv \tilde{k}_3 - \tilde{k}_2.$$
Then $k_u = K$ and $k_t = \tilde{k}_1 + \tilde{k}_3 = \frac{r + r'}{2}$, so
$$a_0(K; r, r') = 2\left(\frac{(r + r')^4}{16} + \frac{(r + r')^2 K^2}{4} + K^4\right).$$
For any nonzero $W_4^{\rm cross} = \sum_\alpha |\psi_\alpha\rangle\langle\psi_\alpha|$ supported on compact $(K, r)$, $a_0(K; r, r')$ attains its **strict global maximum** $a_{\max} > 0$ on the **diagonal** $r' = r$ (since $(r + r')^2 \le 2(r^2 + r'^2)$ with equality iff $r' = r$). On this diagonal maximum $(K_*, r_*, r_*)$, the spectral weight $\sum_\alpha |\tilde{\psi}_\alpha(K_*, r_*)|^2 > 0$ is strictly positive (preventing destructive interference even for contact-vanishing states with $\hat{\psi}(y,y) \equiv 0$), and $C_4(p; k_t^2, k_u^2) > 0$ for all $p \ge 2$. Therefore, as $p \to \infty$,
$$\mathcal{F}[\mathcal{M}_h^{\rm loc}[X^p]] \sim c_+\, p^{\beta}\, a_{\max}^p \longrightarrow +\infty \qquad (c_+ > 0),$$
violating finite bulk-EFT isolation! Thus $W_4^{\rm cross}|_{\mathcal{H}_{\rm sym}} \equiv 0$, hence $(W_0, W_2, W_4)$ all vanish on $\mathcal{H}_{\rm sym}$, and $\mathcal{F}[\mathcal{M}_h^{\rm loc}] \equiv 0$. $\square$

**Explicit Verification on a Contact-Vanishing State.** Even if one chooses a symmetric normal-mode state $\psi = 2|1,1\rangle - 2|2,2\rangle + |1,3\rangle + |3,1\rangle$ whose real-space diagonal vanishes identically ($\hat{\psi}(y,y) = 2\sin^2 y - 2\sin^2 2y + 2\sin y \sin 3y \equiv 0$ for all $y$, killing $p = 1$ and $p = 2$), direct evaluation of $M_p = \langle\psi|\mathcal{M}_h^{\rm loc}[X^p]|_{\sigma^2, q_w^4}|\psi\rangle$ in `verify_pc2368.py` confirms unbounded strictly positive growth governed by $a_{\max} = 672$:

| $p$ | Exact Moment $M_p$ (dimensionless mode units) | Ratio $M_p / M_{p-1}$ |
|---:|---:|---:|
| 1 | $0$ | — |
| 2 | $0$ | — |
| 3 | $80{,}640$ | — |
| 4 | $212{,}100{,}864$ | $2630.219$ |
| 5 | $304{,}245{,}158{,}400$ | $1434.436$ |
| 6 | $349{,}866{,}378{,}086{,}400$ | $1149.949$ |
| 7 | $361{,}830{,}609{,}205{,}094{,}400$ | $1034.197$ |
| 8 | $352{,}730{,}205{,}114{,}356{,}342{,}784$ | $974.849$ |

### 3.1 Diagnostic Pole Analysis for Arbitrary Real Subtraction Points $\Omega = 1/(s_\parallel - s_0)^3$ ($s_0 \neq c$)
*(Revision 2 scope correction addressing `#10329`.)* We explicitly **withdraw** the earlier claim that Obstruction Theorem 1 holds for every real subtraction point $s_0 \in \mathbb{R}$ and general signed measures. When $s_0 \neq c$ (setting $\delta_s \equiv s_0 - c \neq 0$ and $\sigma = s' + \delta_s$):
1. **Lemma 1 fails:** Direct expansion in `verify_pc2368.py` yields $[s^{\prime 2}, q_w^6](X^3)_{\rm even} = -24(s_0 - c) \neq 0$, which is already **cubic** in $q_w^2$ (not quadratic), so the bulk EFT functional no longer collapses onto $(W_0, W_2, W_4)$.
2. **Laplace bounds break down on the shifted cuts:** For $s_0 < c$, $u$-cut poles can move into $M^2 > 0$ so the polynomial bound on $\Phi_u(\tau)$ fails; for $s_0 > c$, a signed measure with $W_0 = 0$ receives no growing scalar-probe term from pole positions alone.

What the pole scan **does** establish rigorously is the following **narrower statement**: for an unsmeared or strictly $W_0 > 0$ scalar resonance probe at fixed $(k_i, q_w)$, at least one cut still carries a strictly positive real $M^2$ pole for every $s_0 \in \mathbb{R}$ ($M_s^2 = s_0 - (k_1 - k_2)^2$, reaching $s_0$ at $k_1 = k_2$; and for $s_0 < c$, $M_u^2 = u_+ - (k_1 - k_4)^2$, reaching $u_+ = \frac{1}{2}[(c-s_0) + \sqrt{(c-s_0)^2 + 4(c-s_0)q_w^2}] > 0$ at $k_1 = k_4$). Verified numerically in `verify_pc2368.py` at $c = 0.16, q_w = 0.15$:

| Subtraction Point $s_0$ | $s$-cut Pole $M_s^2$ | $u$-cut Pole $M_u^2$ | $\max_{\rm real}(M_s^2, M_u^2)$ |
|---:|---:|---:|---:|
| $-0.20$ | $-0.200000$ | $+0.381246$ | $+0.381246 > 0$ |
| $0.00$ | $0.000000$ | $+0.180000$ | $+0.180000 > 0$ |
| $+0.08$ | $+0.080000$ | $+0.098310$ | $+0.098310 > 0$ |
| $+0.16$ | $+0.160000$ | complex / $\le 0$ | $+0.160000 > 0$ |
| $+0.30$ | $+0.300000$ | complex / $\le 0$ | $+0.300000 > 0$ |

Furthermore, even for a single mode $k$ ($\Delta = 4k^2 > 0$) with an arbitrary analytic-in-UV dispersion kernel $\Phi(z)$ attempting to satisfy the equal-mode resonance cancellation $\Phi(z) + \frac{1}{2}\Phi(z + \Delta) = P(1/z)$ for a nonzero polynomial $P(1/z)$, iterating the difference equation forces an infinite half-lattice of poles at $z = +m\Delta$ (invading the UV cut) or $z = -m\Delta$ (destroying finiteness in $1/z$). Symbolic verification confirms zero finite-pole rational solutions for degrees $M = 0, 1, 2, 3$.

---

## 4. Obstruction Theorem 2: $ISO(1,2)$ UV-Positivity Obstruction for Factorized & Boundary-Reaching Smearings

Independent of bulk-EFT finiteness, the fixed-$w_\parallel$ prescription encounters a direct **$ISO(1,2)$ UV-positivity obstruction** whenever the smearing includes off-diagonal normal-mode tuples $(k_1, k_2) \neq (k_3, k_4)$ or unequal modes $k_1 \neq k_2$ near $q_w = 0$.

### 4.1 Exact Forward-Endpoint Dichotomy Identities
In $d_\parallel = 2 + 1$, the $ISO(1,2)$ partial waves on the $s_\parallel$-cut ($x = s_\parallel' \ge \Lambda^2$) and $u_\parallel$-cut ($x = u_\parallel' \ge \Lambda^2$) are Chebyshev polynomials $T_\ell(\cos\theta_s)$ and $T_\ell(\cos\theta_u)$ ($\ell \in \mathbb{Z}_{\ge 0}$), with
$$\cos\theta_s(x, t_\parallel; k_i) = \frac{2x t_\parallel + x^2 - c x + (k_1^2 - k_2^2)(k_3^2 - k_4^2)}{\sqrt{\lambda(x, k_1^2, k_2^2)\,\lambda(x, k_3^2, k_4^2)}},$$
and $\cos\theta_u(x, t_\parallel; k_i)$ obtained by $2 \leftrightarrow 4$. At the forward endpoint $q_w = 0$ ($t_\parallel = 0$), let $D_s \equiv N_s^2 - \lambda_{12}\lambda_{34}$ and $D_u \equiv N_u^2 - \lambda_{14}\lambda_{32}$ measure whether $|\cos\theta(q_w = 0)| > 1$.

**Proposition 1 (Exact Forward-Endpoint Dichotomy Identities).** *For all $x > \max((k_1+k_2)^2, (k_3+k_4)^2, (k_1+k_4)^2, (k_3+k_2)^2)$ and all positive $k_i > 0$:*
1. $$D_s(x; k_1, k_2, k_3, k_4) + D_u(x; k_1, k_2, k_3, k_4) = 4x\left[(k_2^2 + k_4^2)(k_1^2 - k_3^2)^2 + (k_1^2 + k_3^2)(k_2^2 - k_4^2)^2\right] > 0$$
   *whenever $(k_1, k_2) \neq (k_3, k_4)$.*
2. *For the $(t_\parallel, k_3) \leftrightarrow (u_\parallel, k_4)$-crossed tuple $(k_1, k_2; k_2, k_1)$:*
   $$D_u(x; k_1, k_2, k_2, k_1) = 4 x^2 (k_1^2 - k_2^2)^2 > 0 \qquad \text{whenever } k_1 \neq k_2.$$

*(Verified symbolically and across $10{,}000$ random kinematic points in `verify_pc2368.py`, where $\min \max(\cos\theta_s(0), \cos\theta_u(0)) = 1.0000000010 > 1$.)*

### 4.2 Theorem 2 and Explicit $2 \times 2$ Gram-Matrix Counterexamples
**Theorem 2 (Factorized & Boundary-Reaching UV-Positivity Obstruction).** *Let $\mathrm{d}\mu = \mathrm{d}\nu(q_w) \otimes \mathrm{d}W(k_1, k_2, k_3, k_4)$ be any factorized smearing (or any joint measure whose off-diagonal slices carry nonzero mass on $[0, q_*)$). If the fixed-$w_\parallel$ 2SDR functional is UV-positive for all $ISO(1,2)$ partial-wave blocks on both $s_\parallel$ and $u_\parallel$ cuts, then $\operatorname{supp}(W) \subset \{k_1 = k_2 = k_3 = k_4\}$.*

*Proof.*
1. **Shifted Poisson-Kernel Support Lemma (Diagonal Modes):** On any equal-mode diagonal tuple $(k, k; k, k)$, $\cos\theta_s(x, t_\parallel^{(s)}) \in [-1, 1]$ for all $q_w \in [0, q_{\max}]$, with $\theta_s(q_w = 0) = 0$. Let $\tilde{\nu}$ be the pushforward of $\mathrm{d}\nu(q_w)$ under $q_w \mapsto \theta_s(q_w) \in [0, \pi]$ (allowing $\tilde{\nu}$ to be any finite positive or signed Borel measure). Spin-$\ell$ UV positivity on the $s_\parallel$-cut requires $\hat{\nu}_\ell:= \int_{[0,\pi]} \cos(\ell\theta)\,\mathrm{d}\tilde{\nu}(\theta) \ge 0$ for all $\ell \ge 0$. Suppose for contradiction that $0 \notin \operatorname{supp}(\tilde{\nu})$, so $\operatorname{supp}(\tilde{\nu}) \subset [\delta, \pi]$ for some $\delta > 0$. For any $r \in (0, 1)$, Fubini's theorem and the shifted Poisson-kernel identity give
   $$\sum_{\ell=1}^{\infty} r^\ell \hat{\nu}_\ell = \int_{[\delta, \pi]} \frac{r\cos\theta - r^2}{1 - 2r\cos\theta + r^2}\,\mathrm{d}\tilde{\nu}(\theta).$$
   On $[\delta, \pi]$, the denominator satisfies $1 - 2r\cos\theta + r^2 = (1 - r)^2 + 2r(1 - \cos\theta) \ge 2r(1 - \cos\delta) > 0$, so the integrand is uniformly bounded for $r \in [\frac{1}{2}, 1)$ and converges pointwise to $-\frac{1}{2}$ as $r \to 1^-$. By dominated convergence, $0 \le \lim_{r \to 1^-} \sum_{\ell=1}^{\infty} r^\ell \hat{\nu}_\ell = -\frac{1}{2}\hat{\nu}_0 \le 0$. Hence $\hat{\nu}_0 = 0$, and because every term $r^\ell \hat{\nu}_\ell \ge 0$, we obtain $\hat{\nu}_\ell = 0$ for all $\ell \ge 1$. By uniqueness of cosine Fourier moments on $[0, \pi]$ (Weierstrass approximation), $\tilde{\nu} \equiv 0$. Therefore any nonzero UV-positive $\nu$ must satisfy **$0 \in \operatorname{supp}(\nu)$**.
2. **Stieltjes–Perron Unboundedness Lemma (Off-Diagonal Modes):** By Proposition 1, for any off-diagonal pair $(k_1, k_2) \neq (k_3, k_4)$ (or $k_1 \neq k_2$ under $3 \leftrightarrow 4$ symmetrization), at least one cut satisfies $\cos\theta(q_w = 0) > 1$, hence $\cos\theta(q_w) = \cosh\eta(q_w) > 1$ with $\eta(q_w) \in (0, \eta_{\max}]$ on an open interval $q_w \in [0, q_*)$. Setting $t = e^{\eta(q_w)} \in [1, R]$ ($R = e^{\eta_{\max}} > 1$) and writing $T_\ell(\cosh\eta) = \frac{1}{2}(t^\ell + t^{-\ell})$, let $\tilde{\mu}$ be the pushforward of $\mathrm{d}\nu$ on $[0, q_*)$ to $(1, R]$ (which is nonzero because $0 \in \operatorname{supp}(\nu)$ and $\eta(0) = \eta_{\max} > 0$). While the diagonal Gram entries stay uniformly bounded ($|T_\ell(\cos\theta_{\rm diag})| \le 1$) and the $t^{-\ell}$ tail stays bounded by $|\tilde{\mu}|([1, R])$, suppose for contradiction that the off-diagonal moments $m_\ell = \int_{(1, R]} t^\ell\,\mathrm{d}\tilde{\mu}(t)$ remained uniformly bounded for all $\ell \ge 0$. Then the Cauchy–Stieltjes transform $S(w) = \int_{(1, R]} \frac{\mathrm{d}\tilde{\mu}(t)}{w - t} = \sum_{\ell=0}^{\infty} m_\ell w^{-\ell-1}$ would extend holomorphically to $\{|w| > 1\}$, forcing zero discontinuity across $(1, R]$ and hence $\tilde{\mu}|_{(1, R]} \equiv 0$ by Stieltjes–Perron inversion — contradicting $0 \in \operatorname{supp}(\nu)$. Thus $\limsup_{\ell\to\infty} |G_{AB}(\ell)| = \infty$, so $G_{AA}(\ell) G_{BB}(\ell) - |G_{AB}(\ell)|^2 < 0$ for infinitely many $\ell$, violating $ISO(1,2)$ PSD. Hence $\operatorname{supp}(W) \subset \{k_1 = k_2 = k_3 = k_4\}$. $\square$

**Explicit Numerical Counterexamples (`verify_pc2368.py`).** Taking $x = \Lambda^2 = 1.0$, $k_A = 0.1$, $k_B = 0.2$, $q_{\max} = 0.4$, the off-diagonal $(A, B) = (k_A, k_A; k_B, k_B)$ entry on the $s_\parallel$-cut has $\cos\theta_s(0) = 1.00222966$, $\eta_{\max} = 0.066766$, and $q_* = 0.031623$. We test both (i) the factorized weight $\phi(q_w) = (1 - q_w/q_{\max})^3$ and (ii) two non-factorized v2-inspired weights supported **strictly** on the physical region $q_w \ge q_*$ (where $|\cos\theta_s| \le 1$ everywhere): Form A, $w_{AB}(q_w) = (1 - \sqrt{q_w^2 + q_*^2}/q_{\max})_+^3$, and Form B, $w_{AB}(q_w) = (1 - q_w/q_{\max})^3 \mathbf{1}_{q_w \ge q_*}$:

| Spin $\ell$ | Factorized $s$-cut $\lambda_{\min}$ | Factorized $u$-cut $\lambda_{\min}$ | Non-Fact. Form A ($s$-cut $\lambda_{\min}$) | Non-Fact. Form B ($s$-cut $\lambda_{\min}$) |
|---:|---:|---:|---:|---:|
| $0$ | $+9.013404 \times 10^{-4}$ | $+0.000000$ | $+4.375321 \times 10^{-2}$ | $+3.834539 \times 10^{-2}$ |
| $2$ | $-3.885679 \times 10^{-4}$ | $-9.207655 \times 10^{-4}$ | $+4.224691 \times 10^{-2}$ | $+3.733690 \times 10^{-2}$ |
| $4$ | $-3.772141 \times 10^{-3}$ | $-3.348393 \times 10^{-3}$ | $+3.848887 \times 10^{-2}$ | $+3.477206 \times 10^{-2}$ |
| $10$ | $-1.816075 \times 10^{-2}$ | $-1.352631 \times 10^{-2}$ | $+1.863415 \times 10^{-2}$ | $+1.926246 \times 10^{-2}$ |
| $20$ | $-4.890608 \times 10^{-2}$ | $-3.577200 \times 10^{-2}$ | $-4.015577 \times 10^{-3}$ | $-4.450877 \times 10^{-3}$ |
| $40$ | $-1.822211 \times 10^{-1}$ | $-1.330079 \times 10^{-1}$ | $-3.292490 \times 10^{-3}$ | $-3.778316 \times 10^{-3}$ |
| $80$ | $-2.113564 \times 10^{0}$ | $-1.541997 \times 10^{0}$ | $-8.708719 \times 10^{-4}$ | $-1.022920 \times 10^{-3}$ |
| $120$ | $-2.592385 \times 10^{1}$ | $-1.890955 \times 10^{1}$ | $-3.456082 \times 10^{-4}$ | $-4.064457 \times 10^{-4}$ |
| $160$ | $-3.310548 \times 10^{2}$ | $-2.414514 \times 10^{2}$ | — | — |

**Physical mechanism of the shifted-cutoff failure:** Even when the off-diagonal measure is artificially truncated at $q_w = q_*$ so that $|\cos\theta_s| \le 1$, near $q_w = q_*$ we have $1 - \cos\theta_s \propto (q_w - q_*)$, so $\theta_s \propto \sqrt{q_w - q_*}$ and the Jacobian $\mathrm{d}q_w/\mathrm{d}\theta_s \propto \theta_s$ **vanishes linearly** at $\theta_s = 0$, whereas on the diagonal entries $\theta_s \propto q_w$ and $\mathrm{d}q_w/\mathrm{d}\theta_s = \text{const} > 0$. This induces an asymptotic $O(\ell^{-2})$ phase/amplitude mismatch that breaks $2 \times 2$ PSD for all $\ell \ge 20$. Meanwhile, restricting to single standing waves ($k_1 = k_2 = k_3 = k_4 = k$) destroys IR finiteness: in the DD strip of width $Y_0$, the exact ratio of the $t_\parallel \to 0$ graviton exchange integral to the local contact integral for $u_1(y) = \sqrt{2/Y_0}\sin(\pi y / Y_0)$ is (verified symbolically in `verify_pc2368.py`):
$$\frac{I_{\rm grav}(0)}{I_{\rm loc}} = \frac{15 + 2\pi^2}{36\pi^2}\, Y_0^2 \approx 0.0977727154\, Y_0^2 \longrightarrow \infty \qquad (Y_0 \to \infty).$$

---

## 5. Accounting for Cuts of the Measure & Quantitative Boundary-Local Accuracy

### 5.1 Complete Classification of Cuts of the Measure and Dispersive Integrand
The fixed-$w_\parallel$ prescription introduces four distinct branch cuts / kinematic singularities that must be accounted for:

1. **Fixed-$w_\parallel$ Monodromy Cut ($\sigma \in [0, 4q_w^2]$):** From $D = \sqrt{\sigma(\sigma - 4q_w^2)}$, the maps $t_\parallel(\sigma, q_w)$ and $u_\parallel(\sigma, q_w)$ exchange sheets across $\sigma \in [0, 4q_w^2]$. For any $(t_\parallel, k_3) \leftrightarrow (u_\parallel, k_4)$-symmetric amplitude, the odd-$D$ discontinuity cancels identically (Section 1.2). Even without cancellation, the condition $4q_w^2 \le \Lambda^2 - c$ keeps $[0, 4q_w^2]$ strictly inside the low-energy contour $\Gamma_{\rm EFT}$ ($|\sigma| < \Lambda^2 - c$), so this cut does **not** leak into the UV cuts $s_\parallel, u_\parallel \ge \Lambda^2$.
2. **Half-Space Graviton Continuum Branch Cut ($\sqrt{-t_\parallel} \sim \sigma^{1/4}$ at $\sigma = 0$):** In pure half-space $y > 0$ (continuous $k_\perp > 0$), the tree-level massless graviton Green's function expands as (verified symbolically in `verify_pc2368.py`):
   $$G_{\rm half}(y_1, y_2; q_\parallel) = \frac{e^{-q_\parallel |y_1 - y_2|} - e^{-q_\parallel (y_1 + y_2)}}{2q_\parallel} = y_< - y_1 y_2\, q_\parallel + \left(\frac{y_<^3}{6} + \frac{y_< y_>^2}{2}\right) q_\parallel^2 + O(q_\parallel^3),$$
   where $q_\parallel = \sqrt{-t_\parallel}$. Because $t_\parallel \sim -\sqrt{\sigma}\, q_w$ near $\sigma = 0$ (on the fixed-$w_\parallel$ branch), the linear $-y_1 y_2 \sqrt{-t_\parallel}$ term produces a **non-analytic $\sigma^{1/4}$ branch point at $\sigma = 0$**! Consequently, the naive local Taylor expansion around $\sigma = 0$ fails in pure half-space, and the low-energy contour $\Gamma_{\rm EFT}$ must integrate around the graviton continuum discontinuity $\mathrm{Disc}\,G_{\rm half}$ on $\sigma \in [0, 4q_w^2]$. Introducing a second Dirichlet wall at $y = Y_0$ replaces $G_{\rm half}$ with the meromorphic Green's function
   $$G_{\rm DD}(y_1, y_2; q_\parallel) = \frac{\sinh(q_\parallel y_<)\,\sinh(q_\parallel(Y_0 - y_>))}{q_\parallel \sinh(q_\parallel Y_0)} = y_<\!\left(1 - \frac{y_>}{Y_0}\right) + O(q_\parallel^2),$$
   whose $O(q_\parallel)$ coefficient vanishes identically (verified symbolically), restoring analyticity at $t_\parallel = 0$ with the first $t_\parallel$-channel Kaluza–Klein pole pushed to $t_\parallel = +(\pi/Y_0)^2$.
3. **Jacobian Endpoint Singularity ($4q_w^2 = \sigma$):** The change of variables from $t_\parallel$ to $q_w$ on the $s_\parallel$-cut carries the Jacobian
   $$\frac{\partial t_\parallel^{(s)}}{\partial q_w} = -\frac{2 q_w \sqrt{\sigma}}{\sqrt{\sigma - 4q_w^2}},$$
   which has an integrable inverse-square-root singularity at the upper boundary $q_w = \sqrt{\sigma}/2$ (reached on the UV cut at $x = \Lambda^2$ if $4q_{\max}^2 = \Lambda^2 - c$). Any bounded $\mathrm{d}q_w$ smearing weight remains finite there, but derivatives with respect to $q_w$ diverge at $4q_w^2 = \Lambda^2 - c$.
4. **Gram-Determinant Kinematic Branch Points ($t_\parallel = t_\parallel^+(x; k_i)$):** For unequal external modes, the Källén/Gram boundary $\cos\theta = 1$ occurs at strictly negative $t_\parallel^+(x; k_i) < 0$, i.e. at $q_w = q_*(x; k_i) > 0$. Crossing below $q_*$ moves $\cos\theta$ into the unphysical region $(1, \infty)$ where $T_\ell(\cos\theta) = \cosh(\ell\eta)$ explodes exponentially, directly driving Obstruction Theorem 2.

### 5.2 Quantitative Specification of Boundary-Local Effects and Accuracy
In half-space $y > 0$, bulk-local interactions coexist with **boundary-local counterterms** supported within a UV healing layer $y \in [0, \Lambda^{-1}]$ of the wall at $y = 0$ (arising from UV microphysics of the Dirichlet mirror, image-charge normal-momentum non-conservation $k_0 \neq 0$, and boundary curvature/derivative operators such as $\delta(y)(\partial_y \phi)^4 / \Lambda^4$ and $\delta(y) (\partial_\parallel \partial_y \phi)^2 (\partial_y \phi)^2 / \Lambda^6$).

- **Exactness of Obstruction Theorems 1 & 2:** Both obstruction theorems hold **with zero approximation error** regarding boundary-local effects: Theorem 1 evaluates $\mathcal{F}$ on the exact bulk-local EFT projection $\mathcal{M}_h^{\rm loc}$ (and on the pure bulk scalar resonance $\mathcal{M}_h^{\rm dir}(M)$ whose UV absorptive part is $ISO(1,2)$-positive independently of any boundary-local counterterms), while Theorem 2 operates purely on the UV $ISO(1,2)$ partial-wave blocks at $x \ge \Lambda^2$.
- **Quantitative Wall-Layer Suppression for Localized Wavepackets:** To assess the physical accuracy with which a bulk-localized probe suppresses boundary-local wall-layer operators, consider a Dirichlet-odd Gaussian wavepacket of momentum width $\sigma_{\rm wp} = 0.1\Lambda$ centered at distance $y_0$ from the wall:
  $$\psi_D(y) = \exp\!\left(-\frac{\sigma_{\rm wp}^2 (y - y_0)^2}{2}\right) - \exp\!\left(-\frac{\sigma_{\rm wp}^2 (y + y_0)^2}{2}\right), \qquad \psi_D(0) = 0.$$
  Evaluating the wall-layer ($y \in [0, \Lambda^{-1}]$) fractional contamination for dimension-8 ($g_2$-type, scaling with $|\psi_D|^4$) and derivative/dimension-10 ($g_3$-type, scaling with $|\partial_y \psi_D|^2 |\psi_D|^2$) operators to 50-digit precision in `verify_pc2368.py` yields:

| Separation $\sigma_{\rm wp} y_0$ | Wall Distance $y_0 \Lambda$ | $g_2$ Wall-Layer Fraction ($\Vert\psi_D\Vert^4$) | $g_3$ Wall-Layer Fraction ($\Vert\partial_y\psi_D\Vert^2 \Vert\psi_D\Vert^2$) | Asymptotic Scale $e^{-2(\sigma_{\rm wp} y_0)^2}$ |
|---:|---:|---:|---:|---:|
| $2.0$ | $20.0$ | $1.3893 \times 10^{-7}$ | $8.9811 \times 10^{-5}$ | $3.3546 \times 10^{-4}$ |
| $3.0$ | $30.0$ | $3.2408 \times 10^{-11}$ | $2.2026 \times 10^{-8}$ | $1.5230 \times 10^{-8}$ |
| $4.0$ | $40.0$ | $8.8051 \times 10^{-17}$ | $6.1201 \times 10^{-14}$ | $1.2664 \times 10^{-14}$ |
| $5.0$ | $50.0$ | $3.4168 \times 10^{-24}$ | $2.4438 \times 10^{-21}$ | $1.9287 \times 10^{-22}$ |

This matches the super-exponential wall suppression $O(e^{-2\sigma_{\rm wp}^2 y_0^2})$ used in [Dong (2026, v2)](https://arxiv.org/abs/2610.19149v2) (which achieved $5.96 \times 10^{-8}$ for $g_2$ and $8.58 \times 10^{-6}$ for $g_3$ in a DD strip of width $Y_0 \Lambda = 65$). Crucially, however, achieving this wall-layer suppression **requires superposing a broad continuum/packet of normal modes $k_i$** (off-diagonal normal-mode correlations) — precisely the regime where Obstruction Theorem 2 kills factorized/boundary-reaching fixed-$w_\parallel$ UV positivity and Obstruction Theorem 1 kills finite bulk-EFT isolation for **every** measure!

---

## 6. Extension to the Literal `arXiv:2610.19149v1` Eq. (5.40) Kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$

*(New in Revision 2, addressing review item #2 on `#10329`.)* In `arXiv:2610.19149v1` (`sections/04_halfspace_bootstrap.tex`, lines 2004–2010), Dong conjectures adapting Ref. `[Dong:2025dpy]` (`arXiv:2510.12138`) by keeping $w_\parallel^{-1} = t_\parallel^{-1} + u_\parallel^{-1}$ fixed, setting $q_{\parallel,w}^2 = -w_\parallel$, and smearing in $\mathrm{d}q_{\parallel,w}$ "as in eq. (5.40)." There are two exact readings of the dispersive kernel:

1. **Canonical `Dong:2025dpy` kernel $\Omega = 1/\sigma^3 = 1/(s_\parallel - c)^3$:** In `arXiv:2510.12138` Appendix A eq. (A.6), the flat-space $k = 2$ fixed-$w$ CSDR integrates $\frac{\mathcal{M}(s', w)}{s^{\prime 3}}$ with $s' = -(t' + u')$. Its exact half-space counterpart is $\Omega = 1/\sigma^3 = 1/(s_\parallel - c)^3$ ($\sigma = -(t_\parallel + u_\parallel)$), to which Theorems 1 and 2 apply in full generality (all finite Borel measures, positive or signed, factorized or non-factorized).
2. **Literal eq. (5.40) kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$:** Eq. (5.40) (`\label{eq:common-dq-smeared-amplitude}`, lines 1206–1210) integrates $-\frac{\mathcal{M}_h(s_h + k_s^2, -q_\parallel^2; k_i)}{s_h^2 u_h}$ with $s_h = s_\parallel - k_s^2$, $t_h = t_\parallel - k_t^2$, $u_h = k_0^2 - s_h - t_h$ (reducing to $u_h = u_\parallel - k_u^2$ on the bulk-conserving slice $k_0 = 0$). We prove below (and verify to 52 digits in `verify_pc2368.py` Section 6) that the literal kernel $-1/(s_h^2 u_h)$ at fixed $w_\parallel$ is obstructed as well:

### 6.1 Exact 2SDR, Flat-Space Non-Truncation, and Failure of Kernel Symmetrization

On the $k_0 = 0$ slice ($s_h = s = \sigma + k_t^2 + k_u^2$, $u_h = u = u_\parallel - k_u^2$, $t_h = t = t_\parallel - k_t^2$), Cauchy's theorem on the physical sheet of $D = \sqrt{\sigma(\sigma - 4q_w^2)}$ gives the exact 2SDR for a bulk massive scalar resonance (verified in Section 6A to $5.72 \times 10^{-53}$ in flat space and $1.27 \times 10^{-52}$ in half-space):
$$\oint_{\Gamma_{\rm EFT}} \frac{\mathrm{d}\sigma}{2\pi\mathrm{i}}\left(-\frac{\mathcal{M}_{\rm res}}{s_h^2 u_h}\right) = \lambda_s(M^2) + \lambda_u(M^2),$$
where $\lambda_s(M^2) = -\frac{1}{M^4 u_s(M^2)}$ ($u_s = -k_u^2 - \frac{\sigma_s + \sqrt{\sigma_s(\sigma_s - 4q_w^2)}}{2}$, $\sigma_s = M^2 - k_t^2 - k_u^2$) and $\lambda_u(M^2) = \frac{U(U + 2q_w^2)}{M^2 (U + q_w^2)^2 s_u^2} = +\frac{1}{M^2}\frac{\mathrm{d}}{\mathrm{d}U}\!\left(\frac{1}{s_u}\right)$ ($U = M^2 + k_u^2$, $s_u = k_t^2 + k_u^2 - \frac{U^2}{U + q_w^2}$).

- **Failure even in flat space ($k_t = k_u = 0$):** Because $u_s$ retains an uncancelled square-root branch cut on $M^2 \in [0, 4q_w^2]$, $\lambda_s + \lambda_u = \frac{2}{M^6} + \frac{3 q_w^2}{M^8} + \sum_{n \ge 2} C_n \frac{q_w^{2n}}{M^{6+2n}}$ (where $C_n = \frac{1}{n+1}\binom{2n}{n}$ is the $n$-th Catalan number; verified symbolically for $n \le 6$ in Section 6B). Consequently, unsymmetrized $-1/(s_h^2 u_h)$ generates an **infinite tower of bulk Wilson coefficients even in flat space** (direct contour check on $X^1 \dots X^6$ gives $[2.0, 5.213 \times 10^{-3}, 5.435 \times 10^{-5}, 1.062 \times 10^{-6}, 2.308 \times 10^{-8}, 5.379 \times 10^{-10}]$ in flat space and $[2.0, 2.859 \times 10^{-2}, 3.480 \times 10^{-4}, 4.061 \times 10^{-6}, -1.135 \times 10^{-7}, -2.848 \times 10^{-8}]$ at $k_t = 0.17, k_u = 0.29, q_w = 0.19$).
- **Kernel symmetrization breaks $u$-cut UV positivity even in flat space:** Attempting to cancel the $\sqrt{\sigma(\sigma - 4q_w^2)}$ cut by symmetrizing $(t_\parallel, k_3)\leftrightarrow(u_\parallel, k_4)$ turns the kernel into $-\frac{1}{2s_h^2}(\frac{1}{u_h} + \frac{1}{t_h})$, which gives a strictly **negative** $u$-cut weight $\lambda_u^{\rm sym} = -\frac{M^2 + 2q_w^2}{2 q_w^2 M^6} < 0$ even in flat space (verified in Section 6A: `UV_u_sym = -0.501694` in flat space, `-0.279311` in half-space).

### 6.2 Obstruction Across Nonnegative, Zero-Mean Signed, and Factorized Measures

1. **Nonnegative measures (all $M^2 > 0$ singularities positive):** Symbolic verification in Section 6C proves that for all $k_t^2, k_u^2 \ge 0$ and $q_w^2 > 0$, $\lambda_s(M^2) + \lambda_u(M^2)$ has three positive-spectrum singularities on $M^2 > 0$: (i) the $s$-cut branch cut $x = k_t^2 + k_u^2 + y$, $y \in (0, 4q_w^2)$, with strictly positive spectral density $\rho_{\rm cut}(x) = \frac{\sqrt{y(4q_w^2 - y)}}{2\pi x^2(k_u^4 + (k_u^2 + q_w^2)y)} > 0$; (ii) the $s$-cut simple pole at $M_p^2 = k_t^2 + \frac{k_u^2 q_w^2}{k_u^2 + q_w^2}$ with strictly positive residue $\frac{k_u^2(k_u^2 + 2q_w^2)}{(k_t^2 k_u^2 + k_t^2 q_w^2 + k_u^2 q_w^2)^2} > 0$; and (iii) the $u$-cut double pole at $M_u^2 < k_t^2 + q_w^2 < k_t^2 + k_u^2 + 4q_w^2$ with strictly positive double-pole coefficient $\frac{1}{M_u^2(-s_u'(U_p))} > 0$. Because the rightmost singularity $k_t^2 + k_u^2 + 4q_w^2$ sits strictly above both $M_p^2$ and $M_u^2$ and carries $\rho_{\rm cut} > 0$ (and at $q_w = 0$, $\lambda_s + \lambda_u = \frac{1}{M^4(M^2 - k_t^2)} + \frac{1}{M^2(M^2 - k_t^2)^2}$ has strictly positive leading poles at $M^2 = k_t^2$), no nonzero nonnegative measure on $\mathcal{H}_{\rm sym}$ can yield a finite $1/M^2$ polynomial.
2. **Zero-mean signed measures (exact Catalan–Chebyshev collapse):** Suppose $W_0\vert_{\mathcal{H}_{\rm sym}} = 0$ (and inductively $W_0 = W_2 = \dots = W_{2m-2} = 0$ on $\mathcal{H}_{\rm sym}$). By mass-dimension counting, at order $x^{-3-m}$ in the large-$x$ expansion of the $s_\parallel$-cut kernel $T_\ell(\cos\theta_s)(-1/(s_h^2 u_h))$, every $k_i$-dependent term multiplies a strictly lower moment $W_{<2m} = 0$ and drops out. Only the flat-space coefficient $[z^m]\!\left(T_\ell(\sqrt{1 - 4z})\frac{2}{1 + \sqrt{1 - 4z}}\right)$ survives, where $\frac{2}{1 + \sqrt{1 - 4z}} = \sum_{k=0}^\infty C_k z^k$ and $T_2(\sqrt{1 - 4z}) = 1 - 8z$. Hence for every $m \ge 1$:
   $$\ell = 0:\; +C_m W_{2m} \succeq 0, \qquad \ell = 2:\; (C_m - 8 C_{m-1}) W_{2m} = -\frac{4m + 10}{m + 1} C_{m-1} W_{2m} \succeq 0$$
   (verified symbolically for $m = 1, \dots, 12$ in Section 6D). Thus $W_{2m}\vert_{\mathcal{H}_{\rm sym}} = 0$ for all $m \ge 1$, annihilating the entire local bulk EFT functional.
3. **Factorized and boundary-reaching smearings (Theorem 2 extends verbatim):** On the UV cuts $x \ge \Lambda^2$, both $-1/(s_h^2 u_h) > 0$ ($s_\parallel$-cut) and $(-\mathrm{d}s_\parallel/\mathrm{d}u_\parallel)/(s_h^2 u_h) > 0$ ($u_\parallel$-cut) are smooth, strictly positive, and bounded on $q_w \in [0, q_{\max}]$, preserving $\operatorname{supp}(\tilde{\nu}_x) = \operatorname{supp}(\nu)$. Theorem 2 therefore applies verbatim and forces $\operatorname{supp}(W) \subset \{k_1 = k_2 = k_3 = k_4\}$ ($O(Y_0^2)$ gravitational IR divergence). Direct evaluation of the literal eq. (5.40) $2\times 2$ Gram matrix on the bulk-conserving images ($k_0 = 0$) at $x = 1.0, k_A = 0.1, k_B = 0.2, q_{\max} = 0.4$ (Section 6E) fails PSD already at $\ell = 0$ ($s$-cut) and $\ell = 4$ ($u$-cut):

| Spin $\ell$ | eq. (5.40) $s$-cut $\lambda_{\min}$ | eq. (5.40) $u$-cut $\lambda_{\min}$ |
|---:|---:|---:|
| $0$ | $-1.033772 \times 10^{-3}$ | $+3.344591 \times 10^{-3}$ |
| $2$ | $-1.844856 \times 10^{-3}$ | $+1.930752 \times 10^{-3}$ |
| $4$ | $-3.989366 \times 10^{-3}$ | $-1.753318 \times 10^{-3}$ |
| $10$ | $-1.372628 \times 10^{-2}$ | $-1.584279 \times 10^{-2}$ |
| $20$ | $-3.612130 \times 10^{-2}$ | $-4.304887 \times 10^{-2}$ |
| $40$ | $-1.342317 \times 10^{-1}$ | $-1.605599 \times 10^{-1}$ |
| $80$ | $-1.556562 \times 10^{0}$ | $-1.861888 \times 10^{0}$ |
| $120$ | $-1.909125 \times 10^{1}$ | $-2.283309 \times 10^{1}$ |
| $160$ | $-2.437956 \times 10^{2}$ | $-2.915547 \times 10^{2}$ |

*(Explicit uncovered boundary: non-factorized signed measures with $W_0 \neq 0$ for the literal eq. (5.40) kernel $-1/(s_h^2 u_h)$ and general signed measures with $s_0 \neq c$ are not covered by Sections 3 or 6.)*

---

## 7. Synthesis & Connection to Dong (2026) v1 $\to$ v2

Our obstruction theorems (covering both the canonical `Dong:2025dpy` kernel $1/(s_\parallel - c)^3$ and the literal eq. (5.40) kernel $-1/(s_h^2 u_h)$ in their stated measure classes) provide a complete mathematical explanation for why the fixed-$w_\parallel$ prescription of [Dong (2026, v1)](https://arxiv.org/abs/2610.19149v1) was removed in [Dong (2026, v2)](https://arxiv.org/abs/2610.19149v2):
1. In 4D flat space [2], $k_i = 0$ ensures $X(0) = Y(0) = 0$, so the canonical fixed-$w$ 2SDR ($1/s^{\prime 3}$) at $O(s^2)$ truncates cleanly to finitely many Wilson coefficients $(g_2, g_3, g_4)$ and avoids unequal-mass $\cos\theta > 1$ excursions at $q_w = 0$.
2. In 4D half-space ($k_i > 0$), broken normal translation invariance simultaneously triggers:
   - **Theorem 1 ($s_0 = c$):** Nonzero $a_0 = 2(k_t^4 + k_t^2 k_u^2 + k_u^4) > 0$ turns the canonical fixed-$w_\parallel$ 2SDR into an infinite tower of bulk Wilson coefficients controlled by $(W_0, W_2, W_4)$, which $ISO(1,2)$ positivity forces to vanish identically if finiteness is demanded.
   - **Theorem 2 (both kernels):** Unequal effective 3D masses $m_i = k_i$ push $q_w = 0$ into $\cos\theta > 1$ on at least one cut for every off-diagonal mode pair, destroying $ISO(1,2)$ positivity for localized wavepackets under factorized or shifted $\mathrm{d}q_w$ smearings, while equal-mode standing waves suffer an $O(Y_0^2)$ IR divergence in gravity.
   - **Section 6 (literal eq. (5.40) kernel $-1/(s_h^2 u_h)$):** Unsymmetrized $-1/(s_h^2 u_h)$ fails to truncate even in flat space, stays obstructed across all factorized, boundary-reaching, nonnegative, and zero-mean signed measures, and loses $u$-cut positivity upon $t\leftrightarrow u$ symmetrization.

Consequently, obtaining IR-finite 4D gravitational positivity bounds in half-space or DD-strip geometry genuinely requires abandoning the fixed-$w_\parallel$ 2SDR (as done in [Dong (2026, v2)](https://arxiv.org/abs/2610.19149v2) via compact $t_\parallel$-channel $R$-curve moments and finite-cutoff EFT truncation rather than exact finite-Wilson-coefficient isolation).

---

## Verification & Artifacts

- **Verification script:** `verify_pc2368.py` (Revision 2, Sections 1–6 executed locally with exit code `0` in `10.10s`, verbatim output in `check_output.txt`; verifies all algebraic decompositions, Lemma 1 through $p \le 4, q \le 3$, exact closed form $C_4(p)$, 50-digit Cauchy 2SDR contour integrals for both $1/\sigma^3$ to $4.18 \times 10^{-51}$ and $-1/(s_h^2 u_h)$ to $1.27 \times 10^{-52}$, Obstruction Theorem 1 Steps 1–3 including contact-vanishing state moments $p = 1\dots 8$, Lemma 1 failure check and diagnostic pole scan for $s_0 \neq c$, Obstruction Theorem 2 symbolic dichotomy identities + $10{,}000$-point random check + $2 \times 2$ Gram-matrix counterexamples for both kernels, Catalan–Chebyshev induction for $m = 1 \dots 12$, propagator branch-cut expansions, single-mode graviton IR ratio $\frac{15+2\pi^2}{36\pi^2}Y_0^2$, and 50-digit wall-layer error fractions).
- **Literature survey:** `literature_survey.md`.

## References

[1] Z. Dong, *Infrared-Finite Positivity Bounds in 4D Gravity*, [arXiv:2610.19149v1](https://arxiv.org/abs/2610.19149v1) and [arXiv:2610.19149v2](https://arxiv.org/abs/2610.19149v2) (2026).

[2] Z.-Y. Dong, J. Jeong, and A. Pomarol, *Causal Bounds on EFTs with anomalies with a Pseudoscalar, Photons, and Gravitons*, [arXiv:2510.12138](https://doi.org/10.48550/arxiv.2510.12138) (2025).

[3] K. Häring and A. Zhiboedov, *Gravitational Regge bounds*, [arXiv:2202.08280](https://doi.org/10.48550/arxiv.2202.08280) (2022).

[4] S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, *Sharp boundaries for the swampland*, JHEP **07** (2021) 110, [doi:10.1007/jhep07(2021)110](https://doi.org/10.1007/jhep07%282021%29110).

[5] A. Sinha and A. Zahed, *Crossing Symmetric Dispersion Relations in Quantum Field Theories*, Phys. Rev. Lett. **126**, 181601 (2021), [doi:10.1103/physrevlett.126.181601](https://doi.org/10.1103/physrevlett.126.181601).
