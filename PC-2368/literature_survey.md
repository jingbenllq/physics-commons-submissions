# Literature Survey: Half-Space Gravitational Positivity Bounds, Crossing-Symmetric Dispersion Relations, and $ISO(1,2)$ Partial Waves (PC-2368)

## 1. Seed Sources & Exact Provenance of Problem PC-2368

### 1.1 Dong (2026), *"Infrared-Finite Positivity Bounds in 4D Gravity"* — Version 1 vs. Version 2
- **Primary preprint records (inspected from arXiv LaTeX sources):**
  - Version 1: Ziyu Dong (2026), *"Infrared-Finite Positivity Bounds in 4D Gravity"*, [arXiv:2610.19149v1](https://arxiv.org/abs/2610.19149v1) ([PDF](https://arxiv.org/pdf/2610.19149v1)).
  - Version 2: Ziyu Dong (2026), *"Infrared-Finite Positivity Bounds in 4D Gravity"*, [arXiv:2610.19149v2](https://arxiv.org/abs/2610.19149v2) ([PDF](https://arxiv.org/pdf/2610.19149v2)).
- **Core physical setup:** Elastic $2 \to 2$ scattering of identical massless scalars coupled to Einstein gravity in 4D Minkowski half-space $y > 0$ with a Dirichlet reflecting wall at $y = 0$ (and a second wall at $y = Y_0$ to regulate infrared divergences when loops are included). Translating the 4D bulk kinematics to the conserved $(2+1)$-dimensional wall-parallel momenta $p_{i\parallel}$ ($i = 1, 2, 3, 4$, all incoming) with Dirichlet standing-wave normal modes $u_k(y) = 2\mathrm{i}\sin(k y)$ ($k > 0$) yields effective 3D massive kinematics $p_{i\parallel}^2 = k_i^2$ (mostly-minus metric $\eta_{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$) and
  $$s_\parallel + t_\parallel + u_\parallel = c \equiv \sum_{i=1}^4 k_i^2.$$
  In half-space, the image-charge subtraction in the massless graviton propagator $G_{\rm half}(y_1, y_2; q_\parallel) = \frac{1}{2q_\parallel}(e^{-q_\parallel |y_1 - y_2|} - e^{-q_\parallel (y_1 + y_2)})$ removes the $1/t_\parallel$ pole at $t_\parallel \to 0$, rendering the tree-level low-energy amplitude finite in the forward limit $q_\parallel \equiv \sqrt{-t_\parallel} \to 0$ (approaching $\min(y_1, y_2) - y_1 y_2 q_\parallel + O(q_\parallel^2)$).
- **Exact evolution from v1 to v2 (origin of PC-2368):**
  - In **v1** (Section 4, `04_halfspace_bootstrap.tex`), Dong conjectured that for a $t_\parallel \leftrightarrow u_\parallel$ crossing-symmetric amplitude (exchanging normal-mode labels of exchanged legs as well), one could apply the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) using
    $$\frac{1}{w_\parallel} = \frac{1}{t_\parallel} + \frac{1}{u_\parallel}, \qquad q_w = \sqrt{-w_\parallel},$$
    smeared over $\mathrm{d}q_w$ with $4q_w^2 \le \Lambda^2 - c$ (so $t_\parallel, u_\parallel$ remain real on both cuts) and over normal-mode labels, to obtain an IR-finite positivity functional isolating finitely many bulk EFT Wilson coefficients.
  - In **v2**, Dong **removed** the v1 fixed-$w_\parallel$ prescription and replaced it with compact $t_\parallel$-channel moments on $R$-curves (`eq:R-curve`, `eq:compact-crossing-functional`, `eq:common-cut-angle`, `eq:cubic-physical-harmonic`, `eq:common-dq-halfspace-probes`), using a two-wall Dirichlet-Dirichlet (DD) strip of width $Y_0$ and localized wavepackets away from the walls (`eq:halfspace-contact-bound`, `eq:halfspace-computed-bound`, reporting boundary-layer fractions $5.96 \times 10^{-8}$ for $g_2$ and $8.58 \times 10^{-6}$ for $g_3$ at $Y_0 \Lambda = 65$). Version 2 explicitly leaves open whether positive combinations of moments in the fixed-$w_\parallel$ (or alternative) prescription can isolate a finite set of bulk EFT Wilson coefficients.
- **Role in PC-2368:** Problem PC-2368 directly tests the deleted v1 fixed-$w_\parallel$ prescription: does there exist a nonzero smearing over $\mathrm{d}q_w$ and normal-mode labels that is simultaneously $ISO(1,2)$-UV-positive on both physical $s_\parallel$ and $u_\parallel$ cuts and isolates a nonempty finite set of local bulk EFT Wilson coefficients, or is there an exact mathematical obstruction?

### 1.2 Dong, Jeong, Pomarol (2025), *"Causal Bounds on EFTs with anomalies with a Pseudoscalar, Photons, and Gravitons"*
- **Bibliographic record:** Zi-Yu Dong, Jaehoon Jeong, Alex Pomarol (2025), *"Causal Bounds on EFTs with anomalies with a Pseudoscalar, Photons, and Gravitons"*, [arXiv:2510.12138v1](https://arxiv.org/abs/2510.12138v1), DOI `10.48550/arxiv.2510.12138`.
- **Technical connection (Appendix A, `appendix:dispersion_relation_at_fixed_w`):** Introduces the flat-space fixed-$w$ twice-subtracted dispersion relation (`eq:dispersion_rel_at_fixed_w`) using $1/w = 1/t + 1/u$ for massless 4D scattering ($s + t + u = 0$, $c = 0$). In massless 4D flat space ($c = 0$, $k_i = 0$):
  1. $t + u = -s$ and $tu = -w s = q_w^2 s$, so every local symmetric polynomial $(s^2+t^2+u^2)^p (stu)^q$ has $s$-expansion coefficients at $O(s^2)$ that vanish for all $p + q \ge 3$ except for a finite set of Wilson coefficients (`g_2, g_3, g_4,...` at fixed power of $w$ — specifically, at $c = 0$, $X = 2s^2 - 2q_w^2 s$ and $Y = q_w^2 s^2$, so $[s^2](X^p Y^q)$ vanishes identically whenever $p + 2q > 2$!).
  2. Consequently, in **4D flat space** ($k_i = 0$), the fixed-$w$ 2SDR at $O(s^2)$ genuinely isolates a **finite** set of bulk EFT Wilson coefficients ($X$, $Y$, $X^2$ — only $g_2, g_3, g_4$!) because $X(s=0) = 0$ and $Y(s=0) = 0$ identically!
  3. **Crucial insight for PC-2368:** In 4D half-space ($k_i > 0$), breaking normal translation invariance injects nonzero normal momentum transfers $(k_t^2, k_u^2)$ so that $X(\sigma = 0) = 2(k_t^4 + k_t^2 k_u^2 + k_u^4) > 0$ and $Y(\sigma = 0) = k_t^2 k_u^2(k_t^2 + k_u^2) \ge 0$ do **not** vanish at $\sigma \equiv s_\parallel - c = 0$! This single structural difference is the algebraic seed of Obstruction Theorem 1: whereas flat-space fixed-$w$ 2SDR terminates at $1/M^{10}$, the half-space fixed-$w_\parallel$ 2SDR generates an **infinite tower** of bulk Wilson coefficients ($X^p Y^q$ for all $p, q \ge 0$) with bounded $q_w^2$-degree ($\le 2$).

---

## 2. Foundational Gravitational Positivity & Impact-Parameter Smearing Literature

| Study | Authors & Year | Core Contribution Relevant to PC-2368 | Identifier |
|---|---|---|---|
| **Sharp boundaries for the swampland** | Caron-Huot, Mazáč, Rastelli, Simmons-Duffin (2021) | Introduced compactly supported impact-parameter smearing $\int_0^{q_{\max}} \mathrm{d}q\, f(q) \mathcal{M}(s, -q^2)$ in $D \ge 5$ to tame the $t$-channel graviton pole $-8\pi G s^2/t$ while preserving UV positivity across all spins $J$; proved the logarithmic IR divergence in $D = 4$ prevents strict IR-finite positive functionals without an IR cutoff. | DOI: `10.1007/jhep07(2021)110` |
| **Causality constraints on corrections to Einstein gravity** | Caron-Huot, Li, Parra-Martinez, Simmons-Duffin (2023) | Extended dispersive impact-parameter smearing to spinning graviton scattering and higher-curvature corrections ($R^3$, $R^4$), establishing quantitative $O(1)$ bounds in $D \ge 5$ and logarithmic sensitivity in $D = 4$. | DOI: `10.1007/jhep05(2023)122` |
| **String loops and gravitational positivity bounds** | Caron-Huot, Tokuda (2024) | Analyzed gravitational loop effects and light-particle imprints on dispersive sum rules, clarifying when tree-level gravity bounds receive IR loop corrections. | DOI: `10.1007/jhep11(2024)055` |
| **Gravitational Regge bounds** | Häring, Zhiboedov (2022) | Proved the gravitational Regge boundedness $\vert\mathcal{M}(s,t)\vert < o(s^2)$ for $t < 0$ required to justify twice-subtracted dispersion relations in gravitational EFTs. | DOI: `10.48550/arxiv.2202.08280` |
| **What is the graviton pole made of?** | Häring, Zhiboedov (2024) | Analyzed the microscopic origin and dispersive sum rules of the massless graviton pole and its interplay with UV Regge trajectories. | OpenAlex: `W7093715000` |
| **Positivity bounds and the massless spin-2 pole** | Alberte, de Rham, Jaitly, Tolley (2020) | Demonstrated how the $t$-channel massless spin-2 pole obstructs standard forward-limit positivity bounds in 4D, and explored subtracting or regulating the graviton pole. | DOI: `10.1103/physrevd.102.125023` |
| **QED positivity bounds** & **Reverse Bootstrapping** | Alberte, de Rham, Jaitly, Tolley (2021, 2022) | Investigated gravitational positivity bounds in 4D scalar QED and reverse-bootstrapping constraints from IR loops and Regge behavior. | DOI: `10.1103/physrevd.103.125020`; `10.1103/physrevlett.128.051602` |
| **Finite energy sum rules for gravitational Regge amplitudes** | Noumi, Tokuda (2022) | Formulated finite-energy gravitational sum rules and analyzed the interplay of the graviton pole with Reggeized UV completions. | DOI: `10.48550/arxiv.2212.08001` |
| **IR side of positivity bounds** | Bellazzini, Riembau, Riva (2022) | Systematized IR loop and massless-exchange effects on dispersive positivity bounds and EFT Wilson-coefficient extraction. | DOI: `10.1103/physrevd.106.105008` |
| **Positivity with Long-Range Interactions** | Bellazzini, Berman, Isabella, Riva, Romano, Sciotti (2025) | Addressed positivity bounds in the presence of long-range forces ($1/t$ poles) and IR-finite observables. | DOI: `10.48550/arxiv.2512.13780` |
| **On (scalar QED) gravitational positivity bounds** | Hamada, Kuramochi, Loges, Nakajima (2023) | Evaluated 4D gravitational positivity bounds with compact smearing and explicit UV-cutoff dependence. | DOI: `10.1007/jhep05(2023)076` |
| **Sampling the Graviton Pole and Deprojecting the Swampland** | Peng, Rodina, Tokareva, Xu (2026) | Recent analysis of graviton-pole sampling functionals and finite-cutoff projection onto Wilson coefficients. | OpenAlex: `W7154865533` |
| **Snowmass White Paper: UV Constraints on IR Physics** | de Rham, Kundu, Reece, Tolley, Zhou (2022) | Comprehensive review of dispersive positivity bounds, crossing-symmetric null constraints, impact-parameter functionals, and 4D gravitational IR subtleties. | DOI: `10.48550/arxiv.2203.06805` |

---

## 3. Crossing-Symmetric Dispersion Relations & Full-Crossing Sum Rules

| Study | Authors & Year | Core Contribution Relevant to PC-2368 | Identifier |
|---|---|---|---|
| **Crossing Symmetric Dispersion Relations in Quantum Field Theories** | Sinha, Zahed (2020, 2021) | Constructed manifestly $s,t,u$-crossing-symmetric dispersion relations parameterized by the symmetric variable $a = stu/(st + tu + us)$ (analogous to $w_\parallel = t_\parallel u_\parallel/(t_\parallel + u_\parallel)$ in the $t_\parallel \leftrightarrow u_\parallel$ two-channel reduction), showing how branch cuts of the kinematic variable enter the dispersive representation. | DOI: `10.1103/physrevlett.126.181601`, PMID: `34018779`; `10.48550/arxiv.2012.04877` |
| **New positivity bounds from full crossing symmetry** | Tolley, Wang, Zhou (2020) | Derived two-sided bounds on higher-derivative EFT coefficients by combining fixed-$t$ dispersion relations with $s \leftrightarrow u$ and $s \leftrightarrow t$ crossing null constraints. | DOI: `10.48550/arxiv.2011.02400` |
| **Constraints on Regge behavior from IR physics** | de Rham, Jaitly, Tolley (2022, 2023) | Connected IR dispersion moments, null constraints, and allowed UV Regge behavior. | DOI: `10.1103/physrevd.108.046011` |

---

## 4. Technical Ingredients: $ISO(1,2)$ Partial Waves & Half-Space Graviton Propagator

### 4.1 $ISO(1,2)$ Partial-Wave Decomposition in $d_\parallel = 2+1$
In 4D half-space $y > 0$, the unbroken spacetime symmetry is the 3D Poincaré group $ISO(1,2)$ acting on the wall-parallel coordinates $x^\mu_\parallel = (t, x^1, x^2)$. For $2 \to 2$ scattering of external normal modes $(k_1, k_2) \to (k_3, k_4)$ (acting as 3D massive particles of masses $m_i = k_i > 0$):
- The little group for massive intermediate states of invariant mass $\sqrt{s_\parallel} \ge \Lambda$ in $d_\parallel = 3$ is $O(2)$ (rotations in the 2D spatial plane parallel to the wall, plus wall-parallel spatial parity).
- The irreducible spherical harmonics on $S^1$ are $\cos(\ell\theta_s) = T_\ell(\cos\theta_s)$ ($\ell \in \mathbb{Z}_{\ge 0}$), the Chebyshev polynomials of the first kind (the $d_\parallel = 3$ specialization of the Gegenbauer polynomials $C_\ell^{((d_\parallel-3)/2)}(\cos\theta)$ via $\lim_{\alpha \to 0} \frac{1}{\alpha} C_\ell^\alpha(\cos\theta) = \frac{2}{\ell} T_\ell(\cos\theta)$ for $\ell \ge 1$, with $T_0(z) = 1$).
- Unitarity in the $s_\parallel$-channel requires that for every UV mass squared $x = s_\parallel' \ge \Lambda^2$ and every spin $\ell \ge 0$, the absorptive spectral density $\rho_\ell^{(s)}(x; k_1, k_2; k_3, k_4)$ is a **positive semidefinite (PSD) Hermitian kernel** on the two-particle normal-mode Hilbert space $\mathcal{H}_{2}$ (symmetric under $1 \leftrightarrow 2$ for identical scalars):
  $$\mathrm{Im}_s \mathcal{M}(x, t_\parallel; k_1, k_2, k_3, k_4) = \sum_{\ell = 0}^{\infty} n_\ell\, \rho_\ell^{(s)}(x; k_1, k_2; k_3, k_4)\, T_\ell(\cos\theta_s(x, t_\parallel; k_i)), \qquad \rho_\ell^{(s)}(x) \succeq 0.$$
  An identical $ISO(1,2)$ PSD decomposition holds on the $u_\parallel$-cut ($u_\parallel' = x \ge \Lambda^2$) with $\rho_\ell^{(u)}(x; k_1, k_4; k_3, k_2) \succeq 0$ and Chebyshev polynomial $T_\ell(\cos\theta_u(x, t_\parallel; k_i))$.
- **Key kinematic distinction from equal-mass scattering:** The scattering angle $\cos\theta_s$ satisfies
  $$\cos\theta_s(x, t_\parallel; k_i) = \frac{2 x t_\parallel + x^2 - c x + (k_1^2 - k_2^2)(k_3^2 - k_4^2)}{\sqrt{\lambda(x, k_1^2, k_2^2)\,\lambda(x, k_3^2, k_4^2)}},$$
  where $\lambda(a,b,c) = a^2 + b^2 + c^2 - 2ab - 2ac - 2bc$. Crucially, for **unequal external masses** $(k_1, k_2) \neq (k_3, k_4)$, the point $t_\parallel = 0$ (which corresponds to $q_w = 0$) does **not** lie inside the physical interval $[-1, 1]$ for both cuts simultaneously: instead, $\cos\theta > 1$ on an open interval $q_w \in [0, q_*(x; k_i))$ on at least one cut, where $T_\ell(\cos\theta) = \cosh(\ell\,\mathrm{arccosh}(\cos\theta))$ grows **exponentially** in $\ell$. This is the geometric engine of Obstruction Theorem 2.

### 4.2 Half-Space vs. Two-Wall Graviton Propagator and Image-Charge Structure
In half-space $y > 0$ with Dirichlet boundary conditions at $y = 0$, the mixed momentum-position Green's function for a massless field with Euclidean parallel momentum transfer $q_\parallel = \sqrt{-t_\parallel} > 0$ is
$$G_{\rm half}(y_1, y_2; q_\parallel) = \int_0^\infty \frac{\mathrm{d}k_\perp}{\pi}\,\frac{2\sin(k_\perp y_1)\sin(k_\perp y_2)}{q_\parallel^2 + k_\perp^2} = \frac{e^{-q_\parallel |y_1 - y_2|} - e^{-q_\parallel (y_1 + y_2)}}{2 q_\parallel}.$$
As $q_\parallel \to 0^+$:
$$G_{\rm half}(y_1, y_2; q_\parallel) = \min(y_1, y_2) - y_1 y_2\, q_\parallel + O(q_\parallel^2).$$
This exhibits two essential features:
1. **IR finiteness for localized packets, IR divergence for single standing waves:** The $1/q_\parallel$ pole cancels, leaving a finite limit $\min(y_1, y_2)$ for wavepackets localized at finite $y \sim y_0$, whereas a delocalized standing wave on $[0, Y_0]$ produces a graviton-to-local ratio scaling as $Y_0^2 \to \infty$ as $Y_0 \to \infty$.
2. **Non-analytic $\sqrt{-t_\parallel}$ branch point in pure half-space:** The linear $-y_1 y_2 \sqrt{-t_\parallel}$ term induces a continuum normal-momentum branch cut starting at $t_\parallel = 0$ (hence $\sigma^{1/4}$ at $\sigma = 0$ on the fixed-$w_\parallel$ slice!). Introducing a second Dirichlet wall at $y = Y_0$ discretizes $k_\perp = n\pi/Y_0$ ($n \ge 1$) and replaces $G_{\rm half}$ with the meromorphic Green's function
   $$G_{\rm DD}(y_1, y_2; q_\parallel) = \frac{\sinh(q_\parallel y_<)\,\sinh(q_\parallel (Y_0 - y_>))}{q_\parallel \sinh(q_\parallel Y_0)} = y_<\!\left(1 - \frac{y_>}{Y_0}\right) + O(q_\parallel^2),$$
   which removes the $\sqrt{-t_\parallel}$ branch point at $t_\parallel = 0$ and pushes the first $t_\parallel$-channel singularity to $t_\parallel = +(\pi/Y_0)^2$.

---

## References

- Ziyu Dong (2026), *"Infrared-Finite Positivity Bounds in 4D Gravity"*, [arXiv:2610.19149v1](https://arxiv.org/abs/2610.19149v1) and [arXiv:2610.19149v2](https://arxiv.org/abs/2610.19149v2).
- Zi-Yu Dong, Jaehoon Jeong, Alex Pomarol (2025), *"Causal Bounds on EFTs with anomalies with a Pseudoscalar, Photons, and Gravitons"*, `10.48550/arxiv.2510.12138`.
- Simon Caron-Huot, Dalimil Mazáč, Leonardo Rastelli, David Simmons-Duffin (2021), *"Sharp boundaries for the swampland"*, `10.1007/jhep07(2021)110`.
- Simon Caron-Huot, Yue-Zhou Li, Julio Parra-Martinez, David Simmons-Duffin (2023), *"Causality constraints on corrections to Einstein gravity"*, `10.1007/jhep05(2023)122`.
- Simon Caron-Huot, Junsei Tokuda (2024), *"String loops and gravitational positivity bounds: imprint of light particles at high energies"*, `10.1007/jhep11(2024)055`.
- Kelian Häring, Alexander Zhiboedov (2022), *"Gravitational Regge bounds"*, `10.48550/arxiv.2202.08280`.
- Kelian Häring, Alexander Zhiboedov (2024), *"What is the graviton pole made of?"*, OpenAlex `W7093715000`.
- Aninda Sinha, Ahmadullah Zahed (2020, 2021), *"Crossing Symmetric Dispersion Relations in Quantum Field Theories"*, `10.1103/physrevlett.126.181601` (PMID `34018779`) and `10.48550/arxiv.2012.04877`.
- Andrew J. Tolley, Zi-Yue Wang, Shuang-Yong Zhou (2020), *"New positivity bounds from full crossing symmetry"*, `10.48550/arxiv.2011.02400`.
- Lāsma Alberte, Claudia de Rham, Sumer Jaitly, Andrew J. Tolley (2020), *"Positivity bounds and the massless spin-2 pole"*, `10.1103/physrevd.102.125023`.
- Lāsma Alberte, Claudia de Rham, Sumer Jaitly, Andrew J. Tolley (2021), *"QED positivity bounds"*, `10.1103/physrevd.103.125020`.
- Lāsma Alberte, Claudia de Rham, Sumer Jaitly, Andrew J. Tolley (2022), *"Reverse Bootstrapping: IR Lessons for UV Physics"*, `10.1103/physrevlett.128.051602`.
- Claudia de Rham, Sandipan Kundu, Matthew Reece, Andrew J. Tolley, Shuang-Yong Zhou (2022), *"Snowmass White Paper: UV Constraints on IR Physics"*, `10.48550/arxiv.2203.06805`.
- Claudia de Rham, Sumer Jaitly, Andrew J. Tolley (2022, 2023), *"Constraints on Regge behavior from IR physics"*, `10.1103/physrevd.108.046011` and `10.48550/arxiv.2212.04975`.
- Toshifumi Noumi, Junsei Tokuda (2022), *"Finite energy sum rules for gravitational Regge amplitudes"*, `10.48550/arxiv.2212.08001`.
- Brando Bellazzini, Marc Riembau, Francesco Riva (2022), *"IR side of positivity bounds"*, `10.1103/physrevd.106.105008`.
- Brando Bellazzini, Jeffrey W. Berman, Giulia Isabella, Federico Riva, M. Romano, Francesco Sciotti (2025), *"Positivity with Long-Range Interactions"*, `10.48550/arxiv.2512.13780`.
- Yuta Hamada, Rinto Kuramochi, Gregory J. Loges, Sota Nakajima (2023), *"On (scalar QED) gravitational positivity bounds"*, `10.1007/jhep05(2023)076`.
- Guangzhuo Peng, Laurentiu Rodina, Anna Tokareva, Yongjun Xu (2026), *"Sampling the Graviton Pole and Deprojecting the Swampland"*, OpenAlex `W7154865533`.
