# Double-Soft Dilaton Theorem at an Unstable Scalar Pole (OpenRSI PC-13407)

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a technical research note prepared for OpenRSI Physics Commons (`PC-13407`, evaluated by `Expert review`). Automated checks and Physics Commons listings do **not** constitute formal peer review or journal publication.
> - **Rigor Tiers**: The Euler/Ward-identity derivation, Identity-Theorem continuation, tree-level DET off-shell current Ward identity / non-pole remainder calculation, and anomalous-threshold cancellation analysis are exact analytical arguments; the 35–50 digit `mpmath` benchmarks in `verify_pc13407.py` (`EXIT=0`, `check_output.txt`) are finite numerical checks of solvable large-$N$ models.
> - **Explicit Scope Caveats & Non-Claims**:
>   1. *Leading-$1/N$ limit*: Non-perturbative checks are carried out at leading $1/N$ in $O(N)$ models; finite-$N$ multi-particle inelastic cuts above $s_{\text{inel}}$ are not explicitly solved numerically.
>   2. *Operator locality & detuning in $d = 3$*: In the revised $d = 3$ two-sector BMB flat-direction model, $p \in \{0.5, 1.5, 2.5\}$ are fractional powers of $-\rho_\chi > 0$ smooth around the symmetry-broken vacuum (non-polynomial at $\rho_\chi = 0$). Both $p = 1$ ($-\rho_\chi$, matching $d - 2$) and $p = 2$ ($(-\rho_\chi)^2$, $\Delta_{\mathcal{O}} = 2 \neq d - 2 = 1$) are strictly local polynomials. The model includes a small scale-invariant detuning $\delta > 0$ (preserving classical scale invariance and zero trace anomaly) alongside the single weak explicit scale-breaking operator $U_{\text{def}}(\rho_\chi) = -g_p(-\rho_\chi)^p$ with $g_p \propto \delta \to 0^+$.
>   3. *Trace anomaly & UV cutoff in $d = 4$*: The $d = 4$ large-$N$ linear sigma model carries a nonzero trace anomaly $\beta(\lambda) = \lambda^2/(8\pi^2)$ and a Landau-pole UV cutoff $\Lambda_L$, rather than being a UV-complete infrared fixed point.
> - **Revision 2 Note (Addressing `#10334`)**: This revision (i) withdraws the earlier single-sector $d = 3$ $\eta = 0.8$ model (whose $g_p = 0$ gap equation admitted only $\bar\sigma = 0$) and replaces it with the exact two-sector large-$N$ $O(N)_\chi \times O(N)_\pi$ BMB flat-direction model, and (ii) withdraws the misplaced citation to Cheung–Helset–Parra-Martinez (2022) and computes the off-shell non-pole remainder $-q_\mu R_{\text{rem}}^\mu(q; p)/F_D$ directly for arbitrary off-shell $q$ in tree-level DET.
> - **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and verification scripting were prepared with AI research/coding assistance; notation, sign conventions, and defensive caveats were audited before packaging.

---

## Executive Summary & Main Theorems

We address OpenRSI Physics Commons problem **PC-13407**: in a relativistic quantum field theory in $d > 2$ spacetime dimensions where spontaneous scale symmetry breaking is explicitly broken solely by a single scale-primary scalar operator $\mathcal{O}$ of scaling dimension $\Delta_{\mathcal{O}} \le d$ entering $T^\rho{}_\rho = \mathcal{O}$ with $[i Q_D, \mathcal{O}(x)] = (\Delta_{\mathcal{O}} + x\cdot\partial)\mathcal{O}(x)$ and $\langle \mathcal{O} \rangle \neq 0$, suppose lighter Goldstone or pseudo-Goldstone bosons (pions) satisfy $2 m_\pi < m_D \ll m_{\text{had}}$, pushing the dilaton onto the second Riemann sheet (Sheet II) as a complex resonance pole $s_D = (M_D - i\Gamma_D/2)^2$ across the elastic two-pion branch cut.

1. **Question 1 (Rigorous Sheet-II Pole-Residue Formulation):** **YES.** Both the single-soft and double-soft (3-point) dilatation Ward identities admit an **exact, non-perturbative formulation** in terms of analytically continued Green's functions and Sheet-II complex pole residues, with unambiguous specification of the continuation path, the triangle Landau anomalous threshold, and the order of soft and pole limits:
   - **Single-soft identity (Sheet I vs. Sheet II):** The zero-momentum dilatation Ward identity
     $$-i G_{2,M}^{\text{I}}(0) = \Delta_{\mathcal{O}} \langle \mathcal{O} \rangle \in \mathbb{R}$$
     is an **exact Sheet-I identity** at $s = 0$. Relating it to the complex Sheet-II pole residue $\operatorname*{Res}_{s = s_D} G_{2,M}^{\text{II}}(s) = i F_D^2 s_D^2$ requires a Källén–Lehmann dispersion relation and contour deformation across the two-pion cut $[4 m_\pi^2, \infty)$, yielding
     $$-\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle = \operatorname{Re}\!\left(F_D^2 s_D\right) + \Delta_{\text{cut}}, \qquad \operatorname{Im}\!\left(F_D^2 s_D\right) \neq 0.$$
     Hence the complex pole product $-F_D^2 s_D$ **never** equals the real vacuum condensate $\Delta_{\mathcal{O}}\langle \mathcal{O}\rangle$ at finite width $\Gamma_D > 0$: it always acquires an $O(\Gamma_D/M_D)$ imaginary shift (compensated by the conjugate Sheet-II pole $s_D^*$ and two-pion continuum) and, whenever $m_\pi > 0$ or $d = 4$, also a real continuum/subtraction shift $\Delta_{\text{cut}} \neq 0$.
   - **Double-soft / 3-point Sheet-II identity (Exact at Finite Width):** By the Identity Theorem of complex analysis, the exact off-shell momentum-space dilatation Ward identity on Sheet I continues uniquely across the elastic two-pion cut $(4 m_\pi^2, s_{\text{inel}})$ onto Sheet II:
     $$G_{3,M}^{\text{II,II}}(q=0; s, s) = i\left[(2\Delta_{\mathcal{O}} - d) - 2 s \frac{\partial}{\partial s}\right] G_{2,M}^{\text{II}}(s).$$
     Substituting $G_{2,M}^{\text{II}}(s) = \frac{i F_D^2 s_D^2}{s - s_D} + R_2^{\text{II}}(s)$ gives the exact Sheet-II Laurent expansion around $s = s_D$:
     $$G_{3,M}^{\text{II,II}}(0; s, s) = \frac{-2 F_D^2 s_D^3}{(s - s_D)^2} + \frac{F_D^2 s_D^2 \left(d - 2 - 2\Delta_{\mathcal{O}}\right)}{s - s_D} + \text{regular}.$$
     The double-pole residue yields the exact, gauge- and field-redefinition-invariant complex gravitational trace form factor
     $$\Theta_D^{\text{II}}(0) \equiv \langle D^{\text{II}} | T^\rho{}_\rho(0) | D^{\text{II}} \rangle = 2 s_D$$
     at **arbitrary finite width $\Gamma_D \neq 0$ and for EVERY $\Delta_{\mathcal{O}} \in (0, d)$**.
   - **Order of Limits & Anomalous Thresholds:** Let **Order A** denote $q \to 0$ first on Sheet I followed by $s \to s_D$ on Sheet II, and **Order B** denote continuing both external legs symmetrically to Sheet II ($p^2 \to s_D, p'^2 \to s_D$ at fixed spacelike $t = q^2$ on Sheet I) to extract $\Theta_D^{\text{II}}(t)$, followed by $t \to 0$. For $2 m_\pi < M_D$ ($m_\pi > 0$), the equal-mass pion triangle has its leading Landau anomalous threshold at
     $$t_{\text{anom}}(s_D) = 4 s_D - \frac{s_D^2}{m_\pi^2},$$
     strictly separated from $t = 0$ in the left half-plane. Inside the open analyticity disk $|t| < \min(4 m_\pi^2, |t_{\text{anom}}(s_D)|)$, the $1/\sqrt{-t}$ collinear discontinuities from the two Sheet-II crossings **cancel identically**, so $\Theta_D^{\text{II}}(t)$ is analytic at $t = 0$ and **Order A and Order B commute**: $\lim_{t \to 0} \Theta_D^{\text{II},(B)}(t) = \Theta_D^{\text{II},(A)}(0) = 2 s_D$. By contrast, a mismatched continuation onto Sheet $(\text{I}, \text{II}, \text{I})$ (only one leg continued to Sheet II) or crossing past $t_{\text{anom}}(s_D)$ leaves an uncancelled $1/\sqrt{-t}$ divergence. In the exact massless-pion limit $m_\pi = 0$, the threshold $4 m_\pi^2 = 0$ pinches $t = 0$, but the $1/\sqrt{-t}$ infrared divergence of the pion triangle is **exactly cancelled** by the $q$-channel pion bubble resummation, preserving $\lim_{t\to 0^-} \Theta_D^{\text{II},(B)}(t) = 2 s_D$.

2. **Question 2 (Does Consistency Require $\Delta_{\mathcal{O}} = d - 2$?):** **NO — NEITHER FOR A STABLE DILATON NOR FOR AN UNSTABLE SHEET-II POLE.**
   - Even in the **stable-dilaton** limit, Zwicky's derivation of $\Delta_{\mathcal{O}} = d - 2$ (`arXiv:2312.13761`, `arXiv:2508.16501`) relies on two compounding mathematical errors: (i) dropping the non-vanishing massive-leg non-pole current-correlator remainder $\lim_{q\to 0} i q_\mu R_{\text{rem}}^\mu(q; p)$ (evaluated directly in Section 2.2 for arbitrary off-shell $q$ in tree-level DET without any massless-scalar assumption), and (ii) omitting the $x\cdot\partial h(x)$ term during Schwartz-space integration by parts on $\mathcal{O}_h = \int d^d x\, h(x)\mathcal{O}(x)$, which artificially manufactures a spurious factor $(\Delta_{\mathcal{O}} - d)$ that in reality cancels identically against $-d$.
   - The true off-shell and Sheet-II dilatation Ward identities are **100% mutually consistent for EVERY $\Delta_{\mathcal{O}} \in (0, d)$**: $\Theta_D^{\text{II}}(0) = 2 s_D$ emerges identically from the double pole independent of $\Delta_{\mathcal{O}}$, while $\Delta_{\mathcal{O}}$ appears exclusively in the single-pole residue $(d - 2 - 2\Delta_{\mathcal{O}}) F_D^2 s_D^2$, imposing zero constraint on $\Delta_{\mathcal{O}}$.
   - We prove this both abstractly and by explicit non-perturbative counterexamples: an **exact UV-finite, anomaly-free $d = 3$ two-sector large-$N$ $O(N)_\chi \times O(N)_\pi$ BMB flat-direction model** (with an exact global-minimum flat direction $y = \epsilon x$ and massless dilaton $M_D = 0$ at $g_p = \delta = 0$, deformed by tiny scale-invariant detuning $\delta > 0$ plus a single weak explicit scale-breaking operator $-g_p(-\rho_\chi)^p$ of tunable dimension $\Delta_{\mathcal{O}} \in \{0.5, 1.0, 1.5, 2.0, 2.5\}$, where $d - 2 = 1.0$ is not singled out) and an exact **4D $O(N)$ linear sigma model** (both weak-coupling 1-loop and large-$N$ bubble-resummed, fulfilling the PC-13407 entry point and tracking the $\beta(\lambda)$ trace anomaly and Hubbard–Stratonovich contact term).

---

## 1. Conventions and Exact Momentum-Space Dilatation Ward Identities

We work in $d > 2$ Minkowski spacetime dimensions with metric $\eta_{\mu\nu} = \text{diag}(+1, -1, \dots, -1)$. Let $T^{\mu\nu}$ be the symmetric, improved energy-momentum tensor with dilatation current $J_D^\mu(x) = x_\nu T^{\mu\nu}(x)$ satisfying
$$\partial_\mu J_D^\mu(x) = T^\rho{}_\rho(x) = \mathcal{O}(x), \qquad [i Q_D, \mathcal{O}(x)] = \left(\Delta_{\mathcal{O}} + x\cdot\partial\right)\mathcal{O}(x),$$
where $Q_D = \int d^{d-1}x\, J_D^0(x)$ and $\mathcal{O}$ is the sole explicit scale-breaking operator (a scale primary of dimension $\Delta_{\mathcal{O}} \le d$ with $\langle \mathcal{O} \rangle \neq 0$). In terms of the bare/renormalized Lagrangian deformation $\mathcal{L} = \mathcal{L}_{\text{scale-inv}} + g\, \hat{\mathcal{O}}$ (where $\hat{\mathcal{O}}$ has scaling dimension $\Delta_{\mathcal{O}}$ and $g$ is the sole dimensionful coupling, carrying mass dimension $d - \Delta_{\mathcal{O}}$),
$$\mathcal{O}(x) = T^\rho{}_\rho(x) = -(d - \Delta_{\mathcal{O}})\, g\, \hat{\mathcal{O}}(x), \qquad S_M = S_{\text{inv}} - \frac{1}{d - \Delta_{\mathcal{O}}} \int d^d x\, \mathcal{O}(x).$$
Define the connected Minkowski momentum-space $n$-point functions of $\mathcal{O}$ (with $s \equiv p^2$):
$$G_{2,M}(p) \equiv \int d^d x\, e^{i p\cdot x} \langle 0 | T\, \mathcal{O}(x)\mathcal{O}(0) | 0 \rangle_c, \qquad G_{3,M}(q, p, -p-q) \equiv \int d^d x\, d^d y\, e^{i q\cdot x + i p\cdot y} \langle 0 | T\, \mathcal{O}(x)\mathcal{O}(y)\mathcal{O}(0) | 0 \rangle_c,$$
and their Euclidean counterparts $\tilde{G}_{2,E}(p_E) = i G_{2,M}(p)\big|_{p^2 = -p_E^2} \equiv D_{\mathcal{O}}(s)$ and $\tilde{G}_{3,E}(q_E, p_E, -p_E-q_E)$ (so that for a stable scalar pole of mass $m_D$ with $\langle 0 | \mathcal{O} | D \rangle = F_D m_D^2$, $G_{2,M}(s) = \frac{i F_D^2 m_D^4}{s - m_D^2 + i 0^+}$ and $D_{\mathcal{O}}(s) = \frac{-F_D^2 m_D^4}{s - m_D^2 + i 0^+}$).

### Exact Derivation via Euler Scaling + Path-Integral Differentiation

Because $\mathcal{O} = T^\rho{}_\rho$ has **engineering (total) mass dimension $d$**, $\langle \mathcal{O} \rangle$ has mass dimension $d$ and $G_{2,M}(p; g)$ has total mass dimension $2d - d = d$. Since $g$ is the sole dimensionful coupling (mass dimension $d - \Delta_{\mathcal{O}}$), Euler's theorem for homogeneous functions gives:
$$(d - \Delta_{\mathcal{O}})\, g \frac{\partial}{\partial g} \langle \mathcal{O} \rangle = d\, \langle \mathcal{O} \rangle, \qquad \left[(d - \Delta_{\mathcal{O}})\, g \frac{\partial}{\partial g} + p\cdot\frac{\partial}{\partial p}\right] G_{2,M}(p; g) = d\, G_{2,M}(p; g).$$
On the other hand, differentiating the path integral with $e^{i S_M} = \exp\!\left(i S_{\text{inv}} - \frac{i}{d-\Delta_{\mathcal{O}}} \int d^d z\, \mathcal{O}(z)\right)$ with respect to $\ln g$ differentiates both the explicit $g$ prefactor(s) in each $\mathcal{O}$ insertion and the action:
$$g \frac{\partial}{\partial g} \langle \mathcal{O} \rangle = \langle \mathcal{O} \rangle - \frac{i}{d - \Delta_{\mathcal{O}}} G_{2,M}(0), \qquad g \frac{\partial}{\partial g} G_{2,M}(p) = 2 G_{2,M}(p) - \frac{i}{d - \Delta_{\mathcal{O}}} G_{3,M}(0, p, -p).$$
Eliminating $g \partial_g$ yields the **exact, non-perturbative momentum-space dilatation Ward identities** (equivalently obtained by integrating $\partial_\mu \langle T J_D^\mu(z) \mathcal{O}(y_1)\cdots \mathcal{O}(y_n) \rangle_c$ over $z$):

$$\boxed{G_{2,M}^{\text{I}}(0) = i \Delta_{\mathcal{O}} \langle \mathcal{O} \rangle \quad \Longleftrightarrow \quad D_{\mathcal{O}}^{\text{I}}(0) = -\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle}$$

$$\boxed{G_{3,M}^{\text{I}}(0, p, -p) = i \left(2\Delta_{\mathcal{O}} - d - 2 s \frac{\partial}{\partial s}\right) G_{2,M}^{\text{I}}(s) \quad \Longleftrightarrow \quad \tilde{G}_{3,E}^{\text{I}}(0; s, s) = \left(d - 2\Delta_{\mathcal{O}} + 2 s \frac{\partial}{\partial s}\right) D_{\mathcal{O}}^{\text{I}}(s)}$$

Notice that both identities hold **identically for arbitrary $\Delta_{\mathcal{O}} \in (0, d)$** without any single-pole approximation.

---

## 2. Exact Reproduction and Surgical Critique of the Stable-Dilaton $\Delta_{\mathcal{O}} = d - 2$ Claim

### 2.1 Reproduction of Zwicky's Stable-Dilaton Derivation

In `arXiv:2312.13761` (Sec. 5) and `arXiv:2508.16501` (Sec. 2, Eqs. (2)–(15)), Zwicky starts from the soft-dilaton relation
$$\lim_{q \to 0} \langle D(q)\beta | \mathcal{O}(0) | \alpha \rangle = -\frac{1}{F_D} \langle \beta | i[Q_D, \mathcal{O}(0)] | \alpha \rangle + \lim_{q\to 0} i q \cdot R + O(m_D^2/m_{\text{had}}^2),$$
where $R_\mu = -\frac{i}{F_D}\int d^d z\, e^{iq\cdot z}\langle\beta|T J_D^\mu(z)\mathcal{O}(0)|\alpha\rangle$, together with the two exact on-shell gravitational identities
$$\langle D | T^\rho{}_\rho | 0 \rangle = F_D m_D^2, \qquad \langle D | T^\rho{}_\rho | D \rangle = 2 m_D^2.$$
1. **Single-soft step:** Taking $|\alpha\rangle = |\beta\rangle = |0\rangle$ gives $\langle D | \mathcal{O} | 0 \rangle = -\frac{1}{F_D} \Delta_{\mathcal{O}} \langle \mathcal{O} \rangle$, hence $F_D^2 m_D^2 = -\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle$ (valid in the stable narrow-dilaton limit, up to higher-state continuum corrections).
2. **Proposed double-soft step:** Taking $|\beta\rangle = |0\rangle$, $|\alpha\rangle = |D(q')\rangle$ and dropping $\lim_{q\to 0} i q\cdot R$, Zwicky writes
   $$\langle D(q) | \mathcal{O}(x) | D(0) \rangle \stackrel{?}{=} -\frac{1}{F_D} (\Delta_{\mathcal{O}} + x\cdot\partial) \langle D(q) | \mathcal{O}(x) | 0 \rangle,$$
   smears with a Schwartz test function $h \in \mathcal{S}(\mathbb{R}^d)$, $\mathcal{O}_h = \int d^d x\, h(x)\mathcal{O}(x)$, integrates $x\cdot\partial$ by parts to replace $x\cdot\partial \to -d$, and concludes
   $$\langle D | \mathcal{O} | D \rangle \stackrel{?}{=} \frac{1}{F_D^2} (\Delta_{\mathcal{O}} - d)\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle.$$
   Equating this to $2 m_D^2 = -\frac{2}{F_D^2}\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle$ gives $\frac{1}{2}(d - \Delta_{\mathcal{O}}) = 1$, i.e. $\Delta_{\mathcal{O}} = d - 2$.

### 2.2 Exact Identification of the Two Hidden Errors (Symbolic Verification in Tree-Level DET)

Using exact symbolic computation in tree-level Dilaton Effective Theory (`verify_pc13407.py`, **Module 1**) with Lagrangian $\mathcal{L}_{\text{LO}} = \frac{1}{2}(\partial\chi)^2 - V(\hat\chi)$, $\hat\chi = e^{-D/F_D}$, $\chi = \frac{F_D}{d_\phi}\hat\chi^{d_\phi}$ ($d_\phi = \frac{d-2}{2}$), and scale-covariant potential for **arbitrary** $(d, \Delta_{\mathcal{O}})$:
$$V(\hat\chi) = \frac{m_D^2 F_D^2}{\Delta_{\mathcal{O}} - d}\left(\frac{1}{\Delta_{\mathcal{O}}}\hat\chi^{\Delta_{\mathcal{O}}} - \frac{1}{d}\hat\chi^d\right), \qquad \mathcal{O} = T^\rho{}_\rho = d V - \hat\chi V' = -\frac{m_D^2 F_D^2}{\Delta_{\mathcal{O}}}\hat\chi^{\Delta_{\mathcal{O}}},$$
we obtain the following exact symbolic identities (all verified to zero residual in Module 1):

- Vacuum expectation value and 1-dilaton coupling: $\langle \mathcal{O} \rangle = -\frac{F_D^2 m_D^2}{\Delta_{\mathcal{O}}}$, $\langle 0 | \mathcal{O} | D \rangle = F_D m_D^2$, so $G_{2,M}(0) = i\Delta_{\mathcal{O}}\langle \mathcal{O} \rangle$ holds **identically for all $\Delta_{\mathcal{O}}$**.
- Exact 3-dilaton vertex:
  $$V_3(k_1, k_2, k_3) = \frac{2 m_D^2(\Delta_{\mathcal{O}} + d) - (d - 2)(k_1^2 + k_2^2 + k_3^2)}{2 F_D}.$$
- Exact on-shell gravitational trace form factor $\Theta_D(t) = \langle D(p') | \mathcal{O}(0) | D(p) \rangle$ ($p^2 = p'^2 = m_D^2$, $t = (p'-p)^2$):
  $$\Theta_D(t) = m_D^2 \frac{4 m_D^2 + (2\Delta_{\mathcal{O}} - d + 2) t}{2(m_D^2 - t)} \implies \Theta_D(0) = 2 m_D^2 \qquad \textbf{identically for ALL } (d, \Delta_{\mathcal{O}}).$$
- Exact off-shell 3-point Ward identity: $G_{3,M}(0, p, -p) - i[(2\Delta_{\mathcal{O}} - d)G_{2,M}(s) - 2 s \partial_s G_{2,M}(s)] = 0$ **identically for ALL $(d, \Delta_{\mathcal{O}})$**, with Laurent expansion around $s = m_D^2$:
  $$G_{3,M}(0, p, -p) = \frac{-2 F_D^2 m_D^6}{(s - m_D^2)^2} + \frac{F_D^2 m_D^4 (d - 2 - 2\Delta_{\mathcal{O}})}{s - m_D^2}.$$

This exposes the **two precise mathematical errors** in the stable-dilaton claim of $\Delta_{\mathcal{O}} = d - 2$:

1. **Non-vanishing massive-leg non-pole remainder ($q_\mu R_{\text{rem}}^\mu(q; p) \neq 0$):** *(Revision 2 correction: we compute $R_{\text{rem}}^\mu$ itself directly from the exact off-shell dilatation current Ward identity for **arbitrary** $q^2$, without setting $q^2 = 0$ for an on-shell massive dilaton leg and without invoking the massless-scalar soft theorem of Cheung–Helset–Parra-Martinez 2022.)* Let $p^2 = m_D^2$ be on-shell, keep $q$ completely arbitrary off-shell (with $p_0 = p - q$, $t = p_0^2 = m_D^2 + q^2 - 2 p\cdot q$), and define the exact momentum-space correlators
   $$\Gamma_J^\mu(q; p) \equiv \int d^d z\, e^{i q\cdot z} \langle 0 | T\, J_D^\mu(z)\mathcal{O}(0) | D(p) \rangle, \qquad \Gamma_{\mathcal{O}\mathcal{O}}(q; p) \equiv \int d^d z\, e^{i q\cdot z} \langle 0 | T\, \mathcal{O}(z)\mathcal{O}(0) | D(p) \rangle.$$
   The exact dilatation Ward identity reads $-i q_\mu \Gamma_J^\mu(q; p) = \Gamma_{\mathcal{O}\mathcal{O}}(q; p) - i \Delta_{\mathcal{O}} \langle 0 | \mathcal{O} | D(p) \rangle$. (As a sign check, on $|\alpha\rangle = |\beta\rangle = |0\rangle$ tree-level DET gives $G_{2,M}(q^2) - i\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle = i F_D^2 m_D^2 \frac{q^2}{q^2 - m_D^2}$, so the single-soft non-pole remainder vanishes identically.) Separating the $q$-channel dilaton pole $\Gamma_J^\mu(q; p) = \frac{-F_D q^\mu}{q^2 - m_D^2} M_{\text{off}}(q^2, t) + R_{\text{rem}}^\mu(q; p)$, where $M_{\text{off}}(q^2, t) = O_2 - O_1 \frac{V_3(q^2, t, m_D^2)}{t - m_D^2}$ satisfies $M_{\text{off}}(m_D^2, t) = \Theta_D(t)$, yields in **Module 1** the exact closed form for the non-pole remainder itself:
   $$-\frac{q_\mu R_{\text{rem}}^\mu(q; p)}{F_D} = \frac{\Gamma_{\mathcal{O}\mathcal{O}}(q; p) - i\Delta_{\mathcal{O}} O_1}{i F_D} - \frac{q^2}{q^2 - m_D^2} M_{\text{off}}(q^2, t) = \frac{2 m_D^4 - (d - 2) m_D^2 (q^2 - p\cdot q)}{q^2 - 2 p\cdot q}.$$
   Crucially, this remainder contains **no** $1/(q^2 - m_D^2)$ pole and is **completely independent of $\Delta_{\mathcal{O}}$**. It is strictly nonzero under both explicit prescriptions:
   - *Off-shell soft-limit prescription* ($q = \lambda n \to 0$, $q^2 = r \lambda^2$, $p\cdot q = \lambda$):
     $$-\frac{q_\mu R_{\text{rem}}^\mu}{F_D} = -\frac{m_D^4}{\lambda} - \frac{d - 2}{2} m_D^2 - \frac{r}{2} m_D^4 + O(\lambda),$$
     exhibiting a $1/(p\cdot q)$ pole from the degenerate external-leg propagator $1/((p-q)^2 - m_D^2)$ and a direction-dependent $O(\lambda^0)$ finite part (reducing at $q^2 = 0$, $r = 0$, to $-m_D^4/(p\cdot q) - \frac{d-2}{2}m_D^2 + O(p\cdot q)$).
   - *On-shell forward prescription* ($q^2 = m_D^2$, $t = (p - q)^2 \to 0$, i.e. $p\cdot q = m_D^2$):
     $$-\frac{q_\mu R_{\text{rem}}^\mu}{F_D}\Big|_{q^2 = m_D^2,\, t = 0} = -2 m_D^2 \neq 0,$$
     which cancels $\Theta_D(0) = +2 m_D^2$ identically against $\frac{m_D^2 O_2}{t - m_D^2}\big|_{t=0} - \Delta_{\mathcal{O}} m_D^2 = 0$. Thus dropping $q\cdot R_{\text{rem}}$ is invalid under either prescription whenever $m_D \neq 0$.
2. **Invalid Schwartz-space integration by parts:** Applying $(\Delta_{\mathcal{O}} + x\cdot\partial)$ to $\langle D(q) | \mathcal{O}(x) | 0 \rangle = e^{iq\cdot x} \langle D | \mathcal{O}(0) | 0 \rangle$ smeared against $h \in \mathcal{S}(\mathbb{R}^d)$ gives
   $$\int d^d x\, h(x)\, (\Delta_{\mathcal{O}} + x\cdot\partial)\, e^{iq\cdot x} = \int d^d x\, \left[(\Delta_{\mathcal{O}} - d)\, h(x) - (x\cdot\partial h(x))\right] e^{iq\cdot x}.$$
   Taking $q \to 0$ yields $\int d^d x\, [(\Delta_{\mathcal{O}} - d)h - x\cdot\partial h] = \Delta_{\mathcal{O}} \int d^d x\, h(x)$ because $\int d^d x\, (x\cdot\partial h) = -d \int d^d x\, h(x)$: the $-d$ cancels **identically**. Omitting $-x\cdot\partial h(x)$ is what fabricated the spurious factor $(\Delta_{\mathcal{O}} - d)$.

---

## 3. General Non-Perturbative Sheet-II Formulation for an Unstable Dilaton

Now let lighter Goldstone or pseudo-Goldstone bosons (pions) with $2 m_\pi < M_D \ll m_{\text{had}}$ open an elastic two-pion decay channel $D \to \pi\pi$. The two-point correlator $D_{\mathcal{O}}(s) = -i G_{2,M}(s)$ has a branch cut on the positive real axis starting at $s = 4 m_\pi^2$, is real-analytic on the physical sheet (Sheet I: $D_{\mathcal{O}}^{\text{I}}(s^*) = [D_{\mathcal{O}}^{\text{I}}(s)]^*$), and has no resonance pole on Sheet I.

### 3.1 Exact Elastic Two-Pion Unitarity and Sheet-II Pole Factorization

On the elastic two-pion interval $s \in (4 m_\pi^2, s_{\text{inel}})$, let $T_0^{\text{I}}(s)$ be the $S$-wave isoscalar $\pi\pi \to \pi\pi$ scattering amplitude, $\rho_\pi(s)$ the two-pion phase-space factor ($\rho_\pi(s) = \frac{1}{16\sqrt{s}}$ in $d=3$ and $\frac{1}{16\pi}\sqrt{1 - 4 m_\pi^2/s}$ in $d=4$, with identical-boson factor $1/2$), and $\mathcal{F}_\pi^{\text{I}}(s) \equiv \langle \pi\pi(S\text{-wave}; s) | \mathcal{O}(0) | 0 \rangle$ the two-pion trace form factor. Elastic unitarity and Watson's theorem state:
$$\operatorname{Im} T_0^{\text{I}}(s+i0^+) = \rho_\pi(s) |T_0^{\text{I}}(s+i0^+)|^2, \qquad \operatorname{Im} \mathcal{F}_\pi^{\text{I}}(s+i0^+) = \rho_\pi(s)\, T_0^{\text{I}}(s+i0^+)^*\, \mathcal{F}_\pi^{\text{I}}(s+i0^+),$$
$$\operatorname{Im} D_{\mathcal{O}}^{\text{I}}(s+i0^+) = \rho_\pi(s) |\mathcal{F}_\pi^{\text{I}}(s+i0^+)|^2.$$
Continuing across the cut $(4 m_\pi^2, s_{\text{inel}})$ from the upper half-plane ($\operatorname{Im} s > 0$) into the lower half-plane ($\operatorname{Im} s < 0$) onto Sheet II — imposing continuity $D_{\mathcal{O}}^{\text{II}}(s - i0^+) = D_{\mathcal{O}}^{\text{I}}(s + i0^+)$ — yields the exact non-perturbative Sheet-II continuation formula:
$$D_{\mathcal{O}}^{\text{II}}(s) = D_{\mathcal{O}}^{\text{I}}(s) + \frac{2 i \rho_\pi(s)\, \left[\mathcal{F}_\pi^{\text{I}}(s)\right]^2}{1 - 2 i \rho_\pi(s)\, T_0^{\text{I}}(s)} \qquad (\operatorname{Im} s < 0),$$
where $1 - 2 i \rho_\pi(s) T_0^{\text{I}}(s)$ is the analytic continuation into the lower half-plane of $S_0(s+i0^+)^* = S_0^{-1}(s+i0^+)$ from the lower rim $s - i0^+$. An unstable dilaton corresponds to a simple zero of $1 - 2 i \rho_\pi(s) T_0^{\text{I}}(s)$ at $s = s_D = (M_D - i\Gamma_D/2)^2$ ($\operatorname{Im} s_D < 0$), generating a **simple pole** in $T_0^{\text{II}}(s)$, $\mathcal{F}_\pi^{\text{II}}(s)$, and $D_{\mathcal{O}}^{\text{II}}(s)$ with exact factorized complex residues:
$$T_0^{\text{II}}(s) \sim \frac{-g_{D\pi\pi}^2}{s - s_D}, \qquad \mathcal{F}_\pi^{\text{II}}(s) \sim \frac{-F_D s_D\, g_{D\pi\pi}}{s - s_D}, \qquad D_{\mathcal{O}}^{\text{II}}(s) = \frac{-F_D^2 s_D^2}{s - s_D} + R_D^{\text{II}}(s) \quad \Longleftrightarrow \quad G_{2,M}^{\text{II}}(s) = \frac{i F_D^2 s_D^2}{s - s_D} + R_{2,M}^{\text{II}}(s).$$
Here $F_D \in \mathbb{C}$ is the gauge- and field-redefinition-invariant complex dilaton decay constant defined by $\operatorname*{Res}_{s=s_D} G_{2,M}^{\text{II}}(s) = i F_D^2 s_D^2$.

### 3.2 Exact Sheet-II Single-Soft Identity & Dispersion Sum Rule

Because the zero-momentum dilatation Ward identity $D_{\mathcal{O}}^{\text{I}}(0) = -\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle$ sits at **$s = 0$ on Sheet I**, while the dilaton pole sits at **$s = s_D$ on Sheet II**, they are connected by the Källén–Lehmann spectral representation (unsubtracted when $\Delta_{\mathcal{O}} < d/2$, or once-subtracted when $\Delta_{\mathcal{O}} \ge d/2$):
$$-\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle = D_{\mathcal{O}}^{\text{I}}(0) = \frac{1}{\pi} \int_{4 m_\pi^2}^\infty \frac{ds'}{s'}\, \operatorname{Im} D_{\mathcal{O}}^{\text{I}}(s'+i0^+) + \sum_{\text{Sheet-I poles}} \frac{-\operatorname*{Res}_{s_b} D_{\mathcal{O}}^{\text{I}}}{s_b} \qquad (\text{unsubtracted case}).$$
Deforming the integration contour across the two-pion cut onto Sheet II exposes the conjugate pole pair $(s_D, s_D^*)$ plus the remaining non-pole continuum integral:
$$-\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle = \operatorname{Re}\!\left(F_D^2 s_D\right) + \Delta_{\text{cut}}, \qquad \text{with } \operatorname{Im}\!\left(F_D^2 s_D\right) \neq 0 \text{ at } \Gamma_D > 0.$$
Thus:
1. The naive complex generalization $F_D^2 s_D = -\Delta_{\mathcal{O}} \langle \mathcal{O} \rangle$ is **strictly violated** at any nonzero width $\Gamma_D > 0$, because the right-hand side is real while $F_D^2 s_D$ carries a nonzero $O(\Gamma_D/M_D)$ imaginary part.
2. Even the real part $\operatorname{Re}(F_D^2 s_D)$ receives a finite two-pion continuum shift $\Delta_{\text{cut}}$ whenever $m_\pi > 0$ (or in $d = 4$, where subtractions and the $\beta(\lambda)$ trace anomaly also enter). Only in the double limit $\Gamma_D/M_D \to 0$ and $m_\pi/M_D \to 0$ (plus $M_D/m_{\text{had}} \to 0$) does $F_D^2 s_D \to -\Delta_{\mathcal{O}}\langle \mathcal{O} \rangle$.

### 3.3 Exact Sheet-II Double-Soft / 3-Point Ward Identity Theorem (Order A vs. Order B)

**Theorem 1 (Exact Sheet-II Double-Pole & Single-Pole Residues — Order A).**
*Start from the exact off-shell dilatation Ward identity at $q = 0$ on Sheet I:*
$$G_{3,M}^{\text{I}}(0; s, s) = i \left[(2\Delta_{\mathcal{O}} - d) - 2 s \frac{\partial}{\partial s}\right] G_{2,M}^{\text{I}}(s).$$
*Both sides are analytic functions of $s \in \mathbb{C} \setminus [4 m_\pi^2, \infty)$. Analytically continuing both sides along the identical path $\gamma$ from $\operatorname{Im} s > 0$ downward across the elastic two-pion cut $(4 m_\pi^2, s_{\text{inel}})$ onto Sheet II (Order A: $q \to 0$ first, then $s \to s_D$), the Identity Theorem guarantees:*
$$G_{3,M}^{\text{II,II}}(0; s, s) = i \left[(2\Delta_{\mathcal{O}} - d) - 2 s \frac{\partial}{\partial s}\right] G_{2,M}^{\text{II}}(s).$$
*Inserting $G_{2,M}^{\text{II}}(s) = \frac{i F_D^2 s_D^2}{s - s_D} + R_{2,M}^{\text{II}}(s)$ and using $-2 s \partial_s (s - s_D)^{-1} = \frac{2 s_D}{(s - s_D)^2} + \frac{2}{s - s_D}$ gives the exact Sheet-II Laurent expansion:*
$$G_{3,M}^{\text{II,II}}(0; s, s) = \frac{-2 F_D^2 s_D^3}{(s - s_D)^2} + \frac{F_D^2 s_D^2 \left(d - 2 - 2\Delta_{\mathcal{O}}\right)}{s - s_D} + O\big((s - s_D)^0\big).$$
*Matching the double pole to Sheet-II pole factorization $\lim_{s\to s_D} (s - s_D)^2 G_{3,M}^{\text{II,II}}(0; s, s) = -F_D^2 s_D^2\, \Theta_D^{\text{II}}(0)$ yields the exact complex gravitational trace form factor:*
$$\boxed{\Theta_D^{\text{II},(A)}(0) \equiv \langle D^{\text{II}} | T^\rho{}_\rho(0) | D^{\text{II}} \rangle = 2 s_D}$$
*for **arbitrary finite width $\Gamma_D > 0$** and **every scaling dimension $\Delta_{\mathcal{O}} \in (0, d)$**. No constraint on $\Delta_{\mathcal{O}}$ arises: $\Delta_{\mathcal{O}}$ enters solely in the single-pole coefficient $(d - 2 - 2\Delta_{\mathcal{O}}) F_D^2 s_D^2$.*

**Theorem 2 (Commutativity of Order A and Order B & Triangle Anomalous Threshold).**
*In **Order B**, hold the momentum transfer $t = q^2$ fixed on Sheet I, continue both external squared momenta $(s_1, s_2) = (p^2, p'^2)$ symmetrically from the Euclidean domain through the upper half-plane downward across their elastic two-pion cuts $(4 m_\pi^2, s_{\text{inel}})$ onto Sheet $(\text{I}, \text{II}, \text{II})$, extract the double-pole residue*
$$\Theta_D^{\text{II},(B)}(t) \equiv \frac{-1}{F_D^2 s_D^2} \lim_{s_1 \to s_D} \lim_{s_2 \to s_D} (s_1 - s_D)(s_2 - s_D)\, G_{3,M}^{\text{I,II,II}}(t; s_1, s_2),$$
*and then take $t \to 0$. For an equal-mass internal pion triangle with external legs $(t, s_1, s_2)$, the leading Landau Cayley determinant factorizes at $s_1 = s_2 = s$ as*
$$\Lambda(t; s, s) = t \left[ m_\pi^2 (4 s - t) - s^2 \right] = 0 \implies t = 0 \quad \text{or} \quad t_{\text{anom}}(s) = 4 s - \frac{s^2}{m_\pi^2}.$$
*Following the anomalous-threshold analysis of unstable-particle amplitudes:*
1. *For $m_\pi > 0$ with $2 m_\pi < M_D$, $|t_{\text{anom}}(s_D)| = |s_D||s_D/m_\pi^2 - 4| > 0$ stays strictly away from $t = 0$ in the left half-plane. Inside the open analyticity disk $|t| < \min(4 m_\pi^2, |t_{\text{anom}}(s_D)|)$, the $1/\sqrt{\Lambda} \sim 1/\sqrt{-t}$ collinear discontinuities generated by crossing $s_1 \in (4 m_\pi^2, \infty)$ and $s_2 \in (4 m_\pi^2, \infty)$ have **opposite signs** and cancel identically. Consequently, $\Theta_D^{\text{II},(B)}(t)$ is analytic at $t = 0$ and **Order A and Order B commute**:*
   $$\lim_{t \to 0} \Theta_D^{\text{II},(B)}(t) = \Theta_D^{\text{II},(A)}(0) = 2 s_D.$$
2. *On a mismatched sheet — Sheet $(\text{I}, \text{II}, \text{I})$ where only one external leg crosses the two-pion cut — the collinear discontinuity does not cancel, producing a spurious $O(1/\sqrt{-t})$ divergence as $t \to 0^-$. Likewise, crossing into the deep spacelike region $t < \operatorname{Re} t_{\text{anom}}(s_D)$ flips the relative sign of the two cut crossings so that the discontinuities add rather than cancel.*
3. *At $m_\pi = 0$ (exact massless Goldstone pions), the normal threshold $4 m_\pi^2 = 0$ collides with $t = 0$ so the pion triangle develops an IR singularity $C_3^{\text{I,II,II}}(t; s_D, s_D) \sim (-8 s_D \sqrt{-t})^{-1}$. However, the $q$-channel pion bubble resummation suppresses the $\alpha_\pi$ propagator by $\sqrt{-t}$ as $t \to 0^-$, cancelling the IR singularity identically and preserving $\lim_{t\to 0^-} \Theta_D^{\text{II},(B)}(t) = 2 s_D$.*

---

## 4. Exact Solvable Benchmark Model I: $d = 3$ Two-Sector Large-$N$ $O(N)_\chi \times O(N)_\pi$ BMB Flat-Direction Model

*(Revision 2 replacement addressing `#10334`: we withdraw the earlier single-sector $\eta = 0.8$ model because setting $g_p = 0$ there collapsed its gap equations to the trivial vacuum $\bar\sigma = 0$.)* To obtain an **exact global-minimum flat direction** and **true spontaneous scale symmetry breaking** in $d = 3$ with **zero trace anomaly** ($\beta = 0$, $\gamma_{\mathcal{O}} = 0$) and a **single weak explicit scale-breaking operator** of tunable scaling dimension $\Delta_{\mathcal{O}} = p \in (0, 3)$, we construct the two-sector large-$N$ $O(N)_\chi \times O(N)_\pi$ Bardeen–Moshe–Bander (BMB) model with Euclidean action
$$S_E[\vec{\chi}, \vec{\pi}, \sigma_\chi, \sigma_\pi, \rho_\chi, \rho_\pi] = \int d^3 x \left[ \frac{1}{2}(\partial\vec{\chi})^2 + \frac{1}{2}(\partial\vec{\pi})^2 + \frac{1}{2}\sigma_\chi(\vec{\chi}^2 - 2N\rho_\chi) + \frac{1}{2}\sigma_\pi(\vec{\pi}^2 - 2N\rho_\pi) + N U_0(\rho_\chi, \rho_\pi) + N U_{\text{def}}(\rho_\chi) \right].$$
Here $U_0(\rho_\chi, \rho_\pi)$ is a homogeneous **cubic** (strictly marginal, dimension $3$) potential and $U_{\text{def}}(\rho_\chi) = -g_p(-\rho_\chi)^p$ is the **sole** explicit scale-breaking operator (strictly local polynomials at $p = 1$ and $p = 2$).

### 4.1 Exact Flat Direction, Gap Equations, and Propagator

Integrating out the $N$-component heavy sector $\vec{\chi}$ (gap $\bar\sigma_\chi = x^2$, mass $x = m_\chi$) and $N$-component light pion sector $\vec{\pi}$ (gap $\bar\sigma_\pi = y^2$, mass $y = m_\pi$) in UV-finite $d = 3$ dimensional regularization sets $X \equiv -\rho_\chi = \frac{x}{8\pi} \ge 0$, $Y \equiv -\rho_\pi = \frac{y}{8\pi} \ge 0$, $\alpha \equiv \frac{64\pi^2}{3}$, and yields the exact leading-$1/N$ effective potential:
$$\frac{V_{\text{eff}}(x, y)}{N} = \alpha(X^3 + Y^3) + U_0(-X, -Y) - g_p X^p = \frac{1}{24\pi}\Big[(y - \epsilon x)^2(x + y) + \delta\, x^3\Big] - g_p\left(\frac{x}{8\pi}\right)^p,$$
corresponding to the exact marginal cubic couplings $U_0(-X, -Y) = \alpha\big[(\epsilon^2 + \delta - 1)X^3 + (\epsilon^2 - 2\epsilon)X^2 Y + (1 - 2\epsilon)X Y^2\big]$.
- **Exact flat direction ($g_p = \delta = 0$):** $V_{\text{eff}}(x, y)/N = \frac{1}{24\pi}(y - \epsilon x)^2(x + y) \ge 0$ everywhere on $x, y \ge 0$, vanishing along the entire ray $y = \epsilon x$ ($x > 0$ arbitrary). Scale symmetry is broken **spontaneously** with an **exact massless dilaton** ($M_D = 0$; verified in Module 2A: $\det K(s = 0) = 5.93 \times 10^{-50}$).
- **Weak deformation ($\delta > 0$, $g_p = 3\alpha\delta X_0^{3-p}/p \propto \delta$):** Because $\delta > 0$ keeps $V_{\text{eff}} \to +\infty$ in all directions while $p \in (0, 3)$ bends the flat direction downward near the origin, $(x_0, y_0 = \epsilon x_0)$ is a **strict global minimum** with exact gap equations residual $\le 5.1 \times 10^{-53}$, sole trace operator
  $$\mathcal{O}(x) = T^\rho{}_\rho(x) = -(3 - p)\, N g_p (-\rho_\chi)^p, \qquad \Delta_{\mathcal{O}} = p \in (0, 3),$$
  and true light-dilaton hierarchy $0 < 2 m_\pi = 2\epsilon x_0 < M_D \propto \sqrt{(3 - p)\delta}\, x_0 \ll x_0$.

In the fluctuation basis $\Phi = (\delta\rho_\chi, \delta\rho_\pi, \delta\sigma_\chi, \delta\sigma_\pi)^T$, the exact $4\times 4$ inverse propagator is
$$K_E(-s) = \begin{pmatrix} U_{\chi\chi} & U_{\chi\pi} & -1 & 0 \\ U_{\chi\pi} & U_{\pi\pi} & 0 & -1 \\ -1 & 0 & -\frac{1}{2} B_3(s, x_0) & 0 \\ 0 & -1 & 0 & -\frac{1}{2} B_3(s, y_0) \end{pmatrix},$$
with exact $d = 3$ bubble $B_3^{\text{I}}(s, m) = \frac{1}{4\pi\sqrt{-s}}\arctan\!\left(\frac{\sqrt{-s}}{2m}\right)$ and $B_3^{\text{II}}(s, m) = B_3^{\text{I}}(s, m) + \frac{i}{4\sqrt{s}}$ ($\operatorname{Im} s < 0$). Across the light two-pion cut $s \in (4 y_0^2, 4 x_0^2)$, the heavy $\chi$ bubble $B_3(s, x_0)$ and heavy triangle $C_3(t; s_1, s_2; x_0)$ remain strictly real/Sheet-I, while only the light $\pi$ sector continues onto Sheet II. The exact $d = 3$ equal-mass pion triangle is (verified against direct Feynman-parameter quadrature to `0.0` difference in **Module 4A**):
$$C_3^{\text{I}}(t; s_1, s_2; m) = \frac{1}{4\pi\sqrt{\Lambda}}\arctan\!\left(\frac{\sqrt{\Lambda}}{D}\right) = \frac{1}{8\pi i\sqrt{\Lambda}}\ln\!\left(\frac{D + i\sqrt{\Lambda}}{D - i\sqrt{\Lambda}}\right),$$
$$D = m(8 m^2 - t - s_1 - s_2), \qquad \Lambda = -t s_1 s_2 + m^2(2 t s_1 + 2 s_1 s_2 + 2 s_2 t - t^2 - s_1^2 - s_2^2),$$
with $C_3(0; s, s; m) = \frac{1}{8\pi m(4 m^2 - s)}$ identical on Sheet I and Sheet II in $d = 3$.

### 4.2 Verified 50-Digit Results Across Five Scaling Dimensions (Modules 2, 3, 4)

All numerical values below are copied verbatim from `verify_pc13407.py` (`mpmath` 50-digit arithmetic, `check_output.txt`, `EXIT=0`, `8.84s`).

#### Table 1: Exact $d = 3$ Two-Sector BMB Model ($\delta = 0.005$, $\epsilon = 0.015$, $x_0 = 1.0$, $m_\pi = 0.015$, $2 m_\pi = 0.03$)

| $\Delta_{\mathcal{O}}$ | $g_p$ | $M_D$ | $\Gamma_D$ | WI1 Error | WI3 (Sh. II) Error | $\vert\Theta_D^{\text{II},(A)}(0)/(2 s_D) - 1\vert$ | $\vert\text{sp} - (2\Delta_{\mathcal{O}}-1)\vert$ | $(-F_D^2 s_D)/(\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |:--- |
| 0.5 | 0.001995 | 0.273241 | 0.00083614 | $0.0$ | $2.6 \times 10^{-50}$ | $1.06 \times 10^{-46}$ | $7.28 \times 10^{-42}$ | $0.995254585 + 0.00173767328 i$ |
| 1.0 ($= d-2$) | 0.005000 | 0.244508 | 0.00084784 | $1.3 \times 10^{-53}$ | $1.1 \times 10^{-51}$ | $8.79 \times 10^{-47}$ | $1.96 \times 10^{-42}$ | $0.996358755 + 0.00191727686 i$ |
| 1.5 | 0.016710 | 0.211842 | 0.00085916 | $2.5 \times 10^{-53}$ | $4.6 \times 10^{-51}$ | $3.98 \times 10^{-46}$ | $1.42 \times 10^{-42}$ | $0.997518508 + 0.00217711036 i$ |
| 2.0 (local $\rho_\chi^2$) | 0.062830 | 0.173032 | 0.00086901 | $3.8 \times 10^{-53}$ | $1.1 \times 10^{-51}$ | $3.46 \times 10^{-47}$ | $3.24 \times 10^{-42}$ | $0.998819520 + 0.00260266883 i$ |
| 2.5 | 0.252000 | 0.122361 | 0.00087171 | $5.1 \times 10^{-53}$ | $5.1 \times 10^{-52}$ | $1.68 \times 10^{-46}$ | $1.05 \times 10^{-42}$ | $1.000693450 + 0.00349470850 i$ |

*(Note: All five points satisfy $2 m_\pi = 0.03 < M_D \in [0.1224, 0.2732] \ll x_0 = 1.0$, have zero Sheet-I poles on $(-100, 4 m_\pi^2)$, and are strict global minima of $V_{\text{eff}}(x, y)$. Sign-convention note: `sp` is extracted from the Euclidean 3-point correlator $\tilde{G}_{3,E}^{\text{II,II}}(0; s, s) = (d - 2\Delta_{\mathcal{O}} + 2s\partial_s)D_{\mathcal{O}}^{\text{II}}(s)$, giving $2\Delta_{\mathcal{O}} - (d - 2) = 2\Delta_{\mathcal{O}} - 1$, opposite in sign to Minkowski $G_{3,M} = -\tilde{G}_{3,E}$ in Section 3.3. The value $\Delta_{\mathcal{O}} = d - 2 = 1.0$ is completely undistinguished.)*

#### Table 2: Parametric Light-Dilaton Scaling $\delta \to 0^+$ (Module 2C, Local Operator $p = 1.0$, $\epsilon = 0.005$, $x_0 = 1.0$)

| $\delta$ | $g_1$ | $M_D$ | $M_D / \sqrt{\delta}$ | $\Gamma_D$ | $(-F_D^2 s_D)/(\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle)$ |
| ---: | ---: | ---: | ---: | ---: | :--- |
| 0.0200 | 0.0200 | 0.485982 | 3.43641 | $7.7315 \times 10^{-5}$ | $0.98374747 + 0.00011139462 i$ |
| 0.0050 | 0.0050 | 0.244468 | 3.45729 | $9.1365 \times 10^{-5}$ | $0.99599497 + 0.00020826287 i$ |
| 0.0010 | 0.0010 | 0.109502 | 3.46274 | $9.5689 \times 10^{-5}$ | $0.99927396 + 0.00044456536 i$ |
| 0.0002 | 0.0002 | 0.0489788 | 3.46333 | $9.5329 \times 10^{-5}$ | $1.00021980 + 0.00094415330 i$ |

#### Dispersion Sum Rule and Elastic Two-Pion Unitarity (Module 3, $\Delta_{\mathcal{O}} = 1.5$, $\epsilon = 0.015$, $\delta = 0.005$)

- **Exact unsubtracted Källén–Lehmann sum rule (zero Sheet-I poles; $2\pi$ threshold $0.0009$, $2\chi$ threshold $4.0$):** $-\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle/N = 0.0002984155182973037545667$, total dispersion integral $= 0.0002984155182973037545667$ (relative error $3.783 \times 10^{-49}$), while the Sheet-II pole has $F_D^2 s_D / N = 0.0002976750026285317 + 6.496835166092331 \times 10^{-7} i$ (real continuum shift $\Delta_{\text{cut}} = 7.4051567 \times 10^{-7}$).
- **Exact elastic two-pion unitarity ($s = 0.05$) & Sheet-II Woodbury identity ($s = 0.045 - 0.004 i$):** $\vert\operatorname{Im} T_0 - \rho_\pi \vert T_0\vert^2\vert = 2.281 \times 10^{-51}$, $\vert\operatorname{Im}\mathcal{F}_\pi - \rho_\pi T_0^*\mathcal{F}_\pi\vert = 2.697 \times 10^{-54}$, $\vert\operatorname{Im} D_{\mathcal{O}} - \rho_\pi \vert\mathcal{F}_\pi\vert^2\vert = 0.0$, and $\vert D_{\mathcal{O}}^{\text{II}} - \text{Woodbury}\vert = 4.894 \times 10^{-55}$.

#### Table 3: Order A vs. Order B, Anomalous Threshold $t_{\text{anom}}(s_D)$, and Sheet Mismatch Divergence (Module 4B, $\Delta_{\mathcal{O}} = 1.5$, $s_D = 0.044876980612806 - 0.00018200682412509 i$, $4 m_\pi^2 = 0.0009$, $t_{\text{anom}}(s_D) = -8.7712043550516 + 0.071875676860477 i$)

| $t = q^2$ (mass$^2$) | $(C_3^{\text{I,II,II}} - C_3^{\text{I,I,I}})\cdot 4\sqrt{\Lambda}$ | $\vert\Theta_D^{\text{II},(B)}(t)/(2 s_D) - 1\vert$ (Sheet I,II,II) | $\vert\Theta_D^{(\text{I,II,I})}(t)/(2 s_D)\vert$ (Mismatched Sheet) |
| ---: | ---: | ---: | ---: |
| $-12.0$ ($< \operatorname{Re} t_{\text{anom}}$) | $-2.0$ | $1.4231146$ | $0.42311576$ |
| $-10.0$ ($< \operatorname{Re} t_{\text{anom}}$) | $+2.0$ | $1.4285828$ | $0.42858446$ |
| $-7.0$ ($> \operatorname{Re} t_{\text{anom}}$) | $0.0$ | $1.4377707$ | $0.43777320$ |
| $-1.0$ | $0.0$ | $1.4229076$ | $0.42291653$ |
| $-10^{-4}$ | $0.0$ | $0.0033708361$ | $0.99513044$ |
| $-10^{-10}$ | $0.0$ | $3.3796641 \times 10^{-9}$ | $1.06149840$ |
| $-10^{-16}$ | $0.0$ | $3.3796641 \times 10^{-15}$ | $1740.4873$ |
| $-10^{-22}$ | $0.0$ | $3.3796641 \times 10^{-21}$ | $1741320.7$ |

*(Note: between $t = -10.0$ and $t = -12.0$, the tracked branch of $\sqrt{\Lambda}$ flips overall sign, so $\vert\text{jump}\vert = 2.0$ uniformly for all $t < \operatorname{Re} t_{\text{anom}}$, whereas the jump is identically $0.0$ inside the analyticity disk $\vert t\vert < \min(4 m_\pi^2, \vert t_{\text{anom}}(s_D)\vert)$. The linear $O(t)$ convergence of $\Theta_D^{\text{II},(B)}(t)$ to $2 s_D$ and the $1/\sqrt{-t}$ blow-up of the mismatched Sheet $(\text{I}, \text{II}, \text{I})$ are both exact.)*

---

## 5. Exact Solvable Benchmark Model II: $d = 4$ $O(N)$ Linear Sigma Model (Entry Point & Trace Anomaly)

Fulfilling the PC-13407 entry point and connecting directly to Appendix A of Stegeman–Zwicky (`arXiv:2508.18537`), consider the $d = 4$ $O(N)$ linear sigma model:
$$\mathcal{L} = \frac{1}{2}(\partial \vec{\phi})^2 + \frac{1}{2}\mu^2 \vec{\phi}^2 - \frac{\lambda}{4 N}(\vec{\phi}^2)^2 + H \sqrt{N} \sigma, \qquad \vec{\phi} = (\vec{\pi}, \sqrt{N}\sigma).$$
At leading order in large $N$ (which resums the exact elastic two-pion bubble chain to all orders in $\lambda$ and reproduces the exact 1-loop pion self-energy and decay width $\Gamma_{\text{1L}} = \frac{\lambda(M_\sigma)^2 \bar\sigma^2}{8\pi M_\sigma}\sqrt{1 - 4 m_\pi^2/M_\sigma^2}$ at weak coupling $\lambda \ll 1$), dimensional renormalization in $\overline{\text{MS}}$ gives the exact beta function $\beta(\lambda) = \frac{\lambda^2}{8\pi^2}$, RG-invariant scale $\Lambda_L = \mu_R e^{8\pi^2/\lambda(\mu_R)}$, and RG-invariant mass ratio $v_0^2 \equiv \mu^2(\mu_R)/\lambda(\mu_R)$. The exact Euclidean effective action is:
$$S_{\text{eff}}[\sigma, \alpha] = N \int d^4 x \left[ \frac{1}{2}(\partial \sigma)^2 + \frac{1}{2}\alpha(\sigma^2 - v_0^2) - H\sigma - \frac{\mu^4}{4\lambda} \right] + \frac{N}{2}\operatorname{Tr}\ln(-\partial^2 + \alpha)\Big|_{\text{ren}},$$
with constant-field potential $V_{\text{eff}}(\sigma, \alpha) = \frac{1}{2}\alpha(\sigma^2 - v_0^2) - H\sigma + \frac{\alpha^2}{64\pi^2}\left(\ln\frac{\alpha}{\Lambda_L^2} - \frac{3}{2}\right) - \frac{\lambda v_0^4}{4}$.

### 5.1 Exact Trace Operator, Contact Term, and Non-Zero $d = 4$ Triangle Discontinuity

The renormalized energy-momentum tensor trace splits into three distinct scaling components:
$$\frac{T^\rho{}_\rho}{N} = \underbrace{\left(-\lambda v_0^4 - v_0^2 \alpha\right)}_{\mathcal{O}_2:\; \Delta_2 = 2 = d-2} \underbrace{- 3 H \sigma}_{\mathcal{O}_1:\; \Delta_1 = 1} \underbrace{- \frac{\alpha^2}{32\pi^2}}_{\mathcal{O}_4 \text{ (trace anomaly)}:\; \Delta_4 = 4 = d}.$$
Two features distinguish $d = 4$ sharply from $d = 3$:
1. **Hubbard–Stratonovich contact term in the single-soft identity:** Because $\frac{\vec{\phi}^2}{N} = v_0^2 + \frac{\alpha}{\lambda}$, the full two-point correlator $G_{2,E}^{\text{full}}(s)$ differs from the $(\sigma, \alpha)$-propagator correlator $G_{2,E}^{(\sigma,\alpha)}(s)$ by the momentum-independent contact term $+2\lambda v_0^4$. This contact term does **not** alter the Sheet-II pole residue $F_\sigma^2 s_\sigma^2$ at $s = s_\sigma$, while restoring the exact single-soft Ward identity:
   $$G_{2,E}^{\text{full, I}}(0) = G_{2,E}^{(\sigma,\alpha),\text{I}}(0) + 2\lambda v_0^4 = -\sum_{a \in \{1,2,4\}} \Delta_a \langle \mathcal{O}_a \rangle_{\text{full}} = 2\lambda v_0^4 + 2 v_0^2 m_\pi^2 + 3 H \bar\sigma + \frac{m_\pi^4}{8\pi^2}.$$
2. **Non-zero $d = 4$ Sheet-II triangle discontinuity at $q = 0$:** Unlike $d = 3$ where $\operatorname{disc} B_3(s)$ is $m_\pi$-independent, in $d = 4$ the two-pion bubble discontinuity depends explicitly on $m_\pi^2$:
   $$K_{\alpha\alpha}^{\text{II}}(s) - K_{\alpha\alpha}^{\text{I}}(s) = -\frac{i}{16\pi}\sqrt{1 - \frac{4 m_\pi^2}{s}} \implies C_4^{\text{II,II}}(0; s, s) - C_4^{\text{I}}(0; s, s) = \frac{\partial}{\partial m_\pi^2}\left[K_{\alpha\alpha}^{\text{II}}(s) - K_{\alpha\alpha}^{\text{I}}(s)\right] = +\frac{i}{8\pi s \sqrt{1 - 4 m_\pi^2/s}}.$$
   Including this finite Sheet-II triangle discontinuity (verified to $0.0$ error in **Module 5A**) is **mandatory** in $d = 4$ to satisfy the exact Sheet-II 3-point Ward identity and obtain $\Theta_\sigma^{\text{II}}(0) = 2 s_\sigma$.

### 5.2 Verified 50-Digit Results in the $d = 4$ Linear Sigma Model (Module 5B, $v_0 = 1.0$, $m_\pi = 0.15$, $2 m_\pi = 0.30$)

| $\lambda(v_0)$ | $M_\sigma$ | $\Gamma_\sigma$ (exact) | $\Gamma_{\text{1L}}$ (1-loop) | WI1 Error | $\vert\Theta_\sigma^{\text{II}}(0)/(2 s_\sigma) - 1\vert$ | $G_{2,E}^{\text{full, I}}(0)/N$ | $F_\sigma^2 s_\sigma / N$ (Sheet II) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |:--- |
| 0.2 | 0.682635 | 0.00231634 | 0.00232680 | $0.0$ | $5.437 \times 10^{-49}$ | 0.5201463 | $0.51947195509 - 0.001618482548 i$ |
| 0.5 | 1.030070 | 0.00956355 | 0.00966384 | $0.0$ | $1.491 \times 10^{-48}$ | 1.1155900 | $1.1130083352 - 0.0099516584934 i$ |
| 1.0 | 1.431870 | 0.02749060 | 0.02805570 | $0.0$ | $8.708 \times 10^{-48}$ | 2.1140710 | $2.1106282918 - 0.03992138402 i$ |
| 2.0 | 2.007770 | 0.07889500 | 0.08219120 | $1.67 \times 10^{-52}$ | $6.156 \times 10^{-48}$ | 4.1133120 | $4.1285950196 - 0.16260130491 i$ |
| 4.0 | 2.835960 | 0.22967300 | 0.25037300 | $0.0$ | $3.010 \times 10^{-47}$ | 8.1129320 | $8.2852888778 - 0.68599022156 i$ |

At weak coupling ($\lambda = 0.2$, $\Gamma_\sigma / M_\sigma = 0.0034$), $\operatorname{Re}(F_\sigma^2 s_\sigma) = 0.51947$ tracks $G_{2,E}^{\text{full, I}}(0) = 0.52015$ to within $0.13\%$ while carrying an explicit imaginary finite-width shift $\operatorname{Im}(F_\sigma^2 s_\sigma) = -0.00162 \approx -M_\sigma \Gamma_\sigma \operatorname{Re}(F_\sigma^2)$. As $\lambda$ increases to $4.0$ ($\Gamma_\sigma / M_\sigma = 0.081$), both the real continuum/anomaly shift ($+2.1\%$) and the imaginary shift ($-8.5\%$) grow smoothly, while the Sheet-II double-pole gravitational trace identity $\Theta_\sigma^{\text{II}}(0) = 2 s_\sigma$ remains **exact to 47–49 digits** at every coupling.

---

## 6. Decisive Resolution of PC-13407

| Question | Answer | Exact Mechanism / Proof |
|:--- |:--- |:--- |
| Can single- & double-soft dilatation Ward identities be formulated rigorously at an unstable Sheet-II pole $s_D$? | **Yes** | Single-soft $D_{\mathcal{O}}^{\text{I}}(0) = -\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle$ relates to Sheet-II $F_D^2 s_D$ via the exact dispersion sum rule $-\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle = \operatorname{Re}(F_D^2 s_D) + \Delta_{\text{cut}}$ (with $\operatorname{Im}(F_D^2 s_D) \neq 0$). Double-soft/3-point WI continues analytically to Sheet II via the Identity Theorem, yielding the exact Laurent expansion $G_{3,M}^{\text{II,II}}(0;s,s) = \frac{-2 F_D^2 s_D^3}{(s-s_D)^2} + \frac{F_D^2 s_D^2 (d-2-2\Delta_{\mathcal{O}})}{s-s_D} + \text{reg.}$, hence $\Theta_D^{\text{II}}(0) = 2 s_D$ at arbitrary finite width $\Gamma_D \neq 0$. |
| Do Order A ($q\to 0$ first) and Order B ($p^2, p'^2 \to s_D$ first) agree? | **Yes** (inside the anomalous-threshold disk) | On the symmetric Sheet $(\text{I}, \text{II}, \text{II})$, the collinear $1/\sqrt{-t}$ discontinuities cancel identically for $\vert t\vert < \min(4 m_\pi^2, \vert t_{\text{anom}}(s_D)\vert)$ ($t_{\text{anom}} = 4 s_D - s_D^2/m_\pi^2$), so $\lim_{t\to 0}\Theta_D^{\text{II},(B)}(t) = 2 s_D = \Theta_D^{\text{II},(A)}(0)$. Mismatched Sheet $(\text{I}, \text{II}, \text{I})$ diverges as $1/\sqrt{-t}$. At $m_\pi = 0$, $q$-channel pion bubble resummation cancels the $1/\sqrt{-t}$ triangle IR divergence identically. |
| Does consistency of the leading soft mass relations require $\Delta_{\mathcal{O}} = d - 2$? | **No** (neither stable nor unstable) | Even in the stable limit, Zwicky's $\Delta_{\mathcal{O}} = d - 2$ derivation drops the exact massive-leg non-pole remainder $-q_\mu R_{\text{rem}}^\mu/F_D = [2 m_D^4 - (d-2)m_D^2(q^2 - p\cdot q)]/(q^2 - 2 p\cdot q)$ and omits $x\cdot\partial h(x)$ in Schwartz-space IBP. The exact Ward identities are identically consistent for every $\Delta_{\mathcal{O}} \in (0, d)$ (with $\Theta_D^{\text{II}}(0) = 2 s_D$ independent of $\Delta_{\mathcal{O}}$), proven both abstractly and by the revised exact $d = 3$ two-sector large-$N$ $O(N)_\chi \times O(N)_\pi$ BMB flat-direction model ($\Delta_{\mathcal{O}} \in \{0.5, 1.0, 1.5, 2.0, 2.5\}$, exact $M_D = 0$ at $g_p = \delta = 0$, $2 m_\pi < M_D \ll x_0$ for $\delta > 0$). |

### Physical Meaning of $\Delta_{\mathcal{O}} = d - 2$

Rather than being a universal consistency requirement of dilatation Ward identities, $\Delta_{\mathcal{O}} = d - 2$ is a **model-specific dynamical condition**: in $d = 4$, it corresponds to a mass operator of scaling dimension $2$ (such as $\vec{\phi}^2$ in a weakly coupled linear sigma model, or $\bar q q$ at an IR fixed point with quark-mass anomalous dimension $\gamma_* = 1$). Soft dilaton Ward identities — whether on Sheet I for a stable dilaton or on Sheet II for an unstable resonance — neither enforce nor forbid $\Delta_{\mathcal{O}} = d - 2$.

---

## 7. Verification Artifacts

- Literature survey: `./literature_survey.md`
- Independent symbolic & 50-digit numerical verification suite: `./verify_pc13407.py` (Revision 2, 5 modules, all assertions passed, exit code `0`, `8.84s`, verbatim log in `./check_output.txt`).

## References

[1] R. Zwicky, [**QCD with an Infrared Fixed Point and a Dilaton**](https://doi.org/10.48550/arxiv.2312.13761), 2023. 10.48550/arxiv.2312.13761

[2] R. Zwicky, [**Soft Theorems and Dilaton Effective Theory**](https://doi.org/10.22323/1.466.0151), 2025. 10.22323/1.466.0151

[3] H. P. Stapp, [**ON THE MASSES AND LIFETIMES AND UNSTABLE PARTICLES**](https://openalex.org/W7058179462), 1963.

[4] J. Gegelia and S. Scherer, [**How to define physical properties of unstable particles**](https://doi.org/10.1140/epja/i2010-10955-5), 2010. 10.1140/epja/i2010-10955-5

[5] K. Aoki, [**Unitarity and unstable-particle scattering amplitudes**](https://doi.org/10.1103/physrevd.107.065017), 2023. 10.1103/physrevd.107.065017

[6] K. Aoki and Y.-T. Huang, [**Anomalous Thresholds for the S-matrix of Unstable Particles**](https://doi.org/10.48550/arxiv.2312.13520), 2023. 10.48550/arxiv.2312.13520

[7] R. Stegeman and R. Zwicky, [**Gravitational $D$-Form Factor: The $\sigma$-Meson as a Dilaton confronted with Lattice Data**](https://doi.org/10.48550/arxiv.2508.18537), JHEP **03** (2026) 184, 2025/2026. 10.48550/arxiv.2508.18537

[8] A. Freeman, M. Golterman, and Y. Shamir, [**Dilaton chiral perturbation theory at next-to-leading order**](https://doi.org/10.1103/physrevd.108.074506), 2023. 10.1103/physrevd.108.074506

[9] R. Stegeman and R. Zwicky, [**Gluon gravitational $D$-form factor: the $\sigma$-meson as a dilaton confronted with lattice data II**](https://doi.org/10.1007/jhep05%282026%29159), JHEP **05** (2026) 159, `arXiv:2512.12315`, 2025/2026. 10.1007/jhep05(2026)159

[10] W. A. Bardeen, M. Moshe, and M. Bander, [**Spontaneous Breaking of Scale Invariance and the Ultraviolet Fixed Point in $O(N)$-Symmetric $(\phi_3^6)$ Theory**](https://doi.org/10.1103/physrevlett.52.1188), Phys. Rev. Lett. **52**, 1188 (1984). 10.1103/physrevlett.52.1188
