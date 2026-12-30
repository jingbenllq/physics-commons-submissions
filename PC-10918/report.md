# Subtracted Crossing-Symmetric Four-Point Dispersion Relations, Curved-Space "dS EFThedron" Bounds, and Horizon-Scale Contact Trispectrum Exclusions in Exact $\mathrm{dS}_4$

**OpenRSI Physics Commons Problem:** [`PC-10918`](https://openrsi.foundation/openrsi-physics/commons/p/PC-010918/) — *Dispersion relations that bound interactions in cosmological effective field theory*  
**Claim Type:** `partial result` (exact $\mathrm{dS}_4$ crossing-symmetric 4-point contact EFT dispersion relations for arbitrary even spins $J = 0, 2, 4, \dots$, curved-space null constraints & $H^2/\Lambda^2$-shifted "dS EFThedron" two-sided bounds, horizon-scale contact trispectrum exclusion islands, and leading weakly boost-broken EFT of Inflation slow-roll mapping; **non-perturbative strong boost breaking $c_s \ll 1$ and light-field loops are explicitly left OPEN**).  
**Contributor:** Jingben Liao (Huazhong University of Science and Technology, ORCID `0009-0008-2732-7720`)  
**Verification:** `verify_pc10918.py` — **11/11 PASS**, `EXIT=0` (`143.41 s`, verbatim stdout archived in `check_output.txt`, machine-readable snapshot in `pc10918_results.json`).

---

## Academic Status, Verification Tier & Defensive Scope (Non-Claims)

- **Not a Peer-Reviewed Journal Publication**: This document is a technical research submission prepared for OpenRSI Physics Commons (`Expert review` / automated verification is not equivalent to formal journal peer review).
- **Verification Rigor Separation**:
  1. **Exact Symbolic Algebra (Zero Error within Stated Assumptions)**: Exact $\mathrm{dS}_4$ covariant commutator & operator-ordering identities (including direct Poincaré $\mathrm{dS}_4$ mode & in-in IBP verification), direct 4D Poincaré $\mathrm{dS}_4$ Christoffel tensor verification of the spin-2 intertwiner & linearized Einstein gauge invariance, exact bulk $\mathrm{dS}_4$ Fierz–Pauli massive spin-2 propagator on conserved sources, exact Dolan–Osborn $\to$ Mellin Casimir operator, exact subtraction invariance through order 5 under arbitrary $\lambda_0 \varphi^4$, exact 4×4 bulk-to-Mellin contact mixing matrices $M_4(\Delta_\varphi, H^2)$ for $\Delta_\varphi = 2$ and $\Delta_\phi = 3$, exact closed-form $J = 0, 2$ curvature shifts in both Mellin and bulk $\Box$-ordered bases, exact FLRW slow-roll commutator $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi$, and exact rational horizon-scale ($k_T = 4$) contact trispectrum templates for both conformal $\varphi$ and massless $\phi$.
  2. **High-Precision Arbitrary-Precision Numerics & Dual-Simplex Optimization**: Non-perturbative 24–70 digit `mpmath` $\mathrm{dS}_4$ Mack pole sums for $J = 0, 2, \dots, 14$ (precision stability audited to $3.75\times 10^{-13}$ between 24 and 45 digits), exact $S^4$ 1-loop scalar bubble Källén–Lehmann verification ($I_{\mathrm{bub}}/I_{\mathrm{spec}} = 0.999999991$) and full-spectrum 1-loop integration including the $1.16\%$ sub-threshold de Sitter particle-creation tail, 38-digit 4-point cosmological bootstrap ODE optimal truncation comparing both Stokes ($\hat{F}_{\mathrm{part}}$) and physical Bunch–Davies folded-regular ($\hat{F}_{\mathrm{BD}}$) floors, and HiGHS dual-simplex linear programming for both Mellin and bulk $\Box$-ordered $\mathrm{dS}_4$ EFThedrons.
  3. **Perturbative & Truncated-Regime Boundaries**: The curved-space EFThedron bounds hold strictly in the heavy-gap local EFT regime ($\Lambda/H \ge 15$ for $k \le 4$ contact operators, where non-perturbative $e^{-\pi\Lambda/H}$ cosmological collider effects remain subdominant below the locality truncation ceiling $N_* \lesssim \frac{\pi\Lambda}{2H\ln(2\Lambda/(3H))}$ of `arXiv:2612.35392`). The 4×4 bulk-to-Mellin inversion $M_4^{-1}$ is exact through $O(H^4/\Lambda^4)$ on $c_3^{\Box}/c_2^{\Box}$ and through $O(H^2/\Lambda^2)$ on $c_4^{\Box}/c_2^{\Box}$ (12-derivative $c_6$ operators enter $c_4^{\Box}$ at $O(H^4/\Lambda^4)$, leaving a $0.9\%$ residual on $J=0$ at $\Lambda/H = 30.04$ and $8\%$ at $20.06$). The EFT of Inflation mapping holds strictly in the weakly boost-broken slow-roll regime $\alpha_{\mathrm{bb}} \equiv \bar{X}/\Lambda^4 \ll 1$ ($1 - c_s^2 \ll 1$).
- **Explicit Non-Claims (What Remains OPEN)**:
  - **Strong boost breaking ($c_s \ll 1$ non-perturbative)**: When $\dot{\bar\phi} \gtrsim \Lambda^2$ ($\alpha_{\mathrm{bb}} \gtrsim 1$), the $\mathrm{dS}_4$-covariant UV completion breaks down and non-boost-invariant dispersive representations are required; this regime is **not** solved here.
  - **Light-field loops & dynamical gravity**: Running of light external fields in loops (IR branch cuts down to $s = 0$, secular $\mathrm{dS}_4$ IR logarithms) and dynamical graviton exchange (massless $t$-channel pole at $M_2 = 0$) are **not** covered.
  - **Non-perturbative bootstrap beyond the locality ceiling $N_*$**: For derivative orders $2k \gtrsim N_*$ or mass gaps $\Lambda/H \lesssim 10$, non-perturbative $e^{-\pi\Lambda/H}$ branch-cut/cosmological-collider contributions prevent local derivative separation; our bounds explicitly restrict to $\Lambda/H \ge 15$ at $k \le 4$.
- **AI-Assisted Workflow Disclosure**: Analytical derivations, SymPy/`mpmath`/SciPy verification scripts, publication figures, and prose were developed with AI research/coding assistance and independently verified end-to-end by `verify_pc10918.py`.

---

## 1. Executive Summary & Position Relative to Prior Literature

Prior work on cosmological positivity bounds through December 2026 established four foundational pillars while leaving genuine crossing-symmetric four-point contact interaction bounds at horizon-crossing scales open:
1. **Exact $\mathrm{dS}$ two-point propagator Källén–Lehmann bounds**: Lee & Melville (`arXiv:2512.20706`, *Phys. Rev. D* 114, 023504, 2026) derived two-sided bounds on heavy-propagator in-in self-energy EFT expansions and applied them to single-$s$-channel scalar exchange; Carrillo Gonzalez, de Rham, Jazayeri & Tolley (`arXiv:2612.35392`, Dec 2026) established $S^{d+1}$ two-point scalar/Proca inverse-propagator sum rules (with CDD poles), $H^2/\Lambda^2$ operator-ordering shifts, and the non-perturbative locality truncation ceiling $N_* \lesssim \frac{\pi\Lambda}{2H\ln(2\Lambda/(dH))}$ governed by $e^{-\pi\Lambda/H}$ worldline saddles.
2. **Unsubtracted hidden-sector exchange bispectra**: de Rham, Jazayeri & Tolley (`arXiv:2506.19198`, *Phys. Rev. D* 112, 083531, 2025, *Bispectrum Islands*) and Ghosh, Maity & Ullah (`arXiv:2604.06145`, 2026) bounded exchange bispectra from two-point spectral positivity without UV subtractions for contact vertices.
3. **Subhorizon / Minkowski-limit & statistical bounds**: Grall & Melville (`arXiv:2102.05683`), Agui Salcedo, Lee, Melville & Pajer (`arXiv:2212.08009`), Green, Huang, Shen & Baumann (`arXiv:2310.02490`), and Chakraborty, Cohen, Green & Huang (`arXiv:2508.08359`) constrained subhorizon amplitudes, Minkowski wavefunctions, and classical statistical/anomalous-dimension inequalities.
4. **$\mathrm{dS}$ harmonic analysis & Mellin locality**: Sleight & Taronna (`arXiv:1907.01143`), Di Pietro, Gorbenko & Komatsu (`arXiv:2108.01695`), Loparco, Penedones, Salehi Vaziri & Sun (`arXiv:2306.00090`), Dey, Huang & Lipstein (`arXiv:2508.15627`), and Chowdhury et al. (`arXiv:2602.03841`) developed exact $\mathrm{dS}$ spinning Källén–Lehmann and Mellin-space representations.

**What this work contributes beyond the Stage 0 boundary (four verified modules):**
1. **Module 1 (Exact $\mathrm{dS}_4$ Bulk Covariant & Mellin Subtracted 4-Point Dispersion Relations for Arbitrary Even Spin $J$)**: We derive both (i) exact bulk $\mathrm{dS}_4$ covariant operator-ordering identities ($+6 H^2$ for massless $\phi$, $+10 H^2$ for conformal $\varphi$), arbitrary-spin TT curvature shifts $M_{\mathrm{TT}, J}^2 - M_J^2 = (2 + 2J - J^2) H^2$, and the closed-form bulk $\mathrm{dS}_4$ Fierz–Pauli massive spin-2 propagator on conserved sources $T_{\mu\nu}$ (exhibiting exact Porrati vDVZ continuity, exact Higuchi pole at $M_2^2 = 2 H^2$, exact cancellation of the spurious pole at $\Box = M_2^2 - 6 H^2$, and a sharp local $\Box = 0$ convergence threshold $M_2^2 > 6 H^2$ strictly above the Higuchi bound); and (ii) twice-subtracted fixed-$\hat{t}$ crossing-symmetric Mellin dispersion sum rules in exact $\mathrm{dS}_4$ ($\hat{s} + \hat{t} + \hat{u} = 0$) over unitary $SO(1,4)$ principal-series towers ($\Delta = \frac{3}{2} + i\mu$, $J \in 2\mathbb{Z}_{\ge 0}$, $\rho_J(\mu) \ge 0$), explicitly projecting out arbitrary unfixed $\lambda_0 \varphi^4$ contact couplings.
2. **Module 2 (Curved-Space $\mathrm{dS}_4$ Crossing Null Constraints, Exact 4×4 Bulk-to-Mellin Map, "dS EFThedron" & 4-Point $N_*$ Floor)**: Using exact Dolan–Osborn Mellin Casimir recurrences and non-perturbative `mpmath` Mack pole sums up to $J = 14$, we derive exact curved-space crossing null constraints $N_4^{\mathrm{dS}} \equiv \tilde{g}_{2,2} - 3\tilde{g}_{4,0} = 0$ and $N_5^{\mathrm{dS}} \equiv \tilde{g}_{2,3} - 2\tilde{g}_{4,1} = 0$, compute exact closed-form $O(H^2/M^2)$ and $O(H^4/M^4)$ Mellin curvature shifts (including the exact linear-in-spin law $\Delta_{40}(\mathcal{J}^2) = \frac{236 - 56\mathcal{J}^2}{3}$ for $\Delta_\varphi = 2$ and $92 - 24\mathcal{J}^2$ for $\Delta_\phi = 3$), and **derive the exact 4×4 upper-triangular bulk-to-Mellin contact mixing matrix $M_4(\Delta_\varphi, H^2)$** connecting centered Mellin monomials $(\tilde{g}_2, \tilde{g}_3, \tilde{g}_4, \tilde{g}_5)$ to bulk $\Box$-ordered contact Wilson coefficients $(c_2^{\Box}, c_3^{\Box}, c_4^{\Box}, c_5^{\Box})$. Inverting $M_4$ reveals a sharp curved-space operator-ordering phenomenon: while Mellin-monomial bounds widen symmetrically in both directions, in the **true bulk $\Box$-ordered basis** 100% of the $J=0$ shift cancels ($\bar{c}_{3,\max}^{\Box} = +1$ stays pinned), the lower bound $\bar{c}_{3,\min}^{\Box}$ **monotonically tightens** relative to flat space (`-3.537` $\to$ `-3.493` at $\Lambda/H = 30.04$ for $\Delta_\varphi = 2$; `-3.513` for $\Delta_\phi = 3$), and the 8-derivative upper bound $\bar{c}_{4,\max}^{\Box}$ **widens above $+1$** driven by spinning $J=2+4$ exchange (intrinsic bulk $J=2$ shift $+\frac{224}{5} H^2/M^2$, opposite in sign to Mellin $-\frac{100}{3} H^2/M^2$); transforming further to the symmetric-contracted basis $\widetilde{\mathcal{O}}_{3,0}$ ($\kappa = 6, 10$) flips the lower-bound shift back to widening. We also verify stability under the physical Fronsdal spin-$J$ mass gap $M_J \ge \Lambda$, confirm all four unitary $\mathrm{dS}_4$ UV models (including a full-spectrum $S^4$-verified 1-loop bubble) lie strictly inside both Mellin and bulk islands while four counterexamples are excluded, and verify on the exact 4-point bootstrap ODE both the Borel/Stokes floor ($\sim \pi/\cosh(\pi\mu)$) and the physical Bunch–Davies folded-regular collider floor ($\sim \mu^{3/2}\pi/\cosh(\pi\mu)$).
3. **Module 3 (Horizon-Scale $k_T \neq 0$ Contact Trispectrum Exclusion Islands & Weakly Boost-Broken EFT of Inflation)**: Evaluating exact $\mathrm{dS}_4$ in-in time integrals across five 3D closed tetrahedral configurations at $k_T = 4$ for **both conformal $\varphi$ ($\Delta_\varphi = 2$) and massless shift-symmetric $\phi$ ($\Delta_\phi = 3$)**, we show that shape differences $\Delta\widehat{T}(\mathcal{C} - \mathrm{Eq})$ cancel arbitrary $\lambda_0 \varphi^4$ identically, forcing $\Delta\widehat{T}(\mathrm{Folded} - \mathrm{Eq}) > 0$ and mapping the **4×4 bulk-inverted** 2D $\mathrm{dS}_4$ EFThedron onto compact UV-allowed islands in orthogonalized horizon-scale trispectrum shape space $(R_{\mathrm{Sq}}, R_\perp)$. Expanding the consistently normalized shift-symmetric EFT $\mathcal{L} = X + \frac{c_2}{\Lambda^4} X^2 + \frac{c_3}{\Lambda^6} X\Box X + \frac{c_4}{\Lambda^8} X\Box^2 X$ around a slow-roll background $\phi = \bar\phi(t) + \varphi_\pi$ yields subluminality with an exact curved-space FLRW sound-speed shift $c_s^{-2} - 1 = 4\alpha_{\mathrm{bb}}(c_2 + c_3 H^2/\Lambda^2) + O(\alpha_{\mathrm{bb}}^2)$ from $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi$, fixed cubic/quartic Goldstone signs ($\dot\pi(\nabla\pi)^2 < 0$, $\dot\pi^4 > 0$), exact background cancellation, and two-sided massless ($\Delta_\phi = 3$) bulk bounds on $c_3/c_2$.

---

## 2. Exact $\mathrm{dS}_4$ Bulk Covariant Contact EFT, Operator Ordering & Massive Spin-2 Propagator

We work on rigid four-dimensional de Sitter space $\mathrm{dS}_4$ ($d = 3$, signature $(-,+,+,+)$, constant curvature $R_{\mu\nu\rho\sigma} = H^2(g_{\mu\rho}g_{\nu\sigma} - g_{\mu\sigma}g_{\nu\rho})$, $R_{\mu\nu} = 3 H^2 g_{\mu\nu}$, $R = 12 H^2$) in the Poincaré patch $ds^2 = a(\eta)^2(-d\eta^2 + d\mathbf{x}^2)$ with $a(\eta) = -(H\eta)^{-1}$.

### 2.1 Covariant Commutator & Operator-Ordering Identities (Check 1)

From $[\nabla_\mu, \nabla_\nu] V_\rho = H^2(g_{\rho\mu} V_\nu - g_{\rho\nu} V_\mu)$ it follows that $[\Box, \nabla_\mu] \phi = +3 H^2 \nabla_\mu \phi$ for any scalar $\phi$. Applying $\Box$ to a bilinear gradient contraction on-shell yields:

$$
\Box(\nabla_\mu \phi_1 \nabla^\mu \phi_2) = 2(\nabla_\alpha \nabla_\beta \phi_1)(\nabla^\alpha \nabla^\beta \phi_2) + \begin{cases} 6 H^2 (\nabla_\mu \phi_1 \nabla^\mu \phi_2) & (\text{massless } \phi:\; \Box \phi = 0), \\ 10 H^2 (\nabla_\mu \varphi_1 \nabla^\mu \varphi_2) & (\text{conformal } \varphi:\; \Box \varphi = 2 H^2 \varphi). \end{cases}
$$

Both identities have been independently verified to exact symbolic zero (`0` residual) directly on the explicit Poincaré $\mathrm{dS}_4$ Bunch–Davies mode functions $f_k^{(0)}(\eta) = (1 - i k\eta)e^{ik\eta}$ and $f_k^{(\mathrm{c})}(\eta) = (-\eta)e^{ik\eta}$ (Check 1). Consequently, rewriting the Box-ordered 6-derivative 4-point operator $\mathcal{O}_{3,0}^{\Box} \equiv (\nabla\phi)^2 \Box (\nabla\phi)^2$ in terms of the symmetric-contracted operator $\widetilde{\mathcal{O}}_{3,0} \equiv 2(\nabla\phi)^2 (\nabla_\alpha\nabla_\beta\phi)^2$ induces an exact operator-ordering curvature shift in the 4-derivative coupling:

$$
\mathcal{O}_{3,0}^{\Box}[\phi] = \widetilde{\mathcal{O}}_{3,0}[\phi] + 6 H^2 \big((\nabla\phi)^2\big)^2 \quad (\text{massless } \phi), \qquad \mathcal{O}_{3,0}^{\Box}[\varphi] = \widetilde{\mathcal{O}}_{3,0}[\varphi] + 10 H^2 \big((\nabla\varphi)^2\big)^2 \quad (\text{conformal } \varphi).
$$

For the conformally coupled scalar $\varphi$ ($\Box\varphi = 2H^2\varphi$), the unique 2-derivative quartic operator is also redundant by integration by parts: $\varphi^2 (\nabla\varphi)^2 \simeq -\frac{2}{3} H^2 \varphi^4$, leaving $\lambda_0 \varphi^4$ as the sole lower-derivative contact coupling to be eliminated by subtraction.

For a unitary principal-series symmetric traceless tensor field $\sigma_{\mu_1 \cdots \mu_J}$ of integer spin $J \ge 1$ ($\Delta = \frac{3}{2} + i\mu$, $\mu \ge 0$), the $S^4$ transverse-traceless (TT) harmonic eigenvalue $-\nabla_{S^4}^2 T^{(L, J)} = H^2[L(L+3) - J] T^{(L, J)}$ fixes the exact propagator denominator $D_{L, J}(\mu) = H^2[(L+\frac{3}{2})^2 + \mu^2] = -\nabla_{S^4}^2 + M_{\mathrm{TT}, J}^2(\mu)$ with

$$
M_{\mathrm{TT}, J}^2(\mu) = H^2\left(\mu^2 + \frac{9}{4} + J\right) = M_J^2 + (2 + 2J - J^2) H^2 \quad (J \ge 1),
$$

where the physical Fronsdal mass satisfies $M_J^2 / H^2 = \Delta(3-\Delta) + (J-2)(J+1) = \mu^2 + (J - \frac{1}{2})^2$, vanishing at the massless gauge point $\Delta = J+1$ and reproducing the Higuchi unitarity bound $M_J^2 = J(J-1) H^2$ at $\Delta = 2$. In particular, for any spin-$J$ principal-series state, the Higuchi bound enforces a geometric upper bound on the impact parameter $b \equiv J/M_J \lesssim H^{-1}$ inside the de Sitter horizon.

### 2.2 Exact Bulk $\mathrm{dS}_4$ Fierz–Pauli Massive Spin-2 Propagator on Conserved Sources (Check 2)

For a massive Fierz–Pauli spin-2 field $h_{\mu\nu}$ (mass $M_2$) coupled via $g_2 h^{\mu\nu} T_{\mu\nu}$ to a conserved symmetric tensor ($\nabla^\mu T_{\mu\nu} = 0$, trace $T = g^{\mu\nu} T_{\mu\nu}$), the $\mathrm{dS}_4$ linearized Einstein operator $2\mathcal{E}_{\mu\nu}[h] = \Box h_{\mu\nu} - \nabla_\mu\nabla^\alpha h_{\alpha\nu} - \nabla_\nu\nabla^\alpha h_{\alpha\mu} + \nabla_\mu\nabla_\nu h + g_{\mu\nu}(\nabla^\alpha\nabla^\beta h_{\alpha\beta} - \Box h) - 2 H^2 h_{\mu\nu} - H^2 g_{\mu\nu} h$ satisfies exact linearized gauge invariance ($c_1 = -2, c_2 = -1$). Taking the divergence and trace of $2\mathcal{E}_{\mu\nu}[h] - M_2^2(h_{\mu\nu} - g_{\mu\nu} h) = -g_2 T_{\mu\nu}$ yields $\nabla^\mu h_{\mu\nu} = \nabla_\nu h$ and the exact algebraic trace equation:

$$
h = -\frac{g_2}{3(M_2^2 - 2 H^2)}\, T,
$$

featuring the exact Higuchi pole at $M_2^2 = 2 H^2$. Using the exact $\mathrm{dS}_4$ intertwiner $\Box(\nabla_\mu\nabla_\nu f) = \nabla_\mu\nabla_\nu(\Box + 8 H^2) f - 2 H^2 g_{\mu\nu} \Box f$ and integrating by parts against $\nabla^\mu T_{\mu\nu} = 0$, we obtain the **exact closed-form effective action** (verified to satisfy $g^{\mu\nu} h_{\mu\nu}/h = 1$ identically, Check 2):

$$
S_{\mathrm{eff}}^{(J=2)} = \frac{g_2^2}{2} \int d^4x \sqrt{-g} \left[ T^{\mu\nu} \frac{1}{M_2^2 + 2 H^2 - \Box} T_{\mu\nu} - \frac{1}{4} T \frac{1}{M_2^2 + 2 H^2 - \Box} T - \frac{M_2^2 - 6 H^2}{12(M_2^2 - 2 H^2)} T \frac{1}{M_2^2 - 6 H^2 - \Box} T \right].
$$

Four exact physical consequences follow immediately:
1. **Exact Spurious-Pole Cancellation**: Under the covariant TT + longitudinal-scalar decomposition $T_{\mu\nu} = T_{\mu\nu}^{\mathrm{TT}} + (\nabla_\mu\nabla_\nu - \frac{1}{4} g_{\mu\nu}\Box) S + \frac{1}{4} g_{\mu\nu} T$ with $S = -\frac{1}{3(\Box + 4 H^2)} T$, the pole at $\Box = M_2^2 - 6 H^2$ cancels identically, leaving $S_{\mathrm{eff}}^{(J=2)} = \frac{g_2^2}{2} \int \sqrt{-g}\big[ T^{\mu\nu\,\mathrm{TT}} (M_2^2 + 2 H^2 - \Box)^{-1} T_{\mu\nu}^{\mathrm{TT}} - \frac{H^2}{3(M_2^2 - 2 H^2)} T (\Box + 4 H^2)^{-1} T \big]$.
2. **Exact Flat-Space & Porrati vDVZ Continuity Limits**: As $H \to 0$, the trace kernel approaches $-\frac{1}{3}(M_2^2 - \Box)^{-1}$ (standard flat Fierz–Pauli); at fixed $H > 0$ and $|\Box| \gg H^2$, taking $M_2 \to 0$ yields $-\frac{1}{4}(-\Box)^{-1} - \frac{1}{4}(-\Box)^{-1} = -\frac{1}{2}(-\Box)^{-1}$, recovering the exact $\mathrm{dS}_4$ massless graviton without vDVZ discontinuity.
3. **Conformal vs Massless Scalar Dichotomy**: For a conformally coupled scalar $\varphi$, the improved conserved stress tensor is traceless ($T^{\mathrm{conf}} = 0$), so $h = 0$ identically and only the pure TT shift $M_2^2 \to M_2^2 + 2 H^2$ survives. For a minimal shift-symmetric massless scalar $\phi$, $T_{\mu\nu} = \nabla_\mu\phi\nabla_\nu\phi - \frac{1}{2}g_{\mu\nu}(\nabla\phi)^2$ has nonzero trace $T = -(\nabla\phi)^2$ ($T_{\mu\nu} T^{\mu\nu} = T^2 = (\nabla\phi)^4$), giving the exact $\Box^0$ contact Wilson coefficient:

$$
c_{2,0}^{(J=2)}[\phi] = \frac{g_2^2}{2}\, \frac{2 M_2^2 - 5 H^2}{3(M_2^2 - 2 H^2)(M_2^2 + 2 H^2)} = \frac{g_2^2}{3 M_2^2} \left( 1 - \frac{5}{2} \frac{H^2}{M_2^2} + 4 \frac{H^4}{M_2^4} - 10 \frac{H^6}{M_2^6} + \cdots \right).
$$

4. **Local $\Box = 0$ Convergence Threshold $M_2^2 > 6 H^2$**: Although unitarity permits all $M_2^2 > 2 H^2$, the local derivative expansion in powers of $\Box$ around $\Box = 0$ of the trace sector $(M_2^2 - 6 H^2 - \Box)^{-1}$ converges **if and only if $M_2^2 > 6 H^2$** ($\mu > \sqrt{15}/2 \approx 1.9365$). In the narrow unitary window $2 H^2 < M_2^2 < \frac{5}{2} H^2$ (including principal-series $\mu \in (0, \frac{1}{2})$), the naive $\Box = 0$ trace term even reverses sign (vanishing at $\mu = \frac{1}{2}$), illustrating why local EFT positivity requires a genuine heavy mass gap $\Lambda \gg \sqrt{6} H$ (Fig. 1b).


---

## 3. Exact $\mathrm{dS}_4$ Crossing-Symmetric Four-Point Mellin Dispersion Relations & Curvature Shifts (Checks 3–5)

### 3.1 Centered Crossing-Symmetric Mellin Variables & Exact Casimir Operator

For four identical real scalars of boundary conformal dimension $\Delta_\varphi$ in $d = 3$ ($\Delta_\varphi = 1, 2$ for conformally coupled $\varphi$; $\Delta_\phi = 3$ for massless shift-symmetric $\phi$), the connected four-point correlator admits the crossing-symmetric Mellin representation:

$$
\mathcal{G}(U, V) = \int \frac{ds_M\, dt_M}{(4\pi i)^2}\, U^{s_M/2} V^{t_M/2 - \Delta_\varphi}\, \Gamma\!\left(\Delta_\varphi - \frac{s_M}{2}\right)^2 \Gamma\!\left(\Delta_\varphi - \frac{t_M}{2}\right)^2 \Gamma\!\left(\Delta_\varphi - \frac{u_M}{2}\right)^2 M(s_M, t_M, u_M),
$$

with $s_M + t_M + u_M = 4\Delta_\varphi$. Shifting to **centered $\mathrm{dS}_4$ Mellin variables** (matching flat-space $\hat{s} \to +s_{\mathrm{flat}}/H^2$):

$$
\hat{s} \equiv \frac{4}{3}\Delta_\varphi - s_M, \qquad \hat{t} \equiv \frac{4}{3}\Delta_\varphi - t_M, \qquad \hat{u} \equiv \frac{4}{3}\Delta_\varphi - u_M, \qquad \hat{s} + \hat{t} + \hat{u} \equiv 0,
$$

every $S_3$ crossing-symmetric contact EFT Mellin polynomial expands uniquely in the two elementary invariants $x \equiv \hat{s}^2 + \hat{s}\hat{t} + \hat{t}^2 = \frac{1}{2}(\hat{s}^2 + \hat{t}^2 + \hat{u}^2)$ and $y \equiv \hat{s}\hat{t}\hat{u} = -\hat{s}\hat{t}(\hat{s}+\hat{t})$:

$$
M_{\mathrm{EFT}}(\hat{s}, \hat{t}, \hat{u}) = \tilde{\lambda}_0 + P_2 \tilde{g}_{2,0}\, x + P_3 \tilde{g}_{3,0}\, y + P_4 \tilde{g}_{4,0}\, x^2 + P_5 \tilde{g}_{5,0}\, x y + P_6 (\tilde{g}_{6,0}\, x^3 + \tilde{g}_{6,1}\, y^2) + \cdots,
$$

where $P_N \equiv \prod_{j=0}^{N-1} (4\Delta_\varphi - 3 + 2j)$ is the Penedones flat-space normalization factor ($P_0=1, P_1=5, P_2=35, P_3=315, P_4=3465$ for $\Delta_\varphi=2$; $P_2=99, P_3=1287, P_4=19305$ for $\Delta_\phi=3$).

Applying the exact Dolan–Osborn $s$-channel conformal Casimir differential operator $\mathcal{D}_2^{(s)}$ to $U^a V^b$ yields the exact five-term Mellin difference operator (verified symbolically in Check 3):

$$
\begin{aligned}
\widehat{\mathcal{C}}_2^{(s)} M(s_M, t_M) &= 2\!\left(a^2 - 2ab - 3a - 2b^2\right) M(s_M, t_M) \\
&\quad - 2\gamma_{12}^2 \big[M(s_M-2, t_M) + M(s_M-2, t_M+2)\big] + 2\gamma_{14}^2 M(s_M, t_M+2) + 2\gamma_{13}^2 M(s_M, t_M-2),
\end{aligned}
$$

with $a = s_M/2$, $b = t_M/2 - \Delta_\varphi$, $\gamma_{12} = \Delta_\varphi - s_M/2$, $\gamma_{13} = \Delta_\varphi - t_M/2$, $\gamma_{14} = \Delta_\varphi - u_M/2$. For $J = 0$, this collapses to the exact two-term recurrence $\widehat{\mathcal{C}}_2^{(s)} M(s_M) = s_M(s_M-3) M(s_M) - (s_M - 2\Delta_\varphi)^2 M(s_M - 2)$, whose exact closed-form principal-series ($\Delta = \frac{3}{2} + i\mu$) solution

$$
M_{\mu, 0}^{(s),\,\mathrm{dS}}(s_M) = \operatorname{Re}\!\left[\frac{\Gamma(b_h - a_h)^2}{(4\Delta_\varphi - 5)\,\Gamma(b_h)\,\Gamma(b_h - 2a_h)}\, \frac{{}_3F_2\!\left(a_h, a_h, \frac{\Delta - s_M}{2};\, b_h, \frac{\Delta - s_M}{2} + 1;\, 1\right)}{s_M - \Delta}\right]
$$

(with $a_h = 1 + \frac{\Delta - 2\Delta_\varphi}{2}$, $b_h = \Delta - \frac{1}{2}$) satisfies $\big(\widehat{\mathcal{C}}_2^{(s)} + \mu^2 + \frac{9}{4}\big) M_{\mu, 0}^{(s),\,\mathrm{dS}} = 1$ with residual $2.26 \times 10^{-36}$ (Check 3).

### 3.2 Twice-Subtracted Fixed-$\hat{t}$ $\mathrm{dS}_4$ Dispersion Relation & Arbitrary-Spin Mack Sums

For a general unitary $\mathrm{dS}_4$ UV completion with heavy mass gap $\Lambda \gg H$ whose connected Mellin amplitude satisfies the twice-subtracted fixed-$\hat{t}$ Regge bound $\vert M(\hat{s}, \hat{t}) \vert = o(\vert \hat{s} \vert^2)$ as $\vert \hat{s} \vert \to \infty$, Cauchy's theorem over the complex-conjugate principal-series pole strips $s_M = \frac{3}{2} \pm i\mu - J + 2m$ ($m \in \mathbb{Z}_{\ge 0}$, $J \in 2\mathbb{Z}_{\ge 0}$, $\mu \ge \mu_{\mathrm{gap}}$) gives the **twice-subtracted fixed-$\hat{t}$ $\mathrm{dS}_4$ dispersion relation**:

$$
M(\hat{s}, \hat{t}) = c_0(\hat{t}) + c_1(\hat{t})\,\hat{s} + \sum_{J \in 2\mathbb{Z}_{\ge 0}} \int_{\mu_{\mathrm{gap}}}^{\infty} d\mu\, \rho_J(\mu)\, \mathcal{K}_{\mu, J}^{\mathrm{dS}}(\hat{s}, \hat{t}), \qquad \rho_J(\mu) \ge 0,
$$

where $\mathcal{K}_{\mu, J}^{\mathrm{dS}}(\hat{s}, \hat{t}) \equiv \big[M_{\mu, J}^{(s),\,\mathrm{dS}}(\hat{s}, \hat{t}) + M_{\mu, J}^{(s),\,\mathrm{dS}}(-\hat{s}-\hat{t}, \hat{t})\big]_{\deg_{\hat{s}} \ge 2}$ is constructed from the pure $O(1/\vert s_M \vert)$ Mack pole sum $M_{\Delta, J}^{(s)}(s_M, t_M) = S_{\Delta, J}^{-1} \sum_{m=0}^\infty \frac{Q_{J, m}^{(\Delta)}(t_M)}{s_M - (\Delta - J + 2m)}$ (with exact Gauss normalization $S_{\Delta, J} = \frac{\Gamma(\Delta - \frac{1}{2})\Gamma(2\Delta_\varphi + J - \frac{3}{2})}{\Gamma(\frac{\Delta + J}{2} + \Delta_\varphi - \frac{3}{2})^2}$). Expanding $M(\hat{s}, \hat{t}) = \sum_{k, q} P_{k+q} \tilde{g}_{k, q} \hat{s}^k \hat{t}^q$, **every coefficient with $k \ge 2$ eliminates $\tilde{\lambda}_0 \varphi^4$ and the arbitrary subtraction functions $c_0(\hat{t}), c_1(\hat{t})$ identically** (Check 5):

$$
\tilde{g}_{k, q} = \sum_{J \in 2\mathbb{Z}_{\ge 0}} \int_{\mu_{\mathrm{gap}}}^{\infty} d\mu\, \rho_J(\mu)\, \alpha_{k, q}^{\mathrm{dS}}(\mu, J) \qquad (k \ge 2,\; q \ge 0),
$$

with $\tilde{g}_{2,0} = \tilde{g}_2$, $\tilde{g}_{2,1} = -\tilde{g}_3$, $\tilde{g}_{4,0} = \tilde{g}_4$, $\tilde{g}_{3,1} = 2\tilde{g}_4$ (automatic from $\hat{s} \leftrightarrow \hat{u}$ symmetry; verified to $0.00\times 10^0$ relative error across all 57 non-perturbative `mpmath` states in Check 4), and **exact curved-space $\mathrm{dS}_4$ crossing null constraints** valid at all $H/\Lambda$:

$$
N_4^{\mathrm{dS}} \equiv \tilde{g}_{2,2} - 3\tilde{g}_{4,0} = 0, \qquad N_5^{\mathrm{dS}} \equiv \tilde{g}_{2,3} - 2\tilde{g}_{4,1} = 0.
$$

### 3.3 Exact Closed-Form $H^2/M^2$ & $H^4/M^4$ Curvature Shifts (Checks 3, 4, 11)

Remarkably, in the Pochhammer basis $B_k(t_M) \equiv (\Delta_\varphi - t_M/2)_k$, the asymptotic Casimir source $A_0^{(J)}(t_M; M^2) = S_{\Delta, J}^{-1} \sum_{m=0}^\infty Q_{J, m}^{(\Delta)}(t_M)$ evaluates to an exact polynomial in $M^2 = \mu^2 + \frac{9}{4}$ (e.g., for $J=2, \Delta_\varphi=2$: $A_0^{(2)} = 4 B_2 + \frac{2}{5}(M^2 - 16) B_1 + \frac{1}{90}(M^2 - 6)(M^2 - 8) B_0$, displaying the same $M^2 = 6 H^2$ factor found in bulk Fierz–Pauli spin-2 exchange!). Inverting $\widehat{\mathcal{C}}_2^{(s)} + M^2 - J(J+1)$ symbolically in $\varepsilon \equiv H^2/M^2$ yields exact closed-form $\mathrm{dS}_4$ curvature shifts (Checks 3, 4, 11):

| Spin $J$ & Scaling $\Delta_\varphi$ | $M^2 \tilde{g}_{2,1}/\tilde{g}_{2,0}$ ($\mathrm{dS}_4$ exact) | $M^4 \tilde{g}_{4,0}/\tilde{g}_{2,0}$ ($\mathrm{dS}_4$ exact) | $M^4 N_4^{\mathrm{dS}}/\tilde{g}_{2,0}$ ($\mathrm{dS}_4$ exact) |
| :--- | :--- | :--- | :--- |
| Flat space (any $J$, $\mathcal{J}^2 = J(J+1)$) | $\mathcal{J}^2 - \frac{3}{2}$ | $1$ | $\frac{1}{4}\mathcal{J}^2(\mathcal{J}^2 - 8)$ |
| $J = 0$, $\Delta_\varphi = 1$ (conformal Neumann) | $-\frac{3}{2} - 34\varepsilon + O(\varepsilon^2)$ | $1 + 60\varepsilon + O(\varepsilon^2)$ | $0$ (exact) |
| $J = 0$, $\Delta_\varphi = 2$ (conformal Dirichlet) | $-\frac{3}{2} - 46\varepsilon + O(\varepsilon^2)$ | $1 + \frac{236}{3}\varepsilon + O(\varepsilon^2)$ | $0$ (exact) |
| $J = 0$, $\Delta_\phi = 3$ (massless shift-sym.) | $-\frac{3}{2} - 54\varepsilon + O(\varepsilon^2)$ | $1 + 92\varepsilon + O(\varepsilon^2)$ | $0$ (exact) |
| $J = 2$, $\Delta_\varphi = 2$ (exact to $O(\varepsilon^2)$) | $\frac{9}{2} + 229\varepsilon + \frac{42506}{3}\varepsilon^2$ | $1 - \frac{100}{3}\varepsilon - \frac{18004}{3}\varepsilon^2$ | $-3 - 126\varepsilon - 8580\varepsilon^2$ |
| Arbitrary even $J$, $\Delta_\varphi = 2$ | $(\mathcal{J}^2 - \frac{3}{2}) + O(\mathcal{J}^4 \varepsilon)$ | $1 + \frac{236 - 56\mathcal{J}^2}{3}\varepsilon + O(\varepsilon^2)$ | $\frac{1}{4}\mathcal{J}^2(\mathcal{J}^2 - 8) + O(\mathcal{J}^6 \varepsilon)$ |
| Arbitrary even $J$, $\Delta_\phi = 3$ | $(\mathcal{J}^2 - \frac{3}{2}) + O(\mathcal{J}^4 \varepsilon)$ | $1 + (92 - 24\mathcal{J}^2)\varepsilon + O(\varepsilon^2)$ | $\frac{1}{4}\mathcal{J}^2(\mathcal{J}^2 - 8) + O(\mathcal{J}^6 \varepsilon)$ |

Crucially, at large spin $J$, the curvature expansion parameter is $(b H)^2 = \mathcal{J}^2 H^2/M^2$ (squared impact parameter in Hubble units). In `mpmath` non-perturbative audits across 71 exact states ($\mu \in [15, 62], J = 0 \dots 14$, Check 4, precision stability verified to $3.75\times 10^{-13}$ between 24 and 45 digits), $\alpha_{2,0}^{\mathrm{dS}}(\mu, J) > 0$ holds strictly for every state, $N_4^{\mathrm{dS}}(\mu, 0) = 0$ to $6.09\times 10^{-16}$, $N_4^{\mathrm{dS}}(\mu, 2) < 0$, and $N_4^{\mathrm{dS}}(\mu, J \ge 4) > 0$ for every higher spin, matching our symbolic $O(\varepsilon^2)$ formulas at $\mu = 30, J = 2$ to $3.69\times 10^{-4}$ ($r_{21}$), $1.71\times 10^{-3}$ ($r_{40}$), and $3.26\times 10^{-4}$ ($n_4$). Under $\mathrm{EAdS}_4 \leftrightarrow \mathrm{dS}_4$ analytic continuation ($R_{\mathrm{AdS}}^{-2} \to -H^2$), every odd power of curvature reverses sign relative to `arXiv:2106.10274`.

### 3.4 Exact 4×4 Bulk-to-Mellin Contact Mixing Matrix & True Bulk $\Box$-Ordered Shifts (Checks 3–4)

Up to 10-derivative order ($k \le 5$), there is a **unique** crossing-symmetric bulk contact operator at each order: $\mathcal{O}_{2+n}^{\Box} = (\nabla\phi)^2 \Box^n ((\nabla\phi)^2)$ ($n = 0, 1, 2, 3$). Using the exact on-shell bulk identity $(\nabla\phi)^2 = \frac{1}{2}(\Box - 2 m_{\mathrm{ext}}^2)(\phi^2)$ ($m_{\mathrm{ext}}^2 = 2 H^2$ for conformal $\varphi$, $0$ for massless $\phi$) and $\Box \leftrightarrow -\widehat{\mathcal{C}}_2^{(s)}$ in Mellin space, each bulk operator $\mathcal{O}_{2+n}^{\Box}$ generates lower-degree centered Mellin polynomials at $O(H^2)$. Evaluating the exact SymPy mapping $\mathbf{g} = M_4(\Delta_\varphi, H^2)\,\mathbf{c}$ from bulk $\Box$-ordered Wilson coefficients $(c_2^{\Box}, c_3^{\Box}, c_4^{\Box}, c_5^{\Box})$ to centered Mellin Taylor coefficients $(\tilde{g}_2, \tilde{g}_3, \tilde{g}_4, \tilde{g}_5)$ yields (Check 3):

$$
M_4(\Delta_\varphi = 2) = \begin{pmatrix} 2 & 40 H^2 & 1936 H^4 & \frac{365920}{3} H^6 \\ 0 & 3 & 152 H^2 & \frac{33608}{3} H^4 \\ 0 & 0 & 2 & \frac{592}{3} H^2 \\ 0 & 0 & 0 & 5 \end{pmatrix}, \qquad M_4(\Delta_\phi = 3) = \begin{pmatrix} 2 & 56 H^2 & 4176 H^4 & 364960 H^6 \\ 0 & 3 & 192 H^2 & 20376 H^4 \\ 0 & 0 & 2 & 240 H^2 \\ 0 & 0 & 0 & 5 \end{pmatrix}.
$$

Inverting $M_4$ is **exact through $O(H^4/\Lambda^4)$ on $c_3^{\Box}/c_2^{\Box}$** and **exact through $O(H^2/\Lambda^2)$ on $c_4^{\Box}/c_2^{\Box}$** (since 12-derivative $c_6$ operators first enter $\tilde{g}_5$ at $O(H^2)$ and hence $c_4^{\Box}$ at $O(H^4/\Lambda^4)$). Two sharp physical consequences follow immediately (verified both symbolically in Check 3 and numerically in Check 4):
1. **Exact $J = 0$ Bulk Cancellation**: For heavy scalar exchange $(\nabla\phi)^2 (M^2 - \Box)^{-1} (\nabla\phi)^2$, inverting $M_4$ cancels **100%** of the $+46\varepsilon, +\frac{236}{3}\varepsilon$ ($\Delta_\varphi = 2$) and $+54\varepsilon, +92\varepsilon$ ($\Delta_\phi = 3$) Mellin shifts identically, recovering $M^2 c_3^{\Box}/c_2^{\Box} = 1 + 0\cdot\varepsilon$ and $M^4 c_4^{\Box}/c_2^{\Box} = 1 + 0\cdot\varepsilon$ (`0.999996` numerically at $\mu = 30$).
2. **Intrinsic Bulk Spin-2 Shifts & Sign Reversal**: For $J = 2$ ($\Delta_\varphi = 2$), inverting $M_4$ reduces the 6-derivative shift by $85\%$ and **reverses the sign** of the 8-derivative shift relative to Mellin monomials:

$$
M^2 \frac{c_3^{\Box}}{c_2^{\Box}}\Big|_{J=2} = -3 - \frac{70}{3}\varepsilon + O(\varepsilon^2) \quad (\text{vs Mellin } -3 - \frac{458}{3}\varepsilon), \qquad M^4 \frac{c_4^{\Box}}{c_2^{\Box}}\Big|_{J=2} = 1 + \frac{224}{5}\varepsilon + O(\varepsilon^2) \quad (\text{vs Mellin } 1 - \frac{100}{3}\varepsilon).
$$

---

## 4. Curved-Space "dS EFThedron" Two-Sided Bounds, UV Models & 4-Point Locality Ceiling (Checks 6–8, 11)

### 4.1 Exact Two-Sided LP Bounds Across $\Lambda/H \in [15.07, \infty)$: Mellin vs Bulk $\Box$-Ordered vs Symmetric Bases

Imposing unitarity ($\rho_J(\mu) \ge 0$), normalization, mass gap $\mu \ge \mu_{\mathrm{gap}} = \sqrt{\Lambda^2/H^2 - 9/4}$ (and independently verifying the physical Fronsdal spin-$J$ mass gap $M_J^2 = \mu^2 + (J-\frac{1}{2})^2 \ge \Lambda^2$), and exact curved-space crossing null constraints $N_4^{\mathrm{dS}} = 0$ (and $N_4^{\mathrm{dS}} = N_5^{\mathrm{dS}} = 0$) defines convex linear programs over our dense exact non-perturbative $\mathrm{dS}_4$ Mack spectral basis (70 $\Delta_\varphi = 2$ states covering $\mu \in [15, 62], J \le 12$ plus Fronsdal boundary states; 26 $\Delta_\phi = 3$ states covering $\mu \in [20, 65], J \le 8$), patched onto a strictly asymptotic flat-space tail obeying **both** $H^2/M^2 \ll 1$ ($\mu \ge \max(150, 3\mu_{\mathrm{gap}})$) **and** small horizon impact parameter $b H = J/\mu \le 0.05$ (preventing unphysical high-spin flat states lacking curved-space $(b H)^2$ shifts). HiGHS dual-simplex optimization (Checks 6 & 11) yields exact two-sided bounds in both the Mellin-monomial basis $(\bar{g}_3, \bar{g}_4)$ and the **true bulk $\Box$-ordered basis** $(\bar{c}_3^{\Box}, \bar{c}_4^{\Box}) = (\Lambda^2 c_3^{\Box}/c_2^{\Box}, \Lambda^4 c_4^{\Box}/c_2^{\Box})$:

| Mass Gap $\Lambda/H$ ($\Delta_\varphi$) | Mellin $\bar{g}_3$ ($N_4$) | Mellin $\bar{g}_{4,\max}$ | **Bulk $\bar{c}_3^{\Box}$ ($N_4$, via $M_4^{-1}$)** | **Bulk $\bar{c}_{4,\max}^{\Box}$** | Bulk $\bar{c}_{3,\min}^{\Box}$ ($N_4+N_5$) | Fronsdal $\bar{c}_{3,\min}^{\Box}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $15.07$ ($\Delta_\varphi = 2$) | $[-6.92719, +1.82749]$ | $1.7376$ | $[-3.42078, +0.99862]$ | $1.5009$ | $-3.40204$ | $-3.42078$ |
| $20.06$ ($\Delta_\varphi = 2$) | $[-6.06032, +1.64204]$ | $1.2827$ | $[-3.45834, +1.00008]$ | $1.1841$ | $-3.44182$ | $-3.45834$ |
| $30.04$ ($\Delta_\varphi = 2$) | $[-5.59813, +1.55546]$ | $1.0997$ | $[-3.49265, +1.00000]$ | $1.0620$ | $-3.47563$ | $-3.49265$ |
| $50.02$ ($\Delta_\varphi = 2$) | $[-5.39983, +1.51892]$ | $1.0329$ | $[-3.51768, +1.00000]$ | $1.0207$ | $-3.49895$ | $-3.51768$ |
| $\infty$ (Flat, `2011.02957`) | $[-5.30572, +1.50000]$ | $1.0000$ | $[-3.53714, +1.00000]$ | $1.0000$ | $-3.53411$ | $-3.53714$ |
| $20.06$ ($\Delta_\phi = 3$, massless) | $[-6.65426, +1.69090]$ | $1.4018$ | $[-3.48672, +0.99447]$ | $1.2055$ | — | — |
| $30.04$ ($\Delta_\phi = 3$, massless) | $[-5.80776, +1.56792]$ | $1.1231$ | $[-3.51266, +0.99975]$ | $1.0507$ | — | — |
| $50.02$ ($\Delta_\phi = 3$, massless) | $[-5.47289, +1.52252]$ | $1.0391$ | $[-3.52791, +0.99999]$ | $1.0154$ | — | — |

In flat space, $2\bar{g}_3 \in [-10.6114, +3.0000]$ ($\bar{c}_3^{\Box} \in [-3.53714, +1.00000]$) reproduces Caron-Huot & Van Duong (`arXiv:2011.02957`) and Tolley, Wang & Zhou (`arXiv:2011.02400`) to five digits. At finite $H/\Lambda$, **operator ordering governs the sign of the $O(H^2/\Lambda^2)$ shift**:
- **Mellin monomial basis** $(\bar{g}_3, \bar{g}_4)$: Monotonically widens on both sides ($\bar{g}_{3,\max} = \frac{3}{2} + 46\frac{H^2}{\Lambda^2}$, $\bar{g}_{4,\max} = 1 + \frac{236}{3}\frac{H^2}{\Lambda^2}$).
- **True bulk $\Box$-ordered basis** $(\bar{c}_3^{\Box}, \bar{c}_4^{\Box})$: The upper bound $\bar{c}_{3,\max}^{\Box} = +1.0000$ stays **curvature-invariant** (pinned by $J=0$ bulk exchange, up to $O(H^6/\Lambda^6)$ truncation); the lower bound $\bar{c}_{3,\min}^{\Box}$ **monotonically tightens** upward (`-3.537` $\to$ `-3.518` $\to$ `-3.493` $\to$ `-3.458` $\to$ `-3.421` for $\Delta_\varphi = 2$; `-3.537` $\to$ `-3.528` $\to$ `-3.513` $\to$ `-3.487` for $\Delta_\phi = 3$) because the extremal $J=4$ partner ($\mu_* \approx 1.35\Lambda/H$) receives a large positive bulk shift; and $\bar{c}_{4,\max}^{\Box}$ **monotonically widens above $+1$** (`1.021, 1.062, 1.184, 1.501`), switching its extremal saturation from $J = 0$ (flat space) to a **spinning $J = 2 + 4$ mixture** driven by the positive intrinsic spin-2 bulk shift $+\frac{224}{5} H^2/M^2$ (Fig. 1a). Imposing the physical Fronsdal mass gap $M_J \ge \Lambda$ leaves $\bar{c}_{3,\min}^{\Box}$ unchanged because the optimal $J = 4$ state lies at $\mu_* \approx 1.35\Lambda/H > \mu_{\mathrm{gap}}$.
- **Bulk symmetric-contracted basis** $\widetilde{\mathcal{O}}_{3,0}$ ($\tilde{c}_2 = c_2 + \kappa H^2 c_3$, $\kappa = 6$ massless / $10$ conformal): Rescaling $\bar{c}_3^{\mathrm{sym}} = \bar{c}_3^{\Box}/(1 + \kappa \frac{H^2}{\Lambda^2}\bar{c}_3^{\Box})$ shifts $\bar{c}_{3,\max}^{\mathrm{sym}} = 1 - \kappa H^2/\Lambda^2$ downward and shifts $\bar{c}_{3,\min}^{\mathrm{sym}}$ back into **widening** (e.g. `[-3.59667, +0.99314]` at $\Lambda/H = 30.04$ for massless $\Delta_\phi = 3$).

![Curved-space bulk dS_4 EFThedron islands, bulk Fierz-Pauli spin-2 thresholds, and 4-point locality ceiling](assets/fig1_ds4_efthedron_and_locality.png)
*Figure 1. (a) Exact 4×4 bulk-inverted 2D curved-space $\mathrm{dS}_4$ EFThedron islands in $(\bar{c}_3^{\nabla^2}, \bar{c}_4^{\nabla^2})$ at $\Lambda/H = 20.06, 30.04$ vs flat space ($H/\Lambda \to 0$), showing the pinned $J=0$ cusp at $+1$, tightening of $\bar{c}_{3,\min}^{\nabla^2}$, and spinning $J=2+4$ widening of $\bar{c}_{4,\max}^{\nabla^2}$, enclosing UV1–UV4 and excluding ghost $J=2$; inset shows the contrasting Mellin-monomial widening at $\Lambda/H = 15.07$. (b) Exact bulk $\mathrm{dS}_4$ Fierz–Pauli spin-2 thresholds ($M_2^2 = 2 H^2$ Higuchi ghost, $\mu = 1/2$ sign zero, $M_2^2 = 6 H^2$ local convergence threshold). (c) Exact 4-point bootstrap EFT optimal truncation error vs order $N$, comparing the Borel/Stokes floor ($\hat{F}_{\mathrm{part}}$, solid) against $\pi/\cosh(\pi\mu)$ (dotted) and the physical Bunch–Davies folded-regular collider floor ($\hat{F}_{\mathrm{BD}}$, dashed).*

### 4.2 Unitary $\mathrm{dS}_4$ UV Completions vs Ghost/Non-Unitary Counterexamples (Check 7)

At $\Lambda/H = 30.04$, we verified four explicit unitary $\mathrm{dS}_4$ UV completions strictly inside **both** the Mellin and true bulk $\Box$-ordered 2D $\mathrm{dS}_4$ EFThedrons, including a **high-resolution full-spectrum 1-loop massive scalar bubble** whose exact $\mathrm{dS}_4$ Källén–Lehmann spectral density

$$
\rho_{\chi^2}^{\mathrm{dS}_4}(\mu;\, \mu_\chi) = \frac{1}{16\pi^4}\, \frac{\big\vert\Gamma\!\left(\frac{3}{4} + \frac{i(\mu + 2\mu_\chi)}{2}\right)\big\vert^2 \big\vert\Gamma\!\left(\frac{3}{4} + \frac{i(\mu - 2\mu_\chi)}{2}\right)\big\vert^2 \big\vert\Gamma\!\left(\frac{3}{4} + \frac{i\mu}{2}\right)\big\vert^4}{\big\vert\Gamma\!\left(\frac{3}{2} + i\mu\right)\big\vert^2 \big\vert\Gamma\!\left(\frac{1}{2} + i\mu\right)\big\vert^2} > 0
$$

was independently verified against direct $S^4$ bubble integration ($I_{\mathrm{bub}}/I_{\mathrm{spec}} = 0.999999991$ at $\mu_\chi = 3.0$) and integrated over $\mu \in [26, 600]$ including the $1.16\%$ sub-threshold de Sitter particle-creation tail ($\mu < 2\mu_\chi = 30$, agreeing with direct bulk spectral moments $\int d(M^2)\rho_{\chi^2}/M^{2n+2}$ to $3.17\times 10^{-3}$, Check 7):
- **UV1 (Heavy $J=0$ scalar at $\mu = 30$)**: Mellin $(+1.5555, 1.0997)$ / Bulk $(+1.0000, 0.9910)$ — INSIDE both.
- **UV2 (Full-spectrum $\mathrm{dS}_4$ 1-loop massive bubble, $\mu_\chi = 15$)**: Mellin $(+0.8845, 0.4144)$ / Bulk $(+0.5744, 0.3837)$ (direct bulk moment $(+0.5738, 0.3849)$) — INSIDE both.
- **UV3 (Crossing-consistent $J=0+2+4$ resonance tower at $\mu = 30$)**: Mellin $(-3.7007, 0.9807)$ / Bulk $(-2.3930, 1.0456)$ — INSIDE both.
- **UV4 (Multi-mass Regge tower $J = 0, 2, 4, 6$ at $\mu = 30, 35, 42, 50$)**: Mellin $(-1.5560, 0.7624)$ / Bulk $(-1.0556, 0.7282)$ — INSIDE both.
- **Excluded Counterexamples (EXCLUDED in both bases)**: Wrong-sign $\tilde{g}_{2,0} < 0$, ghost spin-2 with negative residue, uncompensated $N_4$-violating pure $J=4$ contact point, and Higuchi-violating spin-2 ($M_2^2 = 1.5 H^2 < 2 H^2$, negative helicity-0 norm).

### 4.3 Quantitative Connection to the Locality Truncation Ceiling $N_*$ & Physical Bunch–Davies Collider Floor (Check 8)

On exact $\mathrm{dS}_4$, the 4-point massive scalar exchange correlator satisfies the exact cosmological bootstrap ODE (`arXiv:1811.00024`) $\big[u^2(1-u^2)\partial_u^2 - 2 u^3 \partial_u + \mu^2 + \frac{1}{4}\big]\hat{F}_\mu(u) = \frac{u}{1+u}$ ($u = s/(k_1+k_2)$). Evaluating the local derivative expansion $\hat{F}_{\mathrm{EFT}}^{(N)}(u) = \sum_{n=0}^{N} (-1)^n (\mu^2 + \frac{1}{4})^{-(n+1)} L^n\big[\frac{u}{1+u}\big]$ via an exact zero-truncation polynomial recurrence in $w = (1+u)^{-1}$ (Check 8, homogeneous ODE residual $2.35\times 10^{-38}$), we distinguish two non-perturbative floors at $u_{\mathrm{eq}} = 1/\sqrt{3}$:
1. **Borel/Stokes floor against the $u=0$-analytic particular series $\hat{F}_{\mathrm{part}}(u) = \sum_{k\ge 1} a_k u^k$**: Optimal truncation $N_{\mathrm{opt}}(\mathrm{part})$ scales linearly with $\mu$ (mirroring `arXiv:2612.35392`'s 2-point locality ceiling $N_* \lesssim \frac{\pi\Lambda}{2H\ln(2\Lambda/(3H))}$) and matches $\pi/\cosh(\pi\mu) \approx 2\pi e^{-\pi\mu}$ across **16 orders of magnitude**.
2. **Physical Bunch–Davies folded-regular collider floor**: Because $\hat{F}_{\mathrm{part}}(u)$ carries an unphysical folded-limit ($u \to +1$) logarithmic singularity with residue $\frac{\pi}{2\cosh(\pi\mu)}$, restoring Bunch–Davies initial conditions adds the homogeneous collider mode $\hat{F}_{\mathrm{BD}}(u) = \hat{F}_{\mathrm{part}}(u) - \frac{\pi}{2\cosh(\pi\mu)}\operatorname{Re}[g_+(u)]$ ($g_+ \equiv h_+/C_p$ normalized to unit $-\ln(1-u)$ residue), raising the true physical relative non-perturbative floor by $\sim \mu^{3/2}$ (since $\hat{F}_{\mathrm{part}} \sim 1/\mu^2$ while $\hat{F}_{\mathrm{hom}} \sim \mu^{-1/2} e^{-\pi\mu}$):
- $\mu = 5$ ($N_{*\,[2612]} = 6.52$): Stokes $1.38\times 10^{-6}$ ($\pi/\cosh = 9.47\times 10^{-7}$), **physical BD collider floor $2.99\times 10^{-5}$**.
- $\mu = 8$ ($N_{*\,[2612]} = 7.51$): Stokes $7.19\times 10^{-11}$ ($\pi/\cosh = 7.64\times 10^{-11}$), **physical BD collider floor $4.94\times 10^{-9}$**.
- $\mu = 12$ ($N_{*\,[2612]} = 9.06$): Stokes $2.76\times 10^{-17}$ ($\pi/\cosh = 2.66\times 10^{-16}$), **physical BD collider floor $3.18\times 10^{-14}$**.
- $\mu = 16$ ($N_{*\,[2612]} = 10.62$): Stokes $4.10\times 10^{-22}$ ($\pi/\cosh = 9.29\times 10^{-22}$), **physical BD collider floor $1.71\times 10^{-19}$**.

At $k = 4$ (where EFT terms scale as $(H/\Lambda)^8 \sim \mu^{-8}$), the physical collider floor overtakes the local contact shift below $\mu \lesssim 10$, quantitatively justifying $\Lambda/H \ge 15$ as the controlled heavy-gap validity window (Fig. 1c).


---

## 5. Horizon-Scale ($k_T \neq 0$) Contact Trispectrum Shapes & Exclusion Islands (Check 9)

For the conformally coupled scalar $\varphi$ ($\Delta_\varphi = 2$) and the shift-symmetric massless scalar $\phi$ ($\Delta_\phi = 3$) in Poincaré $\mathrm{dS}_4$, the late-time ($\eta_0 \to 0^-$) in-in contact trispectrum from $\mathcal{L}_{\mathrm{EFT}} = -\frac{\lambda_0}{4!}\varphi^4 + \frac{c_2}{8}((\nabla\varphi)^2)^2 + \frac{c_3}{8}(\nabla\varphi)^2\Box((\nabla\varphi)^2) + \frac{c_4}{8}(\nabla\varphi)^2\Box^2((\nabla\varphi)^2)$ (with $\lambda_0 = 0$ for shift-symmetric $\phi$) defines the dimensionless reduced trispectrum $\widehat{T}(\mathbf{k}_1,\dots,\mathbf{k}_4) = -\lambda_0 + c_2 H^4\, S_{2,0}(\hat{\mathbf{k}}) + c_3 H^6\, S_{3,0}^{\Box}(\hat{\mathbf{k}}) + c_4 H^8\, S_{4,0}^{\Box}(\hat{\mathbf{k}}) + \cdots$, where $-\lambda_0$ is **strictly shape-independent**. Taking horizon-scale ($k_T = 4 \neq 0$) differences $\Delta \widehat{T}(\mathcal{C} - \mathrm{Eq}) \equiv \widehat{T}(\mathcal{C}) - \widehat{T}(\mathrm{Eq})$ across five valid 3D closed unit-norm tetrahedral configurations ($\vert\mathbf{k}_a\vert = 1$, $a+b+c = -1$, $a,b,c \ge -1$, Gram matrix PSD, including collapsed-channel geometries `Planar Square`, `Rhombus`, and `Folded` where $t^2 = 0$) **cancels arbitrary $\lambda_0$ identically**. Every template (for both $\varphi$ and IR-finite shift-symmetric $\phi$) evaluates to an exact rational number verified against independent Wick-rotated numerical time quadrature ($\eta = i\tau$, $\tau \in [0,\infty)$, max relative error `0.0`, Check 9):

| 3D Closed Tetrahedral Shape ($k_T = 4$) | Pair Dots $(a, b, c)$ | Conformal $\varphi$: $S_{2,0}, S_{3,0}^{\Box}, S_{4,0}^{\Box}$ ($\Delta S_n$) | Massless $\phi$: $S_{2,0}, S_{3,0}^{\Box}, S_{4,0}^{\Box}$ ($\Delta S_n$) |
| :--- | :---: | :---: | :---: |
| **Equilateral** ($s^2=t^2=u^2=4/3$) | $(-\frac{1}{3}, -\frac{1}{3}, -\frac{1}{3})$ | $\frac{3}{2},\, 4,\, \frac{40}{3}$ ($0, 0, 0$) | $\frac{13}{6},\, \frac{80}{9},\, \frac{404}{9}$ ($0, 0, 0$) |
| **Squashed** ($s^2=2, t^2=u^2=1$) | $(0, -\frac{1}{2}, -\frac{1}{2})$ | $\frac{97}{64},\, \frac{2069}{512},\, \frac{13563}{1024}$ ($+\frac{1}{64}, +\frac{21}{512}, -\frac{271}{3072}$) | $\frac{173}{64},\, \frac{5149}{512},\, \frac{46701}{1024}$ ($+\frac{103}{192}, +\frac{5381}{4608}, +\frac{6613}{9216}$) |
| **Planar Square** ($s^2=u^2=2, t^2=0$) | $(0, -1, 0)$ | $\frac{25}{16},\, \frac{259}{64},\, \frac{807}{64}$ ($+\frac{1}{16}, +\frac{3}{64}, -\frac{139}{192}$) | $\frac{69}{16},\, \frac{795}{64},\, \frac{2913}{64}$ ($+\frac{103}{48}, +\frac{2035}{576}, +\frac{361}{576}$) |
| **Rhombus $60^\circ$** ($s^2=3, u^2=1, t^2=0$) | $(\frac{1}{2}, -1, -\frac{1}{2})$ | $\frac{103}{64},\, \frac{1105}{256},\, \frac{14691}{1024}$ ($+\frac{7}{64}, +\frac{81}{256}, +\frac{3113}{3072}$) | $\frac{379}{64},\, \frac{4441}{256},\, \frac{60549}{1024}$ ($+\frac{721}{192}, +\frac{19489}{2304}, +\frac{131245}{9216}$) |
| **Collinear Folded** ($s^2=4, t^2=u^2=0$) | $(+1, -1, -1)$ | $\frac{7}{4},\, \frac{41}{8},\, \frac{93}{4}$ ($+\frac{1}{4}, +\frac{9}{8}, +\frac{119}{12}$) | $\frac{43}{4},\, \frac{257}{8},\, \frac{483}{4}$ ($+\frac{103}{12}, +\frac{1673}{72}, +\frac{2731}{36}$) |

Notice that conformal $\mathcal{O}_{4,0}^{\Box}$ reverses sign on the `Squashed` and `Planar Square` shapes relative to `Folded` and `Rhombus` (Fig. 2a), lifting the degeneracy between 6-derivative and 8-derivative operators. Crucially, because the horizon-scale shape shift $(R_{\mathrm{Sq}} - 0.25)$ is itself $O(H^2/\Lambda^2)$, mapping onto the bulk $\Box$-ordered trispectrum templates **requires our exact 4×4 bulk-inverted EFThedron** $(\bar{c}_3^{\Box}, \bar{c}_4^{\Box})$ via $M_4^{-1}$ (rather than the flat-space Mellin dictionary, which overestimates the conformal upper $R_{\mathrm{Sq}}$ shift at $\Lambda/H = 20.06$ by $15\%$). This yields two basis-independent horizon-scale exclusion criteria at $\Lambda/H = 20.06$:
1. **Sign-Fixed Horizon-Scale Positivity**: Across the entire bulk-inverted 2D $\mathrm{dS}_4$ EFThedron, $\Delta\widehat{T}_\varphi(\mathrm{Folded} - \mathrm{Eq}) \ge 0.24039\, c_2 H^4 > 0$ (conformal) and $\Delta\widehat{T}_\phi(\mathrm{Folded} - \mathrm{Eq}) \ge 8.3825\, c_2 H^4 > 0$ (massless) strictly, excluding the entire negative half-space regardless of $\lambda_0$.
2. **Compact 2D Horizon-Scale Trispectrum Island**: Defining the $\lambda_0$-subtracted ratios $R_{\mathrm{Sq}} \equiv \frac{\Delta\widehat{T}(\mathrm{Square}-\mathrm{Eq})}{\Delta\widehat{T}(\mathrm{Folded}-\mathrm{Eq})}$ and $R_{\mathrm{Rh}} \equiv \frac{\Delta\widehat{T}(\mathrm{Rhombus}-\mathrm{Eq})}{\Delta\widehat{T}(\mathrm{Folded}-\mathrm{Eq})}$ (whose leading $\mathcal{O}_{2,0}$ values are universally $R_{\mathrm{Sq}}^{(0)} = \frac{1}{4} = 0.25$ and $R_{\mathrm{Rh}}^{(0)} = \frac{7}{16} = 0.4375$ for both $\varphi$ and $\phi$, with exact conformal $\mathcal{O}_{3,0}^{\Box}$ tangent slope $\frac{d R_{\mathrm{Rh}}}{d R_{\mathrm{Sq}}} = \frac{3}{4}$), the orthogonalized coordinate $R_\perp \equiv (R_{\mathrm{Rh}} - 0.4375) - \frac{3}{4}(R_{\mathrm{Sq}} - 0.25)$ isolates the pure 8-derivative direction. At $\Lambda/H = 20.06$, every unitary UV completion is confined to $R_{\mathrm{Sq}} \in [0.24762, 0.25829]$ and $R_{\mathrm{Rh}} \in [0.43570, 0.44370]$ (conformal $\varphi$), or $R_{\mathrm{Sq}} \in [0.24934, 0.25234]$ and $R_{\mathrm{Rh}} \in [0.43700, 0.43925]$ (massless $\phi$), whereas an $N_4$-violating bulk $J=4$ contact shape ($\bar{c}_3^{\Box} = -9.36$) lands at $R_{\mathrm{Sq}} = 0.27427$ and is cleanly excluded (Fig. 2b).

![Exact lambda_0-subtracted contact trispectrum templates, bulk-mapped 2D horizon-scale exclusion island, and weakly boost-broken EFTI bounds](assets/fig2_trispectrum_and_efti_bounds.png)
*Figure 2. (a) Exact $\lambda_0$-subtracted horizon-scale ($k_T = 4$) conformal contact trispectrum templates normalized by $\Delta S_n(\mathrm{Fold} - \mathrm{Eq})$. (b) 4×4 bulk-mapped 2D horizon-scale UV-allowed trispectrum islands in orthogonalized shape space $((R_{\mathrm{Sq}} - 0.25)\times 10^3, R_\perp \times 10^4)$ at $\Lambda/H = 20.06$ and $30.04$, enclosing UV1–UV4 and excluding the $N_4$-violating bulk $J=4$ contact shape. (c) Two-sided massless ($\Delta_\phi = 3$) weakly boost-broken EFTI bounds on $\Lambda^2 c_3/c_2$ vs $(H/\Lambda)^2$ across three operator-ordering bases (bulk $X\nabla^2 X$, symmetric $\kappa = 6$, and uninverted Mellin $\frac{2}{3}\bar{g}_3$), with subluminal sound speed inset $c_s^2(\alpha_{\mathrm{bb}})$ demarcating the open strong boost-breaking regime.*

---

## 6. Weakly Boost-Broken EFT of Inflation Mapping & Explicitly Open Directions (Check 10)

For the shift-symmetric massless inflaton $\phi$ ($\Delta_\phi = 3$) with consistently normalized action $\mathcal{L}_{\mathrm{EFT}}[\phi] = X + \frac{c_2}{\Lambda^4} X^2 + \frac{c_3}{\Lambda^6} X\Box X + \frac{c_4}{\Lambda^8} X\Box^2 X$ ($X \equiv -\frac{1}{2}(\nabla\phi)^2$, so $X\Box^n X = \frac{1}{4}\mathcal{O}_{2+n}^{\Box}$ shares the same $\frac{1}{4}$ normalization across all orders), expanding around a slow-roll inflationary background $\phi(t, \mathbf{x}) = \bar\phi(t) + \varphi_\pi(t, \mathbf{x})$ ($\bar{X} = \frac{1}{2}\dot{\bar\phi}^2 = \text{const}$) in the **weakly boost-broken regime** $\alpha_{\mathrm{bb}} \equiv \bar{X}/\Lambda^4 \ll 1$ maps directly onto the Effective Field Theory of Inflation (`arXiv:0709.0293`, Check 10):
1. **Subluminal Sound Speed & Exact $\mathrm{dS}_4$ FLRW Curvature Shift**: At leading order, positivity $c_2 > 0$ enforces $c_s^{-2} - 1 = \frac{4 c_2 \alpha_{\mathrm{bb}}}{1 + 2 c_2 \alpha_{\mathrm{bb}}} > 0$ ($c_s^2 < 1$; $c_s^2 = 0.92857$ at $\alpha_{\mathrm{bb}} = 0.02, c_2 = 1$). Including the quadratic fluctuation $+2\frac{c_3}{\Lambda^2}\alpha_{\mathrm{bb}} \dot\varphi_\pi \Box\dot\varphi_\pi$ from $X\Box X$ and using the exact $\mathrm{dS}_4$ FLRW commutator $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi$ (verified symbolically in Check 10), integration by parts on the free background EOM ($\Box\varphi_\pi = 0$) shifts the spatial gradient kinetic term by $+2\frac{c_3}{\Lambda^2}\alpha_{\mathrm{bb}} H^2 a^{-2}(\nabla\varphi_\pi)^2$, giving the **exact $O(\alpha_{\mathrm{bb}})$ curved-space sound speed**:

$$
c_s^{-2} - 1 = 4 \alpha_{\mathrm{bb}} \left( c_2 + c_3 \frac{H^2}{\Lambda^2} \right) + O(\alpha_{\mathrm{bb}}^2).
$$

2. **Cubic & Quartic Goldstone Signs**: The leading $X^2$ operator fixes $\mathcal{L}_{\mathrm{EFTI}}^{(3, 4)} \supset \frac{\sqrt{2}\alpha_{\mathrm{bb}} c_2}{\sqrt{\bar{X}}} \dot{\varphi}_\pi\big(\dot{\varphi}_\pi^2 - \frac{(\nabla\varphi_\pi)^2}{a^2}\big) + \frac{\alpha_{\mathrm{bb}} c_2}{4\bar{X}}\dot{\varphi}_\pi^4$, locking the sign of $\dot\pi(\nabla\pi)^2$ negative (subluminal equilateral bispectrum sign) and $\dot\pi^4$ positive.
3. **Exact $\mathrm{dS}_4$ Background Cancellation & Massless ($\Delta_\phi = 3$) Two-Sided EFTI Bounds**: On the slow-roll background, $\nabla_i \nabla_j \bar\phi = -a^2 H \dot{\bar\phi}\delta_{ij}$ gives $(\nabla_\alpha\nabla_\beta\bar\phi)^2 = 6 H^2 \bar{X}$, so the Christoffel term $\frac{1}{2}(-2\bar{X})(6H^2\bar{X}) = -6 H^2 \bar{X}^2$ and the Riemann commutator term $+6 H^2 \bar{X}^2$ cancel to exact zero on $X\Box X\vert_{\bar\phi} = 0$. Mapping our **true bulk $\Box$-ordered massless ($\Delta_\phi = 3$) EFThedron** at $\Lambda/H = 30.04$ yields:

$$
\frac{c_3}{c_2} \in [-3.51266,\, +0.99975]\,\Lambda^{-2} \quad (\text{bulk } X\Box X), \qquad \frac{c_3}{\tilde{c}_2} \in [-3.59667,\, +0.99314]\,\Lambda^{-2} \quad (\text{symmetric basis, } \kappa = 6),
$$

bounding the curved-space sound-speed fractional shift $(c_3/c_2)(H/\Lambda)^2 \in [-0.00389, +0.00111]$ (Fig. 2c).

**Explicitly Open Directions**: Non-perturbative strong boost breaking ($\alpha_{\mathrm{bb}} \gtrsim 1$, $c_s \ll 1$, where the UV sector itself breaks de Sitter boosts), light-field loops (IR cuts and secular $\mathrm{dS}_4$ logarithms), and dynamical graviton exchange ($M_2 = 0$ $t$-channel pole) are **not** solved here and remain open targets within `PC-10918`.

---

## 7. Reproducible Verification Summary

All 11 checks are implemented deterministically in `verify_pc10918.py` (`py -B -u verify_pc10918.py`, `EXIT=0`, `143.41 s`, verbatim stdout in `check_output.txt`, exported machine-readable snapshot in `pc10918_results.json`), and both 3-panel 300 DPI figures (`assets/fig1_*.{png,svg}`, `assets/fig2_*.{png,svg}`) are regenerated directly from `pc10918_results.json` by `generate_figures_pc10918.py`.

---

## 8. References

1. D. Baumann, D. Green, A. Joyce, E. Pajer, G. L. Pimentel, C. Sleight, and M. Taronna, *Snowmass White Paper: The Cosmological Bootstrap*, SciPost Phys. Comm. Rep. 1 (2024), [`arXiv:2203.08121`](https://arxiv.org/abs/2203.08121).
2. M. H. G. Lee and S. Melville, *Propagator positivity bounds for cosmological correlators*, Phys. Rev. D 114, 023504 (2026), [`arXiv:2512.20706`](https://arxiv.org/abs/2512.20706).
3. M. Carrillo Gonzalez, C. de Rham, S. Jazayeri, and A. J. Tolley, *EFTs in de Sitter: Limits on Locality and a Path towards Positivity* (2026), [`arXiv:2612.35392`](https://arxiv.org/abs/2612.35392).
4. C. de Rham, S. Jazayeri, and A. J. Tolley, *Bispectrum Islands*, Phys. Rev. D 112, 083531 (2025), [`arXiv:2506.19198`](https://arxiv.org/abs/2506.19198).
5. D. Ghosh, S. Maity, and F. Ullah, *Massive Exchange and the Sign of the Equilateral Bispectrum* (2026), [`arXiv:2604.06145`](https://arxiv.org/abs/2604.06145).
6. M. Loparco, J. Penedones, K. Salehi Vaziri, and Z. Sun, *The Källén–Lehmann representation in de Sitter spacetime* (2023), [`arXiv:2306.00090`](https://arxiv.org/abs/2306.00090).
7. L. Di Pietro, V. Gorbenko, and S. Komatsu, *Analyticity and Unitarity for Cosmological Correlators*, JHEP 03 (2022) 023, [`arXiv:2108.01695`](https://arxiv.org/abs/2108.01695).
8. C. Sleight and M. Taronna, *Bootstrapping Inflationary Correlators in Mellin Space*, JHEP 02 (2020) 098, [`arXiv:1907.01143`](https://arxiv.org/abs/1907.01143).
9. N. Arkani-Hamed, D. Baumann, H. Lee, and G. L. Pimentel, *The Cosmological Bootstrap: Inflationary Correlators from Symmetries and Singularities*, JHEP 04 (2020) 105, [`arXiv:1811.00024`](https://arxiv.org/abs/1811.00024).
10. C. Cheung, P. Creminelli, A. L. Fitzpatrick, J. Kaplan, and L. Senatore, *The Effective Field Theory of Inflation*, JHEP 03 (2008) 014, [`arXiv:0709.0293`](https://arxiv.org/abs/0709.0293).
11. S. Caron-Huot and V. Van Duong, *Extremal Effective Field Theories*, JHEP 05 (2021) 280, [`arXiv:2011.02957`](https://arxiv.org/abs/2011.02957).
12. A. J. Tolley, Z.-Y. Wang, and S.-Y. Zhou, *New positivity bounds from full crossing symmetry*, JHEP 05 (2021) 255, [`arXiv:2011.02400`](https://arxiv.org/abs/2011.02400).
13. N. Arkani-Hamed, T.-C. Huang, and Y.-t. Huang, *The EFT-Hedron*, JHEP 05 (2021) 259, [`arXiv:2012.15849`](https://arxiv.org/abs/2012.15849).
14. S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, *AdS Bulk Locality from Sharp CFT Bounds*, JHEP 11 (2021) 164, [`arXiv:2106.10274`](https://arxiv.org/abs/2106.10274).
15. T. Grall and S. Melville, *Positivity Bounds without Boosts*, Phys. Rev. D 105, L121301 (2022), [`arXiv:2102.05683`](https://arxiv.org/abs/2102.05683).
16. S. Agui Salcedo, M. H. G. Lee, S. Melville, and E. Pajer, *The Analytic Wavefunction*, JHEP 06 (2023) 020, [`arXiv:2212.08009`](https://arxiv.org/abs/2212.08009).
17. D. Green, Y. Huang, C.-H. Shen, and D. Baumann, *Positivity from Cosmological Correlators*, JHEP 04 (2024) 034, [`arXiv:2310.02490`](https://arxiv.org/abs/2310.02490).
18. P. Chakraborty, T. Cohen, D. Green, and Y. Huang, *A Compact Story of Positivity in de Sitter* (2025), [`arXiv:2508.08359`](https://arxiv.org/abs/2508.08359).
19. P. Dey, Z. Huang, and A. Lipstein, *de Sitter locality from conformal field theory* (2025), [`arXiv:2508.15627`](https://arxiv.org/abs/2508.15627).
20. C. Chowdhury, S. Jazayeri, A. Lipstein, J. Marshall, J. Mei, and I. Sachs, *Cosmological Correlator Discontinuities from Scattering Amplitudes* (2026), [`arXiv:2602.03841`](https://arxiv.org/abs/2602.03841).
