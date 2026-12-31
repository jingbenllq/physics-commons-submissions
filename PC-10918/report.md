# Subtracted Crossing-Symmetric Four-Point Dispersion Relations, Curved-Space "dS EFThedron" Bounds, and Horizon-Scale Contact Trispectrum Exclusions in Exact $\mathrm{dS}_4$

**OpenRSI Physics Commons Problem:** [`PC-10918`](https://openrsi.foundation/openrsi-physics/commons/p/PC-010918/) — *Dispersion relations that bound interactions in cosmological effective field theory*  
**Claim Type:** `partial result` (exact $\mathrm{dS}_4$ crossing-symmetric 4-point contact EFT dispersion relations for **unitary heavy-exchange UV completions** across arbitrary even spins $J = 0, 2, 4, \dots$, curved-space null constraints & $H^2/\Lambda^2$-shifted "dS EFThedron" **numerical LP bounds over the sampled $\mathrm{dS}_4$ spectrum** under the principal-series gap $\mu \ge \mu_{\mathrm{gap}}$ with explicit operator-truncation error budgets, sampled-spectrum horizon-scale contact trispectrum exclusion islands, and leading weakly boost-broken EFT of Inflation slow-roll mapping; **an unconditional analytic proof of dual-functional positivity over un-sampled continuous $(\mu, J)$ in $bH > 0.05$, full Fronsdal-gap ($M_J \ge \Lambda$) $\bar{c}_{4,\max}^{\Box}$ optimization, non-perturbative $\mathrm{dS}_4$ QFTs with unsuppressed light-field loops, strong boost breaking $c_s \ll 1$, and dynamical massless graviton exchange are explicitly left OPEN**).  
**Contributor:** Jingben Liao (Huazhong University of Science and Technology, ORCID `0009-0008-2732-7720`)  
**Verification:** `verify_pc10918.py` — **11/11 PASS**, `EXIT=0` (`591.90 s`, verbatim stdout archived in `check_output.txt`, machine-readable snapshot in `pc10918_results.json`).

---

## Academic Status, Verification Tier & Defensive Scope (Non-Claims)

- **Not a Peer-Reviewed Journal Publication**: This document is a technical research submission prepared for OpenRSI Physics Commons (`Expert review` / automated verification is not equivalent to formal journal peer review).
- **Verification Rigor Separation**:
  1. **Exact Symbolic Algebra (Zero Error within Stated Assumptions)**: Exact $\mathrm{dS}_4$ covariant commutator & operator-ordering identities (including direct Poincaré $\mathrm{dS}_4$ mode & in-in IBP verification), direct 4D Poincaré $\mathrm{dS}_4$ Christoffel tensor verification of the spin-2 intertwiner & linearized Einstein gauge invariance, exact bulk $\mathrm{dS}_4$ Fierz–Pauli massive spin-2 propagator on conserved sources, exact Dolan–Osborn $\to$ Mellin Casimir operator, exact subtraction invariance through order 6 under arbitrary $\lambda_0 \varphi^4$ (including $N_4^{\mathrm{dS}}, N_5^{\mathrm{dS}}, N_6^{\mathrm{dS}}$), exact **6×6** bulk-to-Mellin contact mixing matrices $M_6(\Delta_\varphi, H^2)$ through 12-derivative order ($\mathcal{O}_{n+2,0}^{\Box}$ for $n=0\dots 4$ plus the complete-graph $K_4$ operator $\mathcal{O}_{6,1}^{K_4}$) for $\Delta_\varphi = 2$ and $\Delta_\phi = 3$, exact closed-form $J = 0, 2$ curvature shifts through $O(H^4/M^4)$ in both Mellin and bulk $\Box$-ordered bases, exact FLRW slow-roll commutator $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi$, and exact rational horizon-scale ($k_T = 4$) contact trispectrum templates for both conformal $\varphi$ and massless $\phi$.
  2. **High-Precision Arbitrary-Precision Numerics & Sampled-Spectrum Linear Programming**: Exact $O(K^2)$ upper-triangular monomial-basis `mpmath` $\mathrm{dS}_4$ Mack pole sums across **139** $\Delta_\varphi = 2$ and **56** $\Delta_\phi = 3$ states ($\mu \in [15, 150]$, $J \le 96$, zero Vandermonde loss, `0.00e+00` relative difference between 24 and 60 digits at both $(15, 6)$ and $(20, 32)$), exact $S^4$ 1-loop scalar bubble Källén–Lehmann verification ($I_{\mathrm{bub}}/I_{\mathrm{spec}} = 0.999999991$) and full-spectrum 1-loop integration including the $1.16\%$ sub-threshold de Sitter particle-creation tail, 38-digit 4-point cosmological bootstrap ODE optimal truncation comparing both Stokes ($\hat{F}_{\mathrm{part}}$) and physical Bunch–Davies folded-regular ($\hat{F}_{\mathrm{BD}}$) floors, and HiGHS **numerical LP bounds over the sampled $\mathrm{dS}_4$ spectrum** (under the principal-series gap $\mu \ge \mu_{\mathrm{gap}}$, plus a flat-space tail restricted to $M \ge \max(150H, 3\Lambda)$ and $bH = J/\mu \le 0.05$) accompanied by numerical dual-feasibility diagnostics ($\Phi_{\mathrm{diag}} \ge +2.2\times 10^{-6} > 0$, primal-dual gap $\le 5.0\times 10^{-6}$, low-spin continuous-$\mu$ Brent scans, and finite-$bH$ spot checks at $(80,18),(100,22),(150,10)$).
  3. **Scoped UV Class & Perturbative Truncation Boundaries**: The four-point dispersion relation and positivity $\rho_J(\mu) \ge 0$ are derived explicitly for **unitary heavy-exchange UV completions** in $\mathrm{dS}_4$ (tree-level heavy even-spin principal-series exchanges, Regge-bounded heavy towers obeying $\vert M(\hat{s},\hat{t})\vert = o(\vert\hat{s}\vert^2)$, and heavy-sector Källén–Lehmann loop/bubble exchanges with light-$\phi$ multi-particle loops suppressed). The curved-space EFThedron bounds hold strictly in the heavy-gap local EFT regime ($\Lambda/H \ge 15$ for $k \le 4$ contact operators, where non-perturbative $e^{-\pi\Lambda/H}$ cosmological collider effects remain subdominant below the locality truncation ceiling $N_* \lesssim \frac{\pi\Lambda}{2H\ln(2\Lambda/(3H))}$ of `arXiv:2612.35392`). The **6×6** bulk-to-Mellin inversion $M_6^{-1}$ is exact through **$O(H^4/\Lambda^4)$ on both $c_3^{\Box}/c_2^{\Box}$ and $c_4^{\Box}/c_2^{\Box}$** and through **$O(H^2/\Lambda^2)$ on $c_5^{\Box}/c_2^{\Box}$**, pushing truncation residuals to $O(H^6/\Lambda^6)$ (reducing the $J=0$ $c_4^{\Box}/c_2^{\Box}$ residual from `33.15% -> 2.68%` at $\Lambda/H = 15.07$, `7.95% -> 1.08%` at $20.06$, `0.90% -> 0.037%` at $30.04$, and `0.10% -> 0.001%` at $50.02$ for $\Delta_\varphi = 2$; and from `12.5% -> 0.71%` at $20.06$ and `1.10% -> 0.029%` at $30.04$ for $\Delta_\phi = 3$). For spinning $J \ge 2$ exchanges, the 12-derivative $y^2$-channel column of $M_6$ uses the canonical complete-graph operator $\mathcal{O}_{6,1}^{K_4}$, which introduces an explicitly tabulated $O(H^4/\Lambda^4)$ basis-convention shift relative to zeroing column 5's lower-degree mixing (e.g., $\bar{c}_{4,\max}^{\Box}$ shifts by `0.3147` at $\Lambda/H = 15.07$, `0.0713` at $20.06$, `0.0098` at $30.04$, and `0.0009` at $50.02$). The EFT of Inflation mapping holds strictly in the weakly boost-broken slow-roll regime $\alpha_{\mathrm{bb}} \equiv \bar{X}/\Lambda^4 \ll 1$ ($1 - c_s^2 \ll 1$).
- **Explicit Non-Claims (What Remains OPEN)**:
  - **Unconditional analytic proof of dual-functional positivity for all $(\mu, J)$**: An analytic proof that $\Phi_{\mathrm{dual}}(\mu, J) \ge 0$ holds everywhere across the un-sampled continuous finite-$bH$ curved-space wedge ($bH = J/\mu > 0.05$, $\mu \ge \mu_{\mathrm{gap}}$, $J \in 2\mathbb{Z}_{\ge 0}$) is **not** established here; all LP bounds and 2D outer islands are reported strictly as **numerical results over the sampled $\mathrm{dS}_4$ spectrum** (with numerical dual-feasibility diagnostics).
  - **Complete Fronsdal-gap ($M_J \ge \Lambda$) $\bar{c}_{4,\max}^{\Box}$ & 2D island optimization**: All primary bounds strictly impose the **principal-series gap $\mu \ge \mu_{\mathrm{gap}}$**. Under the weaker Fronsdal gap $M_J^2 = [\mu^2 + (J-\frac{1}{2})^2] H^2 \ge \Lambda^2$, high spins $J \ge \lceil \Lambda/H + \frac{1}{2}\rceil$ open all $\mu \ge 0$, widening $\bar{c}_{4,\max}^{\Box}$ significantly above the principal-series-gap bound (explicitly demonstrated at $\Lambda/H = 15.07$ in Section 4.1).
  - **Non-perturbative $\mathrm{dS}_4$ QFTs with unsuppressed light-field loops**: Running of light external fields in loops (continuous IR branch cuts down to $\mu = 0$, secular $\mathrm{dS}_4$ IR logarithms, and non-factorizing $s$-channel cuts) and dynamical graviton exchange (massless $t$-channel pole at $M_2 = 0$) are **not** covered.
  - **Strong boost breaking ($c_s \ll 1$ non-perturbative)**: When $\dot{\bar\phi} \gtrsim \Lambda^2$ ($\alpha_{\mathrm{bb}} \gtrsim 1$), the $\mathrm{dS}_4$-covariant UV completion breaks down and non-boost-invariant dispersive representations are required; this regime is **not** solved here.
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
1. **Module 1 (Exact $\mathrm{dS}_4$ Bulk Covariant & Mellin Subtracted 4-Point Dispersion Relations for Unitary Heavy-Exchange UV Completions)**: We derive both (i) exact bulk $\mathrm{dS}_4$ covariant operator-ordering identities ($+6 H^2$ for massless $\phi$, $+10 H^2$ for conformal $\varphi$), arbitrary-spin TT curvature shifts $M_{\mathrm{TT}, J}^2 - M_J^2 = (2 + 2J - J^2) H^2$, and the closed-form bulk $\mathrm{dS}_4$ Fierz–Pauli massive spin-2 propagator on conserved sources $T_{\mu\nu}$ (exhibiting exact Porrati vDVZ continuity, exact Higuchi pole at $M_2^2 = 2 H^2$, exact cancellation of the spurious pole at $\Box = M_2^2 - 6 H^2$, and a sharp local $\Box = 0$ convergence threshold $M_2^2 > 6 H^2$ strictly above the Higuchi bound); and (ii) a 3-step unitarity derivation of twice-subtracted fixed-$\hat{t}$ crossing-symmetric Mellin dispersion sum rules in exact $\mathrm{dS}_4$ ($\hat{s} + \hat{t} + \hat{u} = 0$) for **unitary heavy-exchange UV completions** (tree-level heavy even-spin principal-series exchanges, Regge-bounded heavy towers obeying $\vert M(\hat{s},\hat{t})\vert = o(\vert\hat{s}\vert^2)$, and heavy-sector Källén–Lehmann loop/bubble exchanges, $\rho_J(\mu) \ge 0$), explicitly projecting out arbitrary unfixed $\lambda_0 \varphi^4$ contact couplings.
2. **Module 2 (Sampled-Spectrum Curved-Space $\mathrm{dS}_4$ Crossing Null Constraints, Exact 6×6 Bulk-to-Mellin Map, Truncation Budget & 4-Point $N_*$ Floor)**: Using exact Dolan–Osborn Mellin Casimir recurrences and an exact $O(K^2)$ upper-triangular monomial-basis `mpmath` Mack pole solver up to $J = 96$ (139 $\Delta_\varphi = 2$ and 56 $\Delta_\phi = 3$ states), we derive exact curved-space crossing null constraints $N_4^{\mathrm{dS}} \equiv \tilde{g}_{2,2} - 3\tilde{g}_{4,0} = 0$, $N_5^{\mathrm{dS}} \equiv \tilde{g}_{2,3} - 2\tilde{g}_{4,1} = 0$, and $N_6^{\mathrm{dS}} \equiv \tilde{g}_{2,4} - \tilde{g}_{4,2} = 0$, compute exact closed-form $O(H^2/M^2)$ and $O(H^4/M^4)$ Mellin curvature shifts (including the exact linear-in-spin law $\Delta_{40}(\mathcal{J}^2) = \frac{236 - 56\mathcal{J}^2}{3}$ for $\Delta_\varphi = 2$ and $92 - 24\mathcal{J}^2$ for $\Delta_\phi = 3$), and **derive the exact 6×6 upper-triangular bulk-to-Mellin contact mixing matrix $M_6(\Delta_\varphi, H^2)$ through 12-derivative order** ($\mathcal{O}_{n+2,0}^{\Box}$ for $n=0\dots 4$ plus the unique complete-graph $K_4$ operator $\mathcal{O}_{6,1}^{K_4}$) connecting centered Mellin monomials to bulk Wilson coefficients. Inverting $M_6$ makes both $c_3^{\Box}/c_2^{\Box}$ and $c_4^{\Box}/c_2^{\Box}$ exact through $O(H^4/\Lambda^4)$: over the **sampled $\mathrm{dS}_4$ spectrum** under the **principal-series gap $\mu \ge \mu_{\mathrm{gap}}$** in the **true bulk $\Box$-ordered basis**, 100% of the $J=0$ shift cancels through $O(H^4/M^4)$ ($\bar{c}_{3,\max}^{\Box} = +1$ stays pinned), the lower bound $\bar{c}_{3,\min}^{\Box}$ **monotonically tightens** relative to flat space (`-3.53714` $\to$ `-3.50045` at $\Lambda/H = 30.04$ for $\Delta_\varphi = 2$; `-3.51266` for $\Delta_\phi = 3$, tightening further to `-3.42914` and `-3.44362` with $N_4+N_5+N_6$), and $\bar{c}_{4,\max}^{\Box}$ **widens above $+1$** driven by spinning $J = 2 + J_*$ horizon-peak exchange ($J_* \approx 1.4\text{--}1.6\,\mu$; refined from $M_4$'s `1.5037` to `1.2607` at $\Lambda/H=15.07$). Every numerical LP bound and 36-angle 2D outer polygon carries numerical dual-feasibility diagnostics ($\Phi_{\mathrm{diag}} > 0$, gap $\le 5.0\times 10^{-6}$ on the sampled grid + $bH \le 0.05$ flat tail) plus an explicit operator-truncation & $y^2$-basis error budget; we also explicitly show that under the weaker **Fronsdal gap $M_J \ge \Lambda$**, low-$\mu$ high-spin states ($J \ge \lceil \Lambda/H + \frac{1}{2}\rceil$) widen $\bar{c}_{4,\max}^{\Box}$ substantially (e.g., `1.37542` for $(15,2)+(5,16)$ and `1.41144` for $(15,2)+(0.5,16)$ at $\Lambda/H=15.07$). We confirm all four unitary $\mathrm{dS}_4$ UV models (including a full-spectrum $S^4$-verified 1-loop bubble) lie strictly inside both sampled-spectrum islands while four counterexamples are excluded, and verify on the exact 4-point bootstrap ODE both the Borel/Stokes floor ($\sim \pi/\cosh(\pi\mu)$) and the physical Bunch–Davies folded-regular collider floor ($\sim \mu^{3/2}\pi/\cosh(\pi\mu)$).
3. **Module 3 (Sampled-Spectrum Horizon-Scale $k_T \neq 0$ Contact Trispectrum Islands & Weakly Boost-Broken EFT of Inflation)**: Evaluating exact $\mathrm{dS}_4$ in-in time integrals (now through 10-derivative $\mathcal{O}_{5,0}^{\Box}$) across five 3D closed tetrahedral configurations at $k_T = 4$ for **both conformal $\varphi$ ($\Delta_\varphi = 2$) and massless shift-symmetric $\phi$ ($\Delta_\phi = 3$)**, we compute numerical LP linear-fractional shape ratios $(R_{\mathrm{Sq}}, R_{\mathrm{Rh}})$ over the sampled $\mathrm{dS}_4$ spectrum (with dual-feasibility diagnostics) and inflate every interval by both the $\mathcal{O}_{5,0}^{\Box}$ ($\vert\bar{c}_5^{\Box}\vert \le 10$) and propagated $M_6$ truncation/basis errors. Expanding the consistently normalized shift-symmetric EFT $\mathcal{L} = X + \frac{c_2}{\Lambda^4} X^2 + \frac{c_3}{\Lambda^6} X\Box X + \frac{c_4}{\Lambda^8} X\Box^2 X$ around a slow-roll background yields $c_s^{-2} - 1 = 4\alpha_{\mathrm{bb}}(c_2 + c_3 H^2/\Lambda^2) + O(\alpha_{\mathrm{bb}}^2)$, fixed Goldstone signs, exact background cancellation, and sampled-spectrum numerical LP (plus truncation-inflated) massless ($\Delta_\phi = 3$) bulk bounds on $c_3/c_2$.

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

### 3.2 Unitarity Derivation & Scoped Twice-Subtracted Fixed-$\hat{t}$ $\mathrm{dS}_4$ Dispersion Relation

We explicitly restrict the four-point dispersion theorem and positivity condition $\rho_J(\mu) \ge 0$ to **unitary heavy-exchange UV completions** in rigid $\mathrm{dS}_4$: (i) tree-level heavy even-spin principal-series exchanges ($J \in 2\mathbb{Z}_{\ge 0}$, $\Delta = \frac{3}{2} + i\mu$, $\mu \ge \mu_{\mathrm{gap}}$), (ii) Regge-bounded heavy towers obeying $\vert M(\hat{s},\hat{t})\vert = o(\vert\hat{s}\vert^2)$ as $\vert\hat{s}\vert \to \infty$ at fixed $\hat{t}$, and (iii) heavy-sector Källén–Lehmann loop/bubble exchanges with light-$\phi$ multi-particle loops suppressed. Within this class, the representation and sign $\rho_J(\mu) \ge 0$ follow in three steps:

1. **Step 1 — $S^4/\mathrm{dS}_4$ Hilbert-Space Unitarity $\implies \rho_J(\mu) \ge 0$**: Any heavy sector coupled linearly via $\sum_J g_J \varphi \mathcal{O}_J^{\mathrm{UV}}$ (elementary spin-$J$ fields or heavy-sector composite/bubble operators such as $\chi^2$) admits a two-point function expanded over $SO(1,4)$ unitary irreducible representations (`arXiv:2108.01695`, `arXiv:2306.00090`). Positive-definiteness of the $\mathrm{dS}_4$ Hilbert-space inner product enforces a nonnegative Källén–Lehmann spectral density $\rho_J(\mu) = \sum_n \vert\langle \mu, J; n \vert \mathcal{O}_J^{\mathrm{UV}} \vert \Omega \rangle\vert^2 \ge 0$ supported on the principal series $\Delta = \frac{3}{2} + i\mu$ ($\mu \ge \mu_{\mathrm{gap}}$) for even spin $J \in 2\mathbb{Z}_{\ge 0}$ (explicitly verified against direct $S^4$ integration for the 1-loop heavy bubble in Check 7, $I_{\mathrm{bub}}/I_{\mathrm{spec}} = 0.999999991$).
2. **Step 2 — Shadow-Symmetric Mellin Exchange Kernel & Positive-Sign Proof**: Inserting this spectral decomposition into the $s$-, $t$-, and $u$-channel heavy-exchange four-point function maps each $(\mu, J)$ state via the shadow-symmetric $S^4 \leftrightarrow \mathrm{EAdS}_4$ Mellin kernel (`arXiv:1907.01143`, `arXiv:2108.01695`) onto the pure $O(1/\vert s_M\vert)$ Mack pole sum $M_{\Delta, J}^{(s)}(s_M, t_M) = S_{\Delta, J}^{-1} \sum_{m=0}^\infty \frac{Q_{J, m}^{(\Delta)}(t_M)}{s_M - (\Delta - J + 2m)}$ with exact Gauss normalization $S_{\Delta, J} = \frac{\Gamma(\Delta - \frac{1}{2})\Gamma(2\Delta_\varphi + J - \frac{3}{2})}{\Gamma(\frac{\Delta + J}{2} + \Delta_\varphi - \frac{3}{2})^2}$. The **positive sign** of every partial wave is fixed independently in three ways: (a) the $J=0$ bulk Casimir Green's function $(\widehat{\mathcal{C}}_2^{(s)} + M_0^2)M_{\mu,0}^{(s),\mathrm{dS}} = +1$ (Check 3); (b) the bulk Fierz–Pauli $J=2$ exchange sign on conserved sources (Check 2); and (c) the large-$\mu$ ($\mu = 150$) optical-theorem limit matching the positive-norm flat-space Legendre kernel $+\frac{P_J(1+2t/M^2)}{M^2-s}$ across **all even spins $J = 0, 2, \dots, 12$** (`g2 > 0` and `c2 > 0` verified in Check 5, max ratio diff `1.23e-01`).
3. **Step 3 — Twice-Subtracted Fixed-$\hat{t}$ Cauchy Contour Deformation**: For any heavy-exchange amplitude satisfying $\vert M(\hat{s}, \hat{t})\vert = o(\vert\hat{s}\vert^2)$ at fixed $\hat{t}$, Cauchy's theorem on $\oint \frac{d\hat{s}'}{2\pi i} \frac{M(\hat{s}', \hat{t})}{\hat{s}'^2(\hat{s}' - \hat{s})}$ drops the arc at infinity, picks up the $s$- and $u$-channel principal-series pole strips $s_M = \frac{3}{2} \pm i\mu - J + 2m$, and assigns zero $\hat{s}'$-residue to fixed-$\hat{t}$ $t$-channel poles. Scalar ($J=0$) and 1-loop bubble exchanges satisfy $\vert M\vert = O(\vert\hat{s}\vert^{-1}) = o(\vert\hat{s}\vert^2)$ unconditionally (verified numerically via the exact ${}_3F_2$ solution in Check 5: $\vert s\, M(s)\vert = [0.31817, 0.32892, 0.33214] \to 1/3$ at $s = (1000, 4000, 16000)$). This yields the **twice-subtracted fixed-$\hat{t}$ $\mathrm{dS}_4$ dispersion relation**:

$$
M(\hat{s}, \hat{t}) = c_0(\hat{t}) + c_1(\hat{t})\,\hat{s} + \sum_{J \in 2\mathbb{Z}_{\ge 0}} \int_{\mu_{\mathrm{gap}}}^{\infty} d\mu\, \rho_J(\mu)\, \mathcal{K}_{\mu, J}^{\mathrm{dS}}(\hat{s}, \hat{t}), \qquad \rho_J(\mu) \ge 0,
$$

where $\mathcal{K}_{\mu, J}^{\mathrm{dS}}(\hat{s}, \hat{t}) \equiv \big[M_{\mu, J}^{(s),\,\mathrm{dS}}(\hat{s}, \hat{t}) + M_{\mu, J}^{(s),\,\mathrm{dS}}(-\hat{s}-\hat{t}, \hat{t})\big]_{\deg_{\hat{s}} \ge 2}$. Expanding $M(\hat{s}, \hat{t}) = \sum_{k, q} P_{k+q} \tilde{g}_{k, q} \hat{s}^k \hat{t}^q$, **every coefficient with $k \ge 2$ eliminates $\tilde{\lambda}_0 \varphi^4$ and the arbitrary subtraction functions $c_0(\hat{t}), c_1(\hat{t})$ identically** (Check 5):

$$
\tilde{g}_{k, q} = \sum_{J \in 2\mathbb{Z}_{\ge 0}} \int_{\mu_{\mathrm{gap}}}^{\infty} d\mu\, \rho_J(\mu)\, \alpha_{k, q}^{\mathrm{dS}}(\mu, J) \qquad (k \ge 2,\; q \ge 0),
$$

with $\tilde{g}_{2,0} = \tilde{g}_2$, $\tilde{g}_{2,1} = -\tilde{g}_3$, $\tilde{g}_{4,0} = \tilde{g}_4$, $\tilde{g}_{3,1} = 2\tilde{g}_4$, $\tilde{g}_{6,0} = \tilde{g}_{6,0}$, $\tilde{g}_{5,1} = 3\tilde{g}_{6,0}$, $\tilde{g}_{4,2} - 6\tilde{g}_{6,0} = \tilde{g}_{6,1}$ (with $\hat{s} \leftrightarrow \hat{u}$ relations verified to `0.00e+00` at degree 4 and `6.58e-16` at degree 6 across **139** exact `mpmath` states in Check 4), and full $s \leftrightarrow t$ crossing yielding the **exact curved-space $\mathrm{dS}_4$ crossing null constraints** valid at all $H/\Lambda$ (Check 5):

$$
N_4^{\mathrm{dS}} \equiv \tilde{g}_{2,2} - 3\tilde{g}_{4,0} = 0, \qquad N_5^{\mathrm{dS}} \equiv \tilde{g}_{2,3} - 2\tilde{g}_{4,1} = 0, \qquad N_6^{\mathrm{dS}} \equiv \tilde{g}_{2,4} - \tilde{g}_{4,2} = 0.
$$

*Explicit Boundary*: Deriving the same dispersion representation and positivity non-perturbatively for general $\mathrm{dS}_4$ QFTs with **unsuppressed light-$\phi$ multi-particle loops** (continuous branch cuts down to $\mu = 0$ and non-factorizing $s$-channel cuts) is **not** claimed here and remains **OPEN**.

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

Crucially, at large spin $J$, the curvature expansion parameter is $(b H)^2 = \mathcal{J}^2 H^2/M^2$ (squared impact parameter in Hubble units). Replacing the dense Vandermonde LU solver with an **exact $O(K^2)$ upper-triangular monomial-basis Casimir solver** eliminates numerical ill-conditioning at high spin (`0.00e+00` relative difference between 24 and 60 digits at both $(15, 6)$ and $(20, 32)$, Check 4). Non-perturbative `mpmath` audits across **139** exact $\Delta_\varphi = 2$ states ($\mu \in [15, 150]$, $J \le 96$) and **56** $\Delta_\phi = 3$ states ($\mu \in [20, 65.94]$, $J \le 92$) confirm $\alpha_{2,0}^{\mathrm{dS}}(\mu, J) > 0$ and $c_2^{\Box} > 0$ strictly for every state, $N_4^{\mathrm{dS}}(\mu, 0) = 0$ to $5.46\times 10^{-16}$, $N_6^{\mathrm{dS}}(\mu, 0) = 0$ to `0.00e+00`, $N_4^{\mathrm{dS}} < 0$ ($J=2$) and $> 0$ ($J \ge 4$), and $N_6^{\mathrm{dS}} < 0$ ($J=2$) and $> 0$ ($J \ge 6$). At fixed $\mu$, the bulk $N_4=0$ $(2, J)$ mixture for $\bar{c}_4^{\Box}$ peaks smoothly at the horizon-impact-parameter spin $J_* \approx 1.4\text{--}1.6\,\mu$ ($J_* = 20$ at $\mu=15 \to 1.26069$; $28$ at $\mu=20 \to 1.12841$; $46$ at $\mu=30 \to 1.05779$; $80$ at $\mu=50 \to 1.02053$ for $\Delta_\varphi=2$; $24$ at $\mu=20 \to 1.10122$, $42$ at $\mu=30 \to 1.04262$ for $\Delta_\phi=3$) and decays **strictly monotonically** toward $0^+$ for all $J > J_*$ (Check 4). At $\mu = 30, J = 2$, exact degree-6 Mellin series $M^6 \tilde{g}_{6,0}/\tilde{g}_{2,0} = 1 - \frac{88}{3}\varepsilon$, $M^6 \tilde{g}_{6,1}/\tilde{g}_{2,0} = -\frac{15}{2} - 974\varepsilon$, and $M^6 N_6^{\mathrm{dS}}/\tilde{g}_{2,0} = -3 - 310\varepsilon$ complement the degree-4 checks. Under $\mathrm{EAdS}_4 \leftrightarrow \mathrm{dS}_4$ analytic continuation ($R_{\mathrm{AdS}}^{-2} \to -H^2$), every odd power of curvature reverses sign relative to `arXiv:2106.10274`.

### 3.4 Exact 6×6 Bulk-to-Mellin Contact Mixing Matrix (Through 12-Derivative Order) & True Bulk Shifts (Checks 3–4, 11)

Up to 10-derivative order ($k \le 5$), there is a unique crossing-symmetric bulk contact operator at each order: $\mathcal{O}_{2+n}^{\Box} = \frac{1}{4}(\nabla\phi)^2 \Box^n ((\nabla\phi)^2)$ ($n = 0, 1, 2, 3$). At **12-derivative order ($k = 6$)**, the $S_3$-invariant Mellin space is **two-dimensional**, spanned by $(x^3, y^2)$ with $\tilde{g}_{6,0} = a_{6,0}/P_6$ and $\tilde{g}_{6,1} = (a_{4,2} - 6 a_{6,0})/P_6$. We extend the bulk basis to two linearly independent, manifestly shift-symmetric, $S_4$-symmetric 12-derivative operators:
1. $\mathcal{O}_{6,0}^{\Box} = \frac{1}{4}(\nabla\phi)^2 \Box^4 ((\nabla\phi)^2)$ ($n = 4$ extension of the $\Box$-ordered tower, flat limit $\hat{s}^6+\hat{t}^6+\hat{u}^6 = 2 x^3 + 3 y^2$);
2. $\mathcal{O}_{6,1}^{K_4} = 64\,(\nabla_{(\mu}\nabla_\nu\nabla_{\rho)}\phi)(\nabla^{(\mu}\nabla_\alpha\nabla_{\beta)}\phi)(\nabla^{(\nu}\nabla^\alpha\nabla_{\gamma)}\phi)(\nabla^{(\rho}\nabla^\beta\nabla^{\gamma)}\phi)$ (the unique complete-graph $K_4$ totally symmetrized third-covariant-derivative contraction, exact $S_3$-symmetric in Mellin space with flat limit $y^2$ and zero mixing into $x^3$).

Evaluating the exact SymPy embedding-space contraction (self-tested against Check 1's identity $\mathcal{O}_{3,0}^{\Box} - \widetilde{\mathcal{O}}_{3,0} = \kappa H^2 \mathcal{O}_{2,0}$ to residual `0`) together with the on-shell $\Box$-ordered identity $(\nabla\phi)^2 = \frac{1}{2}(\Box - 2 m_{\mathrm{ext}}^2)(\phi^2)$ yields the **exact 6×6 upper-triangular bulk-to-Mellin contact mixing matrices** $M_6(\Delta_\varphi, H^2)$ ($\det M_6 = 120$, mapping $(c_2^{\Box}, c_3^{\Box}, c_4^{\Box}, c_5^{\Box}, c_{6,0}^{\Box}, c_{6,1}^{K_4}) \mapsto (\tilde{g}_2, \tilde{g}_3, \tilde{g}_4, \tilde{g}_5, \tilde{g}_{6,0}, \tilde{g}_{6,1})$ in units $H = 1$, Check 3):

$$
M_6(\Delta_\varphi = 2) = \begin{pmatrix} 2 & 40 & 1936 & \frac{365920}{3} & 10118080 & \frac{17211904}{27} \\ 0 & 3 & 152 & \frac{33608}{3} & \frac{3125216}{3} & \frac{661376}{9} \\ 0 & 0 & 2 & \frac{592}{3} & 22256 & \frac{12080}{9} \\ 0 & 0 & 0 & 5 & 840 & \frac{200}{3} \\ 0 & 0 & 0 & 0 & 2 & 0 \\ 0 & 0 & 0 & 0 & 3 & 1 \end{pmatrix},
$$

$$
M_6(\Delta_\phi = 3) = \begin{pmatrix} 2 & 56 & 4176 & 364960 & 41550976 & \frac{72563168}{27} \\ 0 & 3 & 192 & 20376 & 2573376 & \frac{586960}{3} \\ 0 & 0 & 2 & 240 & 36544 & \frac{19720}{9} \\ 0 & 0 & 0 & 5 & 1000 & \frac{248}{3} \\ 0 & 0 & 0 & 0 & 2 & 0 \\ 0 & 0 & 0 & 0 & 3 & 1 \end{pmatrix}.
$$

Inverting $M_6$ is **exact through $O(H^4/\Lambda^4)$ on both $c_3^{\Box}/c_2^{\Box}$ and $c_4^{\Box}/c_2^{\Box}$** and through $O(H^2/\Lambda^2)$ on $c_5^{\Box}/c_2^{\Box}$ (pushing truncation residuals down to $O(H^6/\Lambda^6)$). Three sharp physical consequences follow immediately (verified symbolically in Check 3 and numerically in Checks 4 & 11):
1. **Exact $J = 0$ Bulk Cancellation Through $O(H^4/M^4)$**: Inverting $M_6$ cancels **100%** of the $J=0$ Mellin shifts through $O(\varepsilon^2)$ for both $\Delta_\varphi = 2$ and $\Delta_\phi = 3$: $M^2 c_3^{\Box}/c_2^{\Box} = 1$, $M^4 c_4^{\Box}/c_2^{\Box} = 1$, $M^6 c_5^{\Box}/c_2^{\Box} = 1 + O(\varepsilon^2)$, $M^8 c_{6,0}^{\Box}/c_2^{\Box} = 1$, and $M^8 c_{6,1}^{K_4}/c_2^{\Box} = 0$. Numerically, the $J=0$ $M^4 c_4^{\Box}/c_2^{\Box}$ residual drops by **12×–38×** relative to $M_4^{-1}$:
   - $\Delta_\varphi = 2$: $\mu = 15$: `0.6685 -> 0.9732` (`33.1% -> 2.7%`); $\mu = 30$: `0.99101 -> 1.000367` (`0.90% -> 0.037%`, with $M^2 c_3^{\Box}/c_2^{\Box} = 1.000004$).
   - $\Delta_\phi = 3$: $\mu = 20$: `0.8749 -> 0.9929` (`12.5% -> 0.71%`); $\mu = 30$: `0.98904 -> 0.99971` (`1.10% -> 0.029%`).
2. **Intrinsic Bulk Spin-2 Shifts Through $O(H^4/M^4)$**: For $J = 2$ ($\Delta_\varphi = 2$), $M_6^{-1}$ removes the $+6152\varepsilon^2$ truncation artifact present in $M_4^{-1}$ (`106748/15`), yielding a **7.4× smaller** $O(\varepsilon^2)$ term that matches non-perturbative `mpmath` at $\mu = 30$ to `1.5e-4`:

$$
M^2 \frac{c_3^{\Box}}{c_2^{\Box}}\Big|_{J=2} = -3 - \frac{70}{3}\varepsilon + \frac{17524}{15}\varepsilon^2, \qquad M^4 \frac{c_4^{\Box}}{c_2^{\Box}}\Big|_{J=2} = 1 + \frac{224}{5}\varepsilon + \frac{14468}{15}\varepsilon^2 \quad (\text{vs } M_4^{-1}:\; \frac{106748}{15}\varepsilon^2),
$$

with $M^6 c_5^{\Box}/c_2^{\Box} = -\frac{7}{5} - \frac{178}{5}\varepsilon$ (`-1.4230` vs `-1.4395` at $\mu=30$), $M^8 c_{6,0}^{\Box}/c_2^{\Box} = 1$, and $M^8 c_{6,1}^{K_4}/c_2^{\Box} = -18$.
3. **12-Derivative Operator-Ordering Transparency**: While $J=0$ cancellation is independent of $\mathcal{O}_{6,1}^{K_4}$ (since $c_{6,1}^{K_4} = 0$ for $J=0$), for spinning $J \ge 2$ exchanges the $O(H^4/\Lambda^4)$ shift depends on the chosen 12-derivative $y^2$ operator convention (e.g., zeroing column 5's lower-degree mixing entries moves $\bar{c}_{4,\max}^{\Box}$ from `1.2598` to `1.5650` at $\Lambda/H=15.07$ and from `1.0565` to `1.0676` at $30.04$).

---

## 4. Curved-Space "dS EFThedron" Two-Sided Bounds, UV Models & 4-Point Locality Ceiling (Checks 6–8, 11)

### 4.1 Sampled-Spectrum Numerical LP Bounds, Dual-Feasibility Diagnostics & Operator-Truncation Error Budget

Imposing unitarity ($\rho_J(\mu) \ge 0$), normalization, the **principal-series mass gap $\mu \ge \mu_{\mathrm{gap}} = \sqrt{\Lambda^2/H^2 - 9/4}$**, and exact curved-space crossing null constraints $N_4^{\mathrm{dS}} = 0$ (plus $N_4^{\mathrm{dS}} = N_5^{\mathrm{dS}} = 0$ and $N_4^{\mathrm{dS}} = N_5^{\mathrm{dS}} = N_6^{\mathrm{dS}} = 0$) defines convex linear programs over our expanded exact $O(K^2)$ $\mathrm{dS}_4$ Mack spectral basis (**139** $\Delta_\varphi = 2$ states including continuum $J=4$ optima $\mu_* \approx 1.3\mu_{\mathrm{gap}}$, horizon-peak spins $J_* = 20, 28, 46, 80$ and post-peak spins up to $J = 96$, intermediate finite-$bH$ states $(80,18),(100,22),(150,10)$, and sampled Fronsdal boundary states; **56** $\Delta_\phi = 3$ states up to $J = 92$), patched onto an asymptotic flat-space tail restricted to $\mu \ge \max(150, 3\mu_{\mathrm{gap}})$ and $bH = J/\mu \le 0.05$. **All numbers below are numerical LP results over the sampled $\mathrm{dS}_4$ spectrum** (with numerical dual-feasibility diagnostics: primal-dual gap `5.0e-6`, `min Phi_diag >= +2.2e-6`, `flat_asymp_ok = True` on $bH \le 0.05$, Checks 6 & 11; an unconditional analytic proof for all continuous $(\mu, J)$ in $bH > 0.05$ remains OPEN):

| Mass Gap $\Lambda/H$ ($\Delta_\varphi$) | Mellin $\bar{g}_3$ ($N_4$) | Mellin $\bar{g}_{4,\max}$ | **Bulk $M_6$ $\bar{c}_3^{\Box}$ ($N_4$)** | **Bulk $\bar{c}_{4,\max}^{\Box}$ ($M_4$, pure)** | $\bar{c}_{3,\min}^{\Box}$ ($N_4+5+6$) | Fronsdal $\bar{c}_{3,\min}^{\Box}$ (sampled) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $15.07$ ($\Delta_\varphi = 2$) | $[-6.92720, +1.82749]$ | $1.73763$ | $[-3.40812, +0.99981]$ | $1.2607$ ($1.5037$, $1.5754$) | $-3.36033$ | $-3.40812$ |
| $20.06$ ($\Delta_\varphi = 2$) | $[-6.06211, +1.64205]$ | $1.28275$ | $[-3.45864, +1.00027]$ | $1.1284$ ($1.1868$, $1.1997$) | $-3.39895$ | $-3.45864$ |
| $30.04$ ($\Delta_\varphi = 2$) | $[-5.60919, +1.55547]$ | $1.09971$ | $[-3.50045, +1.00001]$ | $1.0578$ ($1.0620$, $1.0676$) | $-3.42914$ | $-3.50045$ |
| $50.02$ ($\Delta_\varphi = 2$) | $[-5.41048, +1.51893]$ | $1.03289$ | $[-3.52385, +1.00001]$ | $1.0205$ ($1.0207$, $1.0215$) | $-3.44574$ | $-3.52385$ |
| $\infty$ (Flat, `2011.02957`) | $[-5.30572, +1.50000]$ | $1.00000$ | $[-3.53714, +1.00000]$ | $1.0000$ ($1.0000$, $1.0000$) | $-3.45464$ | $-3.53714$ |
| $20.06$ ($\Delta_\phi = 3$, massless) | $[-6.65583, +1.69090]$ | $1.40184$ | $[-3.48586, +1.00133]$ | $1.10123$ | $-3.43014$ | — |
| $30.04$ ($\Delta_\phi = 3$, massless) | $[-5.80777, +1.56793]$ | $1.12312$ | $[-3.51266, +1.00003]$ | $1.04262$ | $-3.44362$ | — |
| $50.02$ ($\Delta_\phi = 3$, massless) | $[-5.47377, +1.52252]$ | $1.03912$ | $[-3.52827, +1.00001]$ | $1.01508$ | $-3.45109$ | — |

**Principal-Series Gap ($\mu \ge \mu_{\mathrm{gap}}$) vs. Fronsdal Gap ($M_J \ge \Lambda$, Check 6)**: All primary bounds and 2D islands above strictly impose the **principal-series gap $\mu \ge \mu_{\mathrm{gap}}$**. Under the weaker Fronsdal mass gap $M_J^2/H^2 = \mu^2 + (J - \frac{1}{2})^2 \ge \Lambda^2/H^2$, high spins $J \ge \lceil \Lambda/H + \frac{1}{2}\rceil$ ($J \ge 16$ at $\Lambda/H = 15.07$) satisfy the gap for **all $\mu \ge 0$**. Explicitly evaluating two such allowed low-$\mu$ high-spin mixtures with $(15, 2)$ at $\Lambda/H = 15.07$ ($N_4 = 0$, bulk $M_6^{-1}$) yields:
- $(15, 2) + (5, 16)$: $\bar{c}_3^{\Box} = -3.12952$, **$\bar{c}_4^{\Box} = 1.37542 > 1.26070$**;
- $(15, 2) + (0.5, 16)$: $\bar{c}_3^{\Box} = -3.13124$, **$\bar{c}_4^{\Box} = 1.41144 > 1.26070$**.

Thus, **$\bar{c}_{4,\max}^{\Box}$ (and the upper 2D island boundary) is NOT invariant under the Fronsdal gap** — it widens substantially once $J \ge \lceil \Lambda/H + \frac{1}{2}\rceil$ opens $\mu \to 0^+$ (sampled Fronsdal LP gives $\bar{c}_{4,\max}^{\Box} = 1.41144$, while $\bar{c}_{3,\min}^{\Box}$ remains $-3.40812$ on the sampled Fronsdal pool because its minimizer $(19.29, 4)$ sits above $\mu_{\mathrm{gap}}$). Complete optimization over all low-$\mu$ Fronsdal-gap states is left explicitly OPEN.

**Resolution of the Two $\Lambda/H = 15.07$ Principal-Series-Gap Test Mixtures (Check 4)**: Using exact `dS4_mack_exact`, the positive $N_4 = 0$ mixture of $(15, 2)$ and $(19.5, 4)$ gives $\bar{c}_3^{\Box} = -3.42149$ ($M_4^{-1}$) and $-3.40794$ ($M_6^{-1}$), and the mixture of $(15, 2)$ and $(15, 14)$ gives $\bar{c}_4^{\Box} = 1.50211$ ($M_4^{-1}$) and $1.25678$ ($M_6^{-1}$). Including the continuum $J=4$ optimum ($\mu_* = 19.29$) and the horizon-peak spin ($J_* = 20$) in the sampled-spectrum LP ensures that **both** mixtures satisfy the numerical LP bounds (`-3.40794 > -3.40812` and `1.25678 < 1.26070` under $M_6^{-1}$; likewise `-3.42149 > -3.42169` and `1.50211 < 1.50371` under $M_4^{-1}$).

**Sampled-Spectrum Dual-Feasibility Diagnostic Table ($\Delta_\varphi = 2$, $\Phi_{\mathrm{diag}} = \pm\mathcal{O} - y_0^{\mathrm{LP}} x_2 - \lambda_4 N_4 \ge +2.2\times 10^{-6}$ on sampled states, Check 6)**:

| $\Lambda/H$ | Functional | $B_{\mathrm{LP}}$ | $\lambda_4$ ($\le 0$) | Gap | $\min \Phi_{\mathrm{diag}}$ | Active States $(\mu, J, w)$ | `flat_ok` ($bH\le 0.05$) |
| :---: | :--- | :---: | :---: | :---: | :---: | :--- | :---: |
| $15.07$ | Bulk $\bar{c}_{3,\min}^{\Box}$ | $-3.40812$ | $-0.05716$ | `5.0e-06` | `+2.2e-06` | $(15.0,2,0.8702),\,(19.29,4,0.1298)$ | `True` |
| $15.07$ | Bulk $\bar{c}_{4,\max}^{\Box}$ | $+1.26070$ | $-0.00486$ | `5.0e-06` | `+2.2e-06` | $(15.0,2,0.9943),\,(15.0,20,0.0057)$ | `True` |
| $15.07$ | Mellin $\bar{g}_{3,\min}$ | $-6.92720$ | $-0.25197$ | `5.0e-06` | `+5.0e-06` | $(15.0,2,0.8962),\,(19.75,4,0.1038)$ | `True` |
| $20.06$ | Bulk $\bar{c}_{3,\min}^{\Box}$ | $-3.45864$ | $-0.07054$ | `5.0e-06` | `+2.2e-06` | $(20.0,2,0.8689),\,(26.05,4,0.1311)$ | `True` |
| $20.06$ | Bulk $\bar{c}_{4,\max}^{\Box}$ | $+1.12841$ | $-0.00279$ | `5.0e-06` | `+2.2e-06` | $(20.0,2,0.9983),\,(20.0,28,0.0017)$ | `True` |
| $30.04$ | Bulk $\bar{c}_{3,\min}^{\Box}$ | $-3.50045$ | $-0.08085$ | `5.0e-06` | `+2.2e-06` | $(30.0,2,0.8682),\,(39.39,4,0.1318)$ | `True` |
| $30.04$ | Bulk $\bar{c}_{4,\max}^{\Box}$ | $+1.05780$ | $-0.00121$ | `5.0e-06` | `+2.2e-06` | $(30.0,2,0.9997),\,(30.0,46,0.0003)$ | `True` |
| $50.02$ | Bulk $\bar{c}_{3,\min}^{\Box}$ | $-3.52385$ | $-0.08639$ | `5.0e-06` | `+2.2e-06` | $(50.0,2,0.8681),\,(65.89,4,0.1319)$ | `True` |
| $50.02$ | Bulk $\bar{c}_{4,\max}^{\Box}$ | $+1.02054$ | $-0.00042$ | `5.0e-06` | `+2.2e-06` | $(50.0,2,1.0000),\,(50.0,80,0.0000)$ | `True` |

All upper bounds ($\bar{c}_{3,\max}^{\Box}$, $\bar{g}_{3,\max}$, $\bar{g}_{4,\max}$) are saturated at $J=0$ with $\lambda_4 \le 0$ (`0.00000` to `-0.00002`). All four 36-angle 2D outer LP polygons (`m30, b30, b20, b15`) satisfy `max_dual_gap = 5.00e-06` and `min_phi_diag > 0` on the sampled spectrum.

**Four-Part Numerical Positivity Diagnostic (Scope: Sampled Grid + $bH \le 0.05$ Flat Tail; Full $bH > 0.05$ Proof OPEN)**:
1. **Dense exact $O(K^2)$ sampled grid past the horizon peak**: Covers $J \le 96$ past $J_* \approx 1.4\text{--}1.6\,\mu$, verifying strict post-peak monotonic decay of $c_4/c_2 \to 0^+$ while $n_4/c_2$ grows monotonically on all sampled $\mu$.
2. **Continuous-$\mu$ Brent cutting-plane refinement on low spins**: Minimizes $\Phi(\mu, J)$ continuously over $\mu$ for low active spins ($J = 2, 4, 6$), adding any violating point as a cut until $\Phi_{\mathrm{diag}} > 0$ on the scanned intervals.
3. **Analytic flat-space continuum check restricted to $bH \le 0.05$ & large-$J$ envelope**: For $M \ge \max(150H, 3\Lambda)$ and $bH \le 0.05$, `audit_flat_quadratic_positivity` verifies $\Phi^{\mathrm{flat}}(u, j) \ge 0$ analytically in $u$ with the exact large-$J$ cone condition $c_2 = -\lambda_4/4 \ge 0$. Moreover, taking $J \to \infty$ with $\xi = \mathcal{J}^2 u > 0$ ($u \to 0$) in flat space yields the exact closed-form envelope:

$$
\bar{c}_3^{\mathrm{flat}}(J \to \infty) = -3 - \frac{2\xi - 9}{\frac{1}{4}\xi^2 + 3} \ge -3.39297 > -3.40812 \qquad \left(\xi_* = \frac{9 + \sqrt{129}}{2} \approx 10.1789\right),
$$

explaining why in flat space only $J = 4$ (whose $N_4$ carries the suppression factor $1 - 8/\mathcal{J}^2 = 3/5$, giving $\mu_*/\Lambda \approx 1.3203$ and $\bar{c}_{3,\min}^{\mathrm{flat}} = -3.53750$) saturates $\bar{c}_{3,\min}^{\Box}$.
4. **Finite-$bH$ curved-space spot checks**: Along the critical eikonal ray $bH \approx \sqrt{\xi_*}/(\Lambda/H)$, $bH$ remains $O(0.22)$ at $\Lambda/H = 15.07$ even as $\mu \to \infty$ (where naive flat-space $\Phi_{\mathrm{flat}}$ omits $O((bH)^2)$ curvature shifts). Spot checks in exact $\mathrm{dS}_4$ yield $\Phi_{\mathrm{dS}}(80, 18) = +0.92986 > 0$ and $\Phi_{\mathrm{dS}}(100, 22) = +0.83805 > 0$ at $\Lambda/H = 15.07$, and $\Phi_{\mathrm{dS}}(150, 10) = +0.85129 > 0$ at $bH = 0.067$ for $\Lambda/H = 50.02$. *This verifies positivity at the probed states; an analytic proof covering all un-sampled continuous $(\mu, J)$ in the wedge $bH > 0.05$ is left OPEN.*

**Operator-Truncation & Basis-Sensitivity Error Budget ($\Delta_\varphi = 2$ and $\Delta_\phi = 3$, Checks 6 & 11)**:

| Mass Gap $\Lambda/H$ | Mellin Trunc. | $J=0$ $c_3^{\Box}$ Err ($M_6$) | $J=0$ $c_4^{\Box}$ Err ($M_4 \to M_6$) | $\bar{c}_{3,\min}^{\Box}$ ($M_6 - M_4$) | $\bar{c}_{3,\min}^{\Box}$ ($y^2$-shift) | $J\ge 2$ $\bar{c}_{4,\max}^{\Box}$ ($y^2$-shift) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $15.07$ ($\Delta_\varphi=2$) | $0$ (exact) | `1.92e-04` | `33.15% -> 2.678%` | `0.01357` | `0.01349` | `0.3147` |
| $20.06$ ($\Delta_\varphi=2$) | $0$ (exact) | `2.66e-04` | `7.95% -> 1.080%` | `0.00193` | `0.00191` | `0.0713` |
| $30.04$ ($\Delta_\varphi=2$) | $0$ (exact) | `4.34e-06` | `0.90% -> 0.037%` | `0.00015` | `0.00015` | `0.0098` |
| $50.02$ ($\Delta_\varphi=2$) | $0$ (exact) | `6.29e-08` | `0.10% -> 0.001%` | `0.00000` | `0.00000` | `0.0009` |
| $30.04$ ($\Delta_\phi=3$) | $0$ (exact) | `2.29e-05` | `1.10% -> 0.029%` | `0.00032` | `0.00019` | — |

In flat space, $2\bar{g}_3 \in [-10.6114, +3.0000]$ ($\bar{c}_3^{\Box} \in [-3.53714, +1.00000]$) reproduces Caron-Huot & Van Duong (`arXiv:2011.02957`) and Tolley, Wang & Zhou (`arXiv:2011.02400`) to five digits. At finite $H/\Lambda$, **operator ordering governs the sign of the $O(H^2/\Lambda^2)$ shift**: Mellin-monomial bounds widen symmetrically with zero truncation error; bulk $\Box$-ordered bounds ($M_6^{-1}$) under $\mu \ge \mu_{\mathrm{gap}}$ pin $\bar{c}_{3,\max}^{\Box} = +1$, monotonically tighten $\bar{c}_{3,\min}^{\Box}$, and widen $\bar{c}_{4,\max}^{\Box} > +1$ via spinning $J = 2 + J_*$ exchange; and the bulk symmetric-contracted basis ($\kappa = 6$ massless / $10$ conformal) shifts $\bar{c}_{3,\max}^{\mathrm{sym}} = 1 - \kappa H^2/\Lambda^2$ downward (`[-3.59668, +0.99342]` at $\Lambda/H = 30.04$ for $\Delta_\phi = 3$).

![Curved-space bulk dS_4 EFThedron islands, bulk Fierz-Pauli spin-2 thresholds, and 4-point locality ceiling](assets/fig1_ds4_efthedron_and_locality.png)
*Figure 1. (a) Exact 6×6 ($M_6^{-1}$, 12-derivative) bulk-inverted 2D curved-space $\mathrm{dS}_4$ EFThedron islands in $(\bar{c}_3^{\nabla^2}, \bar{c}_4^{\nabla^2})$ at $\Lambda/H = 15.07, 20.06, 30.04$ vs flat space ($H/\Lambda \to 0$), showing the pinned $J=0$ cusp at $+1$, tightening of $\bar{c}_{3,\min}^{\nabla^2}$, and spinning $J=2+4$ widening of $\bar{c}_{4,\max}^{\nabla^2}$, enclosing UV1–UV4 and excluding ghost $J=2$; inset shows the contrasting Mellin-monomial widening at $\Lambda/H = 15.07$. (b) Exact bulk $\mathrm{dS}_4$ Fierz–Pauli spin-2 thresholds ($M_2^2 = 2 H^2$ Higuchi ghost, $\mu = 1/2$ sign zero, $M_2^2 = 6 H^2$ local convergence threshold). (c) Exact 4-point bootstrap EFT optimal truncation error vs order $N$, comparing the Borel/Stokes floor ($\hat{F}_{\mathrm{part}}$, solid) against $\pi/\cosh(\pi\mu)$ (dotted) and the physical Bunch–Davies folded-regular collider floor ($\hat{F}_{\mathrm{BD}}$, dashed).*

### 4.2 Unitary $\mathrm{dS}_4$ UV Completions vs Ghost/Non-Unitary Counterexamples (Check 7)

At $\Lambda/H = 30.04$, we verified four explicit unitary $\mathrm{dS}_4$ UV completions strictly inside **both** the Mellin and true bulk $\Box$-ordered 2D $\mathrm{dS}_4$ EFThedrons, including a **high-resolution full-spectrum 1-loop massive scalar bubble** whose exact $\mathrm{dS}_4$ Källén–Lehmann spectral density

$$
\rho_{\chi^2}^{\mathrm{dS}_4}(\mu;\, \mu_\chi) = \frac{1}{16\pi^4}\, \frac{\big\vert\Gamma\!\left(\frac{3}{4} + \frac{i(\mu + 2\mu_\chi)}{2}\right)\big\vert^2 \big\vert\Gamma\!\left(\frac{3}{4} + \frac{i(\mu - 2\mu_\chi)}{2}\right)\big\vert^2 \big\vert\Gamma\!\left(\frac{3}{4} + \frac{i\mu}{2}\right)\big\vert^4}{\big\vert\Gamma\!\left(\frac{3}{2} + i\mu\right)\big\vert^2 \big\vert\Gamma\!\left(\frac{1}{2} + i\mu\right)\big\vert^2} > 0
$$

was independently verified against direct $S^4$ bubble integration ($I_{\mathrm{bub}}/I_{\mathrm{spec}} = 0.999999991$ at $\mu_\chi = 3.0$) and integrated over $\mu \in [26, 600]$ including the $1.16\%$ sub-threshold de Sitter particle-creation tail (agreeing with direct flat-measure spectral moments $\int d(M^2)\rho_{\chi^2}/M^{2n+2}$ to $1.83\times 10^{-3}$ under $M_6^{-1}$, improved from $3.17\times 10^{-3}$ under $M_4^{-1}$ and reflecting the exact $+8 H^2/M^2$ factor in the $J=0$ bulk residue $c_2(\mu)$, Check 7):
- **UV1 (Heavy $J=0$ scalar at $\mu = 30$)**: Mellin $(+1.5555, 1.0997)$ / Bulk $(+1.0000, 1.0004)$ — INSIDE both.
- **UV2 (Full-spectrum $\mathrm{dS}_4$ 1-loop massive bubble, $\mu_\chi = 15$)**: Mellin $(+0.8845, 0.4144)$ / Bulk $(+0.57441, 0.38559)$ (direct moment $(+0.57383, 0.38488)$) — INSIDE both.
- **UV3 (Crossing-consistent $J=0+2+4$ resonance tower at $\mu = 30$)**: Mellin $(-3.7007, 0.9807)$ / Bulk $(-2.3928, 1.0435)$ — INSIDE both.
- **UV4 (Multi-mass Regge tower $J = 0, 2, 4, 6$ at $\mu = 30, 35, 42, 50$)**: Mellin $(-1.5560, 0.7624)$ / Bulk $(-1.0555, 0.7309)$ — INSIDE both.
- **Excluded Counterexamples (DUAL-EXCLUDED in both 36-angle outer islands)**: Wrong-sign $\tilde{g}_{2,0} < 0$, ghost spin-2 with negative residue (half-space violation `M: +1.2657, B: +0.8991`), uncompensated $N_4$-violating pure $J=4$ contact point (half-space violation `M: +15.6969, B: +7.3395`), and Higuchi-violating spin-2 ($M_2^2 = 1.5 H^2 < 2 H^2$, negative helicity-0 norm).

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

Notice that conformal $\mathcal{O}_{4,0}^{\Box}$ reverses sign on the `Squashed` and `Planar Square` shapes relative to `Folded` and `Rhombus` (Fig. 2a), lifting the degeneracy between 6-derivative and 8-derivative operators. We also compute the exact 10-derivative $\mathcal{O}_{5,0}^{\Box}$ rational templates ($\Delta S_3(\mathrm{Fold}-\mathrm{Eq}) = \frac{1071}{8}$ conformal, $\frac{29743}{72}$ massless, verified to `0.0` relative error against Wick-rotated quadrature in Check 9) to quantify higher-derivative truncation. Mapping onto the bulk $\Box$-ordered templates via $M_6^{-1}$ yields two **sampled-spectrum numerical LP (dual-feasibility checked) and truncation-inflated** horizon-scale exclusion criteria at $\Lambda/H = 20.06$ (under $\mu \ge \mu_{\mathrm{gap}}$):
1. **Sign-Fixed Horizon-Scale Positivity**: Over the sampled spectrum, $\Delta\widehat{T}_\varphi(\mathrm{Folded} - \mathrm{Eq}) \ge 0.24038\, c_2 H^4 > 0$ (conformal) and $\Delta\widehat{T}_\phi(\mathrm{Folded} - \mathrm{Eq}) \ge 8.3824\, c_2 H^4 > 0$ (massless) strictly, excluding the entire negative half-space regardless of $\lambda_0$.
2. **Sampled-Spectrum Compact 2D Horizon-Scale Trispectrum Island**: Defining the $\lambda_0$-subtracted ratios $R_{\mathrm{Sq}} \equiv \frac{\Delta\widehat{T}(\mathrm{Square}-\mathrm{Eq})}{\Delta\widehat{T}(\mathrm{Folded}-\mathrm{Eq})}$ and $R_{\mathrm{Rh}} \equiv \frac{\Delta\widehat{T}(\mathrm{Rhombus}-\mathrm{Eq})}{\Delta\widehat{T}(\mathrm{Folded}-\mathrm{Eq})}$ (leading $\mathcal{O}_{2,0}$ values $R_{\mathrm{Sq}}^{(0)} = 0.25$ and $R_{\mathrm{Rh}}^{(0)} = 0.4375$, exact conformal $\mathcal{O}_{3,0}^{\Box}$ tangent slope $\frac{d R_{\mathrm{Rh}}}{d R_{\mathrm{Sq}}} = \frac{3}{4}$), bisected linear-fractional LP bounds (dual-feasibility checked on the sampled spectrum) plus combined truncation inflation ($\vert\bar{c}_5^{\Box}\vert \le 10$ on $\mathcal{O}_{5,0}^{\Box}$ plus linear-propagated $M_6$ basis/truncation errors $\delta\bar{c}_3 = 0.0022$, $\delta\bar{c}_4 = 0.084$) confine sampled unitary UV completions at $\Lambda/H = 20.06$ to:
   - **Conformal $\varphi$**: $R_{\mathrm{Sq}} \in [0.24760, 0.25832]$ ($\pm 3.8\times 10^{-5}$: $\mathcal{O}_5 = 2.6\times 10^{-5}$, $M_6 = 1.2\times 10^{-5}$) and $R_{\mathrm{Rh}} \in [0.43567, 0.44372]$ ($\pm 4.8\times 10^{-5}$);
   - **Massless $\phi$**: $R_{\mathrm{Sq}} \in [0.24933, 0.25234]$ ($\pm 4.9\times 10^{-6}$: $\mathcal{O}_5 = 2.3\times 10^{-6}$, $M_6 = 2.6\times 10^{-6}$) and $R_{\mathrm{Rh}} \in [0.43699, 0.43925]$ ($\pm 5.9\times 10^{-6}$).
   An $N_4$-violating bulk $J=4$ contact shape ($\bar{c}_3^{\Box} = -9.37$) lands at $R_{\mathrm{Sq}} = 0.27427$ and remains excluded by **over $400\times$ the total truncation error** even after inflation (Fig. 2b).

![Exact lambda_0-subtracted contact trispectrum templates, bulk-mapped 2D horizon-scale exclusion island, and weakly boost-broken EFTI bounds](assets/fig2_trispectrum_and_efti_bounds.png)
*Figure 2. (a) Exact $\lambda_0$-subtracted horizon-scale ($k_T = 4$) conformal contact trispectrum templates normalized by $\Delta S_n(\mathrm{Fold} - \mathrm{Eq})$. (b) 6×6 ($M_6^{-1}$, 12-derivative) bulk-mapped 2D horizon-scale UV-allowed trispectrum islands in orthogonalized shape space $((R_{\mathrm{Sq}} - 0.25)\times 10^3, R_\perp \times 10^4)$ at $\Lambda/H = 20.06$ and $30.04$, enclosing UV1–UV4 and excluding the $N_4$-violating bulk $J=4$ contact shape. (c) Two-sided massless ($\Delta_\phi = 3$) weakly boost-broken EFTI bounds on $\Lambda^2 c_3/c_2$ vs $(H/\Lambda)^2$ across three operator-ordering bases (bulk $X\nabla^2 X$, symmetric $\kappa = 6$, and uninverted Mellin $\frac{2}{3}\bar{g}_3$), with subluminal sound speed inset $c_s^2(\alpha_{\mathrm{bb}})$ demarcating the open strong boost-breaking regime.*

---

## 6. Weakly Boost-Broken EFT of Inflation Mapping & Explicitly Open Directions (Check 10)

For the shift-symmetric massless inflaton $\phi$ ($\Delta_\phi = 3$) with consistently normalized action $\mathcal{L}_{\mathrm{EFT}}[\phi] = X + \frac{c_2}{\Lambda^4} X^2 + \frac{c_3}{\Lambda^6} X\Box X + \frac{c_4}{\Lambda^8} X\Box^2 X$ ($X \equiv -\frac{1}{2}(\nabla\phi)^2$, so $X\Box^n X = \frac{1}{4}\mathcal{O}_{2+n}^{\Box}$ shares the same $\frac{1}{4}$ normalization across all orders), expanding around a slow-roll inflationary background $\phi(t, \mathbf{x}) = \bar\phi(t) + \varphi_\pi(t, \mathbf{x})$ ($\bar{X} = \frac{1}{2}\dot{\bar\phi}^2 = \text{const}$) in the **weakly boost-broken regime** $\alpha_{\mathrm{bb}} \equiv \bar{X}/\Lambda^4 \ll 1$ maps directly onto the Effective Field Theory of Inflation (`arXiv:0709.0293`, Check 10):
1. **Subluminal Sound Speed & Exact $\mathrm{dS}_4$ FLRW Curvature Shift**: At leading order, positivity $c_2 > 0$ enforces $c_s^{-2} - 1 = \frac{4 c_2 \alpha_{\mathrm{bb}}}{1 + 2 c_2 \alpha_{\mathrm{bb}}} > 0$ ($c_s^2 < 1$; $c_s^2 = 0.92857$ at $\alpha_{\mathrm{bb}} = 0.02, c_2 = 1$). Including the quadratic fluctuation $+2\frac{c_3}{\Lambda^2}\alpha_{\mathrm{bb}} \dot\varphi_\pi \Box\dot\varphi_\pi$ from $X\Box X$ and using the exact $\mathrm{dS}_4$ FLRW commutator $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi$ (verified symbolically in Check 10), integration by parts on the free background EOM ($\Box\varphi_\pi = 0$) shifts the spatial gradient kinetic term by $+2\frac{c_3}{\Lambda^2}\alpha_{\mathrm{bb}} H^2 a^{-2}(\nabla\varphi_\pi)^2$, giving the **exact $O(\alpha_{\mathrm{bb}})$ curved-space sound speed**:

$$
c_s^{-2} - 1 = 4 \alpha_{\mathrm{bb}} \left( c_2 + c_3 \frac{H^2}{\Lambda^2} \right) + O(\alpha_{\mathrm{bb}}^2).
$$

2. **Cubic & Quartic Goldstone Signs**: The leading $X^2$ operator fixes $\mathcal{L}_{\mathrm{EFTI}}^{(3, 4)} \supset \frac{\sqrt{2}\alpha_{\mathrm{bb}} c_2}{\sqrt{\bar{X}}} \dot{\varphi}_\pi\big(\dot{\varphi}_\pi^2 - \frac{(\nabla\varphi_\pi)^2}{a^2}\big) + \frac{\alpha_{\mathrm{bb}} c_2}{4\bar{X}}\dot{\varphi}_\pi^4$, locking the sign of $\dot\pi(\nabla\pi)^2$ negative (subluminal equilateral bispectrum sign) and $\dot\pi^4$ positive.
3. **Exact $\mathrm{dS}_4$ Background Cancellation & Sampled-Spectrum Massless ($\Delta_\phi = 3$) Two-Sided EFTI Bounds**: On the slow-roll background, $\nabla_i \nabla_j \bar\phi = -a^2 H \dot{\bar\phi}\delta_{ij}$ gives $(\nabla_\alpha\nabla_\beta\bar\phi)^2 = 6 H^2 \bar{X}$, so the Christoffel term $\frac{1}{2}(-2\bar{X})(6H^2\bar{X}) = -6 H^2 \bar{X}^2$ and the Riemann commutator term $+6 H^2 \bar{X}^2$ cancel to exact zero on $X\Box X\vert_{\bar\phi} = 0$. Mapping our **sampled-spectrum bulk $\Box$-ordered massless ($\Delta_\phi = 3$) EFThedron** at $\Lambda/H = 30.04$ ($\mu \ge \mu_{\mathrm{gap}}$) yields:

$$
\frac{c_3}{c_2} \in [-3.51266,\, +1.00003]\,\Lambda^{-2} \quad (\text{trunc } \pm 3.40\times 10^{-4} \to [-3.51300,\, +1.00037]),
$$

with symmetric-basis range $\frac{c_3}{\tilde{c}_2} \in [-3.59668, +0.99342]\,\Lambda^{-2}$ ($\kappa = 6$), bounding the curved-space sound-speed fractional shift $(c_3/c_2)(H/\Lambda)^2 \in [-0.00389, +0.00111]$ (trunc $\pm 3.77\times 10^{-7}$, Fig. 2c).

**Explicitly Open Directions**: Non-perturbative strong boost breaking ($\alpha_{\mathrm{bb}} \gtrsim 1$, $c_s \ll 1$, where the UV sector itself breaks de Sitter boosts), light-field loops (IR cuts and secular $\mathrm{dS}_4$ logarithms), and dynamical graviton exchange ($M_2 = 0$ $t$-channel pole) are **not** solved here and remain open targets within `PC-10918`.

---

## 7. Reproducible Verification Summary

All 11 checks are implemented deterministically in `verify_pc10918.py` (`py -B -u verify_pc10918.py`, `EXIT=0`, `591.90 s`, verbatim stdout in `check_output.txt`, exported machine-readable snapshot in `pc10918_results.json`), and both 3-panel 300 DPI figures (`assets/fig1_*.{png,svg}`, `assets/fig2_*.{png,svg}`) are regenerated directly from `pc10918_results.json` by `generate_figures_pc10918.py`.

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
