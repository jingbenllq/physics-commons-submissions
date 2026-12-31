# OpenRSI Physics Commons Submission — `PC-10918`

**Problem Title:** Dispersion relations that bound interactions in cosmological effective field theory  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-010918/  
**Claim Type:** `partial result` (Expert review)  
**Local Replay:** Passed (`11/11 PASS`, `EXIT=0` in `591.90 s`, verbatim log in `check_output.txt`, machine-readable snapshot in `pc10918_results.json`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: Technical research note prepared for OpenRSI Physics Commons (`Expert review` / automated replay is not equivalent to formal peer-reviewed journal publication).
- **Verified Scope (`partial result`)**:
  1. **Exact $\mathrm{dS}_4$ Bulk Covariant Algebra & Massive Spin-2 Propagator**: Direct Poincaré $\mathrm{dS}_4$ mode & in-in IBP verification (`0` residual) of $+6 H^2$ (massless $\phi$) and $+10 H^2$ (conformal $\varphi$) operator-ordering shifts, conformal $\varphi^2(\nabla\varphi)^2 = -\frac{2}{3} H^2 \varphi^4$ (with vanishing $\eta = 0$ flux), arbitrary-spin TT shifts $M_{\mathrm{TT}, J}^2 - M_J^2 = (2 + 2J - J^2) H^2$, direct 4D Poincaré tensor verification of the spin-2 intertwiner & linearized Einstein gauge invariance, and closed-form bulk $\mathrm{dS}_4$ Fierz–Pauli spin-2 exchange on conserved $T_{\mu\nu}$ (Higuchi pole at $M_2^2 = 2 H^2$, spurious-pole cancellation at $\Box = M_2^2 - 6 H^2$, Porrati vDVZ continuity, and local $\Box = 0$ convergence threshold $M_2^2 > 6 H^2$).
  2. **Scoped Unitarity Dispersion Relations, Exact 6×6 Bulk-to-Mellin Map & Sampled-Spectrum "dS EFThedron" LP**: 3-step unitarity derivation ($S^4/\mathrm{dS}_4$ Källén–Lehmann $\rho_J(\mu) \ge 0$ $\to$ shadow-symmetric Mellin kernel with 3-way positive-sign check incl. $\mu=150$ all-even-$J=0\dots 12$ optical-theorem limit $\to$ twice-subtracted fixed-$\hat{t}$ Cauchy deformation & ${}_3F_2$ Regge decay $\vert sM(s)\vert \to 1/3$) explicitly scoped to **unitary heavy-exchange UV completions**; exact $O(K^2)$ upper-triangular `mpmath` solver (**139** $\Delta_\varphi=2$ + **56** $\Delta_\phi=3$ states, $J \le 96$, `0.00e+00` dps 24 vs 60 diff); exact **6×6** bulk-to-Mellin contact mixing matrices $M_6(\Delta_\varphi, H^2)$ through 12-derivative order ($\mathcal{O}_{n+2,0}^{\Box}$, $n=0\dots 4$, plus $\mathcal{O}_{6,1}^{K_4}$), reducing $J=0$ $c_4^{\Box}/c_2^{\Box}$ residual by 12×–38× vs $M_4^{-1}$ (`33.15% -> 2.68%` at $\Lambda/H=15.07$, `0.90% -> 0.037%` at $30.04$); **numerical LP bounds & 36-angle 2D outer polygons over the sampled $\mathrm{dS}_4$ spectrum** (under the **principal-series gap $\mu \ge \mu_{\mathrm{gap}}$**, plus flat tail restricted to $bH \le 0.05$; dual-feasibility diagnostics `dual_gap = 5.0e-06`, `min Phi_diag >= +2.2e-06`, low-spin continuous-$\mu$ Brent scans, flat large-$J$ envelope $\bar{c}_3^{\mathrm{flat}}(J\to\infty) \ge -3.39297$, finite-$bH$ spot checks at $(80,18),(100,22),(150,10)$, and full operator-truncation & $y^2$-basis error budgets); explicit Fronsdal-gap ($M_J \ge \Lambda$) diagnostic showing $\bar{c}_{4,\max}^{\Box}$ widens (`1.37542` at $(15,2)+(5,16)$, `1.41144` at $(15,2)+(0.5,16)$ vs `1.26070`); 4 unitary UV models inside both sampled-spectrum islands vs 4 excluded counterexamples.
  3. **4-Point Locality Ceiling $N_*$, Stokes & Physical Bunch–Davies Collider Floor**: Exact 38-digit 4-point cosmological bootstrap ODE optimal truncation comparing the Borel/Stokes floor ($\pi/\cosh(\pi\mu)$) against the physical folded-regular Bunch–Davies collider floor ($\sim \mu^{3/2} \pi/\cosh(\pi\mu)$) across $\mu = 5 \dots 16$, matching `arXiv:2612.35392`'s $N_*$ scaling and justifying $\Lambda/H \ge 15$ for $k \le 4$.
  4. **Sampled-Spectrum Horizon-Scale ($k_T = 4$) Contact Trispectrum Islands & Weakly Boost-Broken EFTI**: Exact rational $\lambda_0$-subtracted templates through 10-derivative $\mathcal{O}_{5,0}^{\Box}$ verified against Wick-rotated numerical quadrature (`max rel err = 0.0`), numerical LP linear-fractional ratios $(R_{\mathrm{Sq}}, R_{\mathrm{Rh}})$ over the sampled spectrum inflated by combined $\mathcal{O}_{5,0}^{\Box}$ ($\vert\bar{c}_5^{\Box}\vert \le 10$) + $M_6$ truncation/basis errors (excluding $N_4$-violating bulk $J=4$ at $R_{\mathrm{Sq}} = 0.27427$ by `> 400×` the total error), and sampled-spectrum (+ truncation-inflated) massless $\Delta_\phi = 3$ slow-roll EFTI bounds on $c_3/c_2$ (`[-3.51266, +1.00003]`, trunc `+-3.40e-04`).
- **Explicit Non-Claims (What Remains OPEN)**: **Unconditional analytic proof of dual-functional positivity over un-sampled continuous $(\mu, J)$ in $bH > 0.05$** (all LP bounds/islands are numerical results over the sampled $\mathrm{dS}_4$ spectrum), **complete Fronsdal-gap ($M_J \ge \Lambda$) $\bar{c}_{4,\max}^{\Box}$ & 2D island optimization** (primary bounds strictly impose $\mu \ge \mu_{\mathrm{gap}}$; low-$\mu$ high-$J$ Fronsdal states widen $\bar{c}_{4,\max}^{\Box}$), **non-perturbative $\mathrm{dS}_4$ QFTs with unsuppressed light-field loops** (IR cuts, secular logarithms, non-factorizing $s$-channel cuts), non-perturbative **strong boost breaking** ($c_s \ll 1$, $\alpha_{\mathrm{bb}} = \bar{X}/\Lambda^4 \gtrsim 1$), **dynamical massless graviton exchange**, $O(H^6/\Lambda^6)$ (14-derivative) bulk truncation residuals, $O(H^4/\Lambda^4)$ 12-derivative $y^2$-operator basis dependence for spinning $J \ge 2$ exchanges ($\mathcal{O}_{6,1}^{K_4}$ convention), and local derivative expansions beyond $N_*$ ($\Lambda/H \lesssim 10$ at $k = 4$) are explicitly left **OPEN**.
- **AI-Assisted Workflow Disclosure**: Derivations, verification scripts, figures, and prose were prepared with AI research/coding assistance and independently verified verbatim by `verify_pc10918.py`.

## Files Included

- `report.md` — Technical derivations, exact 6×6 bulk-to-Mellin matrices (through 12-derivative order), curvature-shift tables, LP islands, horizon-scale trispectrum shapes, EFTI mapping, and references.
- `verify_pc10918.py` — Standalone deterministic verification suite (`11/11 PASS`, `EXIT=0`, `591.90 s`).
- `check_output.txt` — Verbatim UTF-8 stdout log from `verify_pc10918.py`.
- `pc10918_results.json` — Deterministic machine-readable verification snapshot exported by `verify_pc10918.py` and consumed by `generate_figures_pc10918.py`.
- `generate_figures_pc10918.py` — Reproducible matplotlib script reading `pc10918_results.json` to render `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Two 3-panel publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — OpenRSI Physics Commons submission record.

## Reproducible Verification Command

```bash
py -B -u verify_pc10918.py
py -B -u generate_figures_pc10918.py
```
(Use `python3 -B -u` on Linux/macOS.)
