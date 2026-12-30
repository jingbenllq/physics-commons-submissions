# OpenRSI Physics Commons Submission — `PC-10918`

**Problem Title:** Dispersion relations that bound interactions in cosmological effective field theory  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-010918/  
**Claim Type:** `partial result` (Expert review)  
**Local Replay:** Passed (`11/11 PASS`, `EXIT=0` in `143.41 s`, verbatim log in `check_output.txt`, machine-readable snapshot in `pc10918_results.json`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: Technical research note prepared for OpenRSI Physics Commons (`Expert review` / automated replay is not equivalent to formal peer-reviewed journal publication).
- **Verified Scope (`partial result`)**:
  1. **Exact $\mathrm{dS}_4$ Bulk Covariant Algebra & Massive Spin-2 Propagator**: Direct Poincaré $\mathrm{dS}_4$ mode & in-in IBP verification (`0` residual) of $+6 H^2$ (massless $\phi$) and $+10 H^2$ (conformal $\varphi$) operator-ordering shifts, conformal $\varphi^2(\nabla\varphi)^2 = -\frac{2}{3} H^2 \varphi^4$ (with vanishing $\eta = 0$ flux), arbitrary-spin TT shifts $M_{\mathrm{TT}, J}^2 - M_J^2 = (2 + 2J - J^2) H^2$, direct 4D Poincaré tensor verification of the spin-2 intertwiner & linearized Einstein gauge invariance, and closed-form bulk $\mathrm{dS}_4$ Fierz–Pauli spin-2 exchange on conserved $T_{\mu\nu}$ (Higuchi pole at $M_2^2 = 2 H^2$, spurious-pole cancellation at $\Box = M_2^2 - 6 H^2$, Porrati vDVZ continuity, and local $\Box = 0$ convergence threshold $M_2^2 > 6 H^2$).
  2. **Subtracted 4-Point $\mathrm{dS}_4$ Dispersion Relations, Exact 4×4 Bulk-to-Mellin Map & "dS EFThedron"**: Twice-subtracted fixed-$\hat{t}$ Mellin dispersion relations over arbitrary even spins $J = 0 \dots 14$ eliminating arbitrary $\lambda_0 \varphi^4$ through order 5; exact 4×4 bulk-to-Mellin contact mixing matrices $M_4(\Delta_\varphi, H^2)$ for $\Delta_\varphi = 2$ and $\Delta_\phi = 3$ (proving exact cancellation of $J=0$ Mellin shifts in the bulk $\Box$-ordered basis and intrinsic spin-2 bulk shifts $-\frac{70}{3}\varepsilon$ and $+\frac{224}{5}\varepsilon$); HiGHS dual-simplex LP bounds in Mellin, bulk $\Box$-ordered (where $\bar{c}_{3,\max}^{\Box} = +1$ stays pinned, $\bar{c}_{3,\min}^{\Box}$ monotonically tightens, and $\bar{c}_{4,\max}^{\Box}$ widens via $J=2+4$), and symmetric-contracted bases across $\Lambda/H \in \{15.07, 20.06, 30.04, 50.02, \infty\}$ (plus physical Fronsdal mass-gap audit); 4 unitary $\mathrm{dS}_4$ UV completions (including a full-spectrum $S^4$-verified 1-loop scalar bubble) inside both islands vs 4 excluded counterexamples.
  3. **4-Point Locality Ceiling $N_*$, Stokes & Physical Bunch–Davies Collider Floor**: Exact 38-digit 4-point cosmological bootstrap ODE optimal truncation comparing the Borel/Stokes floor ($\pi/\cosh(\pi\mu)$) against the physical folded-regular Bunch–Davies collider floor ($\sim \mu^{3/2} \pi/\cosh(\pi\mu)$) across $\mu = 5 \dots 16$, matching `arXiv:2612.35392`'s $N_*$ scaling and justifying $\Lambda/H \ge 15$ for $k \le 4$.
  4. **Horizon-Scale ($k_T = 4$) Contact Trispectrum Islands & Weakly Boost-Broken EFTI**: Exact rational $\lambda_0$-subtracted contact trispectrum templates for both conformal $\varphi$ and massless $\phi$ verified against Wick-rotated numerical quadrature (`max rel err = 0.0`), 4×4 bulk-mapped compact 2D allowed shape island $(R_{\mathrm{Sq}}, R_\perp)$, and consistently normalized slow-roll EFTI mapping ($\mathcal{L} = X + \frac{c_2}{\Lambda^4} X^2 + \frac{c_3}{\Lambda^6} X\Box X + \frac{c_4}{\Lambda^8} X\Box^2 X$, exact FLRW commutator $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi \implies c_s^{-2} - 1 = 4\alpha_{\mathrm{bb}}(c_2 + c_3 H^2/\Lambda^2) + O(\alpha_{\mathrm{bb}}^2)$, and massless $\Delta_\phi = 3$ bulk bounds on $c_3/c_2$).
- **Explicit Non-Claims (What Remains OPEN)**: Non-perturbative **strong boost breaking** ($c_s \ll 1$, $\alpha_{\mathrm{bb}} = \bar{X}/\Lambda^4 \gtrsim 1$), **light-field loops** (IR cuts and secular $\mathrm{dS}_4$ logarithms), **dynamical massless graviton exchange**, 12-derivative $c_6 \to c_4$ bulk mixing at $O(H^4/\Lambda^4)$ (0.9% residual on $J=0$ $c_4^{\Box}$ at $\Lambda/H = 30.04$, 8% at $20.06$), and local derivative expansions beyond $N_*$ ($\Lambda/H \lesssim 10$ at $k = 4$) are explicitly left **OPEN**.
- **AI-Assisted Workflow Disclosure**: Derivations, verification scripts, figures, and prose were prepared with AI research/coding assistance and independently verified verbatim by `verify_pc10918.py`.

## Files Included

- `report.md` — Technical derivations, exact 4×4 bulk-to-Mellin matrices, curvature-shift tables, LP islands, horizon-scale trispectrum shapes, EFTI mapping, and references.
- `verify_pc10918.py` — Standalone deterministic verification suite (`11/11 PASS`, `EXIT=0`, `143.41 s`).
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
