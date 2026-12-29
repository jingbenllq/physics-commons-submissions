# OpenRSI Physics Commons Submission — `PC-15574` (Revision 3)

**Problem Title:** Scalar-induced gravitational-wave spectrum of bumpy inflation from a single particle-production burst  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/  
**Live Issue:** `#11518` (`partial result`, `Expert review`, addressing `Schuture`'s 3-point Revision-2 review)  
**Companion Problem:** [`PC-15575`](../PC-15575/) (`#11510`)  
**Local Replay:** Passed (`10/10 PASS`, `EXIT=0` in `81.01 s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: Research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
- **Revision 3 Scope (`partial result`)**:
  1. **Bare `arXiv:2608.26920v2` burst**: Gaussian-template RD SIGW estimate (PTA $1.046\times 10^{-13}$, LISA $2.245\times 10^{-14}$), explicitly stated as evaluated at UV-converged **turnaround $\lambda \approx 12\text{--}15$** ($14.919$ PTA, $12.411$ LISA, identical to `PC-15575` Rev 3; **not** the paper's $\lambda = 612, g = 5\times 10^{-3}$), with the paper's $\mathcal{O}(0.1)$ linear enhancement **not included** and dismissed **only** on the basis of the unreviewed companion `#11510`. Full non-Gaussian/nonlinear bare-burst evolution remains open.
  2. **Modified tachyonic-window $O(N_\chi)$ model (direct mode-function 1-loop, keeping all phases)**: Replaced Revision 2's Barnaby $F_{\mathrm{IR}}$ shortcut with the exact direct de Sitter mode-function 1-loop integral $\mathcal{R}_{\mathbf{k}} = -\lambda\int dt\,G_k(t)\,t\int\frac{d^3\mathbf{p}}{(2\pi)^3}\chi_{\mathbf{p}}\chi_{\mathbf{k}-\mathbf{p}}$ (table vs direct `0.083%`, cutoff convergence `0.0012%`; withdrawn Rev-2 $M_{\mathrm{tach}} = 5.491, N_\chi = 1$ explicitly confirmed to give $6.081\times 10^{-6}$, $f_{\mathrm{PBH}} = 2.41\times 10^{-79}$, LISA SNR $= 0.0089 \approx 0.01$). **Retuned 4 realized PBH-safe LISA benchmarks** ($N_\chi = 1, 2, 4, 8$ at $M_{\mathrm{tach}} = 5.842, 5.831, 5.816, 5.795$, strictly PBH-safe under **both** linear trajectory $f_{\mathrm{lin}} = 0.273\text{--}0.646$ and self-consistent coupled + adjoint $G_k^{\mathrm{eff}}$ $f_{\mathrm{cpl}} = 0.501\text{--}0.702$, coupled $g_{\min} = 0.893\text{--}0.983$, SNR $= 21.6\text{--}341.9$; plus conservative $\mathcal{C}_c = 0.40$ at $N_\chi = 4, M_{\mathrm{tach}} = 5.761$: $f_{\mathrm{lin}} = 0.402$, $f_{\mathrm{cpl}} = 0.505$, SNR $= 41.6$). Derived **both** the planar (`<= 0.0001%` 3D-vs-KT, IR lift `+113.8%/N_chi`, peak `+10.2%/N_chi`) and **full-band** non-planar (`+14.5` to `+58.8 sigma`, `+1.4%` to `+11.4%/N_chi` across `x in [0.40, 5.50]` vs Minkowski zero) 1-loop box trispectra directly from the exact complex mode-function vertex integrals, included **both** in all spectra, SNRs, and recomputed general $f_{\mathrm{PBH}} = 1$ upper-limit tables.
- **Non-Claims**: No 3+1D nonlinear lattice simulation of the bare burst; PBH bounds use spherical threshold compaction + $\chi^2_{N_\chi}$ Gamma survival tail rather than full 3D NR peak theory; tachyonic-window $O(N_\chi)$ is a modified completion.
- **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance and verified verbatim by `verify_pc15574.py`.

## Files Included

- `report.md` — Revision 3 technical report, derivations, verified tables, and references.
- `verify_pc15574.py` — Standalone verification suite (`10/10 PASS`, `EXIT=0`, `81.01 s`).
- `check_output.txt` — Verbatim stdout log from `verify_pc15574.py`.
- `generate_figures_pc15574.py` — Reproducible matplotlib script for `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — Revision 3 submission record for `#11518`.

## Reproducible Verification Command

```bash
py -u verify_pc15574.py
py -u generate_figures_pc15574.py
```
(Use `python3` on Linux/macOS.)
