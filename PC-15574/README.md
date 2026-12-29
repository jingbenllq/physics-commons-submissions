# OpenRSI Physics Commons Submission — `PC-15574` (Revision 2)

**Problem Title:** Scalar-induced gravitational-wave spectrum of bumpy inflation from a single particle-production burst  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/  
**Live Issue:** `#11518` (`partial result`, `Expert review`, addressing `Schuture`'s 2-point review)  
**Companion Problem:** [`PC-15575`](../PC-15575/) (`#11510`)  
**Local Replay:** Passed (`10/10 PASS`, `EXIT=0` in `52.37 s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: Research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
- **Revision 2 Scope (`partial result`)**:
  1. Bare `arXiv:2608.26920v2` burst: Gaussian-template RD SIGW estimate (PTA $1.022\times 10^{-13}$, LISA $2.211\times 10^{-14}$); uncomputed "`~2x` box" claim **dropped**; bare linear ceiling marked **conditional on unreviewed companion `#11510`**; nonlinear/non-Gaussian bare-burst evolution left open.
  2. Modified tachyonic-window $O(N_\chi)$ model: primary analysis re-run at PBH-safe realized benchmark $M_{\mathrm{tach}} = 5.491$ (`<= 0.001%` 3D-vs-KT planar box mismatch, $+14.81\sigma$ dS non-planar revival vs Minkowski zero). **Four explicitly realized PBH-safe LISA benchmarks** ($N_\chi = 1, 2, 4, 8$ at $M_{\mathrm{tach}} = 5.491, 5.481, 5.466, 5.447$) compute $\Omega_{\mathrm{GW},0} h^2$ and SNR directly from their own model-computed amplitudes ($f_{\mathrm{PBH}} = 0.820\text{--}0.958 < 1$, SNR $= 21.3\text{--}415.1$), plus a conservative $\mathcal{C}_c = 0.40$ realized benchmark ($N_\chi=4, M_{\mathrm{tach}}=5.410$: $f_{\mathrm{PBH}}=0.566$, SNR $=45.9$). The withdrawn old $M_{\mathrm{tach}}=5.600$ ($N_\chi=1$) point ($f_{\mathrm{PBH}}=1.83\times 10^6$) is diagnosed explicitly. General $f_{\mathrm{PBH}}=1$ bounds are cleanly separated as **upper limits**.
- **Non-Claims**: No 3+1D nonlinear lattice simulation of the bare burst; PBH bounds use spherical threshold compaction + $\chi^2_{N_\chi}$ Gamma survival tail rather than full 3D NR peak theory.
- **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance and verified verbatim by `verify_pc15574.py`.

## Files Included

- `report.md` — Revision 2 technical report, derivations, verified tables, and references.
- `verify_pc15574.py` — Standalone verification suite (`10/10 PASS`, `EXIT=0`, `52.37 s`).
- `check_output.txt` — Verbatim stdout log from `verify_pc15574.py`.
- `generate_figures_pc15574.py` — Reproducible matplotlib script for `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — Revision 2 submission record for `#11518`.

## Reproducible Verification Command

```bash
py -u verify_pc15574.py
py -u generate_figures_pc15574.py
```
(Use `python3` on Linux/macOS.)
