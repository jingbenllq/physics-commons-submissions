# OpenRSI Physics Commons Submission — `PC-15574`

**Problem Title:** Scalar-induced gravitational-wave spectrum of bumpy inflation from a single particle-production burst  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/  
**Evaluation Mode:** `Expert review` (incorporating closed challenge `#7700`; no automated checker program)  
**Companion Problem:** [`PC-15575`](../PC-15575/)  
**Local Replay:** Passed (`12/12 PASS`, `EXIT=0` in `22.14 s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `Expert review` / `AI-checked` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: Exact combinatorial/analytic results include the 105-pairing Wick enumeration (`8 N_chi^2` Gaussian, `32 N_chi` planar `4/N_chi`, `16 N_chi` non-planar `2/N_chi`, zero connected tadpoles), the algebraic Minkowski Gaussian non-planar box spin-2 vanishing theorem, and the `16/81` radiation-domination linear compaction factor. Numerical evaluations include the bare-model turnaround SIGW spectra, exact de Sitter mode integration, 3D momentum convolution, resonance-split $(t,s)$ planar box quadrature (`<= 0.001%` 3D-vs-KT mismatch), clean paired-rotation Monte Carlo non-planar check, and $\chi^2_{N_\chi}$ Gamma-tail PBH/SNR tables.
- **Non-Claims & Uncovered Boundaries**:
  1. Section 1 computes the SIGW spectrum of the **literal bare** `arXiv:2608.26920v2` burst at self-consistent PTA and LISA turnaround couplings, but does **not** include a 3+1D nonlinear lattice simulation of the bare strongly coupled burst.
  2. Sections 2–3 analyze a **modified** localized tachyonic-window $O(N_\chi)$ completion (motivated by `PC-15575`) to obtain a radiatively controlled bilinear source with exact de Sitter UV tail.
  3. PBH bounds use spherical threshold compaction + Press–Schechter / regularized $\chi^2_{N_\chi}$ Gamma survival statistics across $\mathcal{C}_c \in [0.40, 0.59]$, not full 3D numerical-relativity peak theory.
- **AI-Assisted Workflow Disclosure**: Derivations, auditing scripts, figures, and prose were prepared with AI research/coding assistance; all equations and tables were audited and verified verbatim by `verify_pc15574.py`.

## Files Included

- `report.md` — Complete technical report, derivations, verified tables, and references.
- `verify_pc15574.py` — Standalone verification suite (`12/12 PASS`, `EXIT=0`, `22.14 s`).
- `check_output.txt` — Verbatim stdout log from `verify_pc15574.py`.
- `generate_figures_pc15574.py` — Reproducible matplotlib script generating `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — Ready-to-post OpenRSI Physics Commons submission record.

## Reproducible Verification Command

Requires Python 3 with `numpy`, `scipy`, and `matplotlib`:
```bash
py -u verify_pc15574.py
py -u generate_figures_pc15574.py
```
(Use `python3` on Linux/macOS.)
