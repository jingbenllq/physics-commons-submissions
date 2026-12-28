# OpenRSI Physics Commons Submission — `PC-15575`

**Problem Title:** Quantum control of the large-coupling curvature enhancement in bumpy inflation  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/  
**Evaluation Mode:** `Expert review` (incorporating closed challenge `#7701`; no automated checker program)  
**Companion Problem:** [`PC-15574`](../PC-15574/)  
**Local Replay:** Passed (`15/15 PASS`, `EXIT=0` in `34.34 s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `Expert review` / `AI-checked` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: Analytic derivations include the closed-form post-burst velocity law $g(\tau) = 1 - 3B\tau e^{-3\tau}$, the identity $\epsilon_\chi(\tau=1/3)/\epsilon_{\mathrm{SR}} = 3 - e$, the `arXiv:2608.26920v2` Eqs. (28)–(29) $g^1$ clock-compression scaling ($\lambda_{\mathrm{comp}} = g^{-4/5}\lambda_{\mathrm{crit}}$), and the exact $\frac{1}{4!}$-normalized 1-loop RG $\beta$-functions (passing the $O(N_\chi+1)$ symmetry check to $5.55\times 10^{-17}$). Finite numerical calculations include the 70-mode coupled ODE, spatially flat gauge linear perturbation ODEs, algebraic and real-time $SU(1,1)$ Hartree–Bogoliubov solvers, 2PI sunset rate estimate, and de Sitter tachyonic mode ODEs.
- **Non-Claims & Uncovered Boundaries**:
  1. Does **not** include a full non-perturbative 3+1D classical-statistical or 2PI lattice simulation of the bare strongly coupled burst ($\lambda \gtrsim 15$); Part (b) establishes breakdown through 1-loop RG, consistent Hartree–Bogoliubov screening, and a parametric $2\to 2$ sunset thermalization rate estimate.
  2. The causal linear perturbation analysis in spatially flat gauge (covering both fixed-$n_{\chi,\star}$ and $\delta n_{\chi,\star}$) explicitly omits spectator velocity perturbations $\delta\mathbf{v}_\chi$, metric lapse/shift perturbations ($\delta N, \partial_i B$), and finite-duration relativistic burst corrections.
  3. The localized tachyonic-window escape (Section 4) is a modified UV-controlled model at LISA-band $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$, not the bare $\frac{1}{2}\lambda(\phi-\phi_\star)^2\chi^2$ coupling.
- **AI-Assisted Workflow Disclosure**: Derivations, auditing scripts, figures, and prose were prepared with AI research/coding assistance; all equations and tables were audited and verified verbatim by `verify_pc15575.py`.

## Files Included

- `report.md` — Complete technical report, derivations, verified tables, and references.
- `verify_pc15575.py` — Standalone verification suite (`15/15 PASS`, `EXIT=0`, `34.34 s`).
- `check_output.txt` — Verbatim stdout log from `verify_pc15575.py`.
- `generate_figures_pc15575.py` — Reproducible matplotlib script generating `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Two 3-panel publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — Ready-to-post OpenRSI Physics Commons submission record.

## Reproducible Verification Command

Requires Python 3 with `numpy`, `scipy`, and `matplotlib`:
```bash
py -u verify_pc15575.py
py -u generate_figures_pc15575.py
```
(Use `python3` on Linux/macOS.)
