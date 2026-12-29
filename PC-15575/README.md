# OpenRSI Physics Commons Submission — `PC-15575` (Revision 2)

**Problem Title:** Quantum control of the large-coupling curvature enhancement in bumpy inflation  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/  
**Live Issue:** `#11510` (`partial result`, `Expert review`, addressing `Schuture`'s 3-point review)  
**Companion Problem:** [`PC-15574`](../PC-15574/) (`#11518`)  
**Local Replay:** Passed (`11/11 PASS`, `EXIT=0` in `42.53 s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: Research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
- **Revision 2 Scope (`partial result`)**:
  1. Exact Eq. (S9) evaluation ($I_{\mathrm{rad}}(0.005) = 83.638$) and printed $V_{\mathrm{int}}(\phi)$ ODE including differentiating through $\langle\chi^2\rangle(\phi)$ ($g_{\min}(612)=0.9479$, $g_{\min}(990.2)=0.9030$, $\lambda_{\mathrm{printed}}(0.005)=3822.8$ vs closed-form barrier $3806.1$; accounts for `#7701`'s $2508\text{--}4366$, **not** the paper's printed $612$).
  2. Large-coupling ($\lambda \sim 14$) turnaround scoped strictly to $N_\chi = \mathcal{O}(1)$ ($\lambda_{\mathrm{crit}} \propto N_\chi^{-4/5} = 0.3648$ at $N_\chi = 100$); CMB CW crossover $\lambda_{\mathrm{CW}=1} = 6.05\times 10^{-5}$ explicitly documented as renormalization-dependent and not separating large from small $\lambda$.
  3. Part (b) quantitative results computed via a **coupled real-time Hartree + inflaton 60-mode ODE strictly inside the controlled regime** ($\lambda \le 15.5$, $\Lambda_{\mathrm{LP}}/\mu_0 \ge 2.95$, $\Gamma_{\mathrm{2PI}}/H_\star \le 0.24$): turnaround shifts $\lambda_{\mathrm{turn}}: 14.565 \to 15.268$ ($+0.703$), $g_{\min}(14.565): -0.0001 \to +0.0524$, $n_H/n_0 = 0.9481$ (milder than static $q=0$ bound $0.8613$), $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}$ drops $-10.1\%$. **Strong-coupling $\lambda \ge 30$ is explicitly open / outside EFT and Hartree control.**
- **Non-Claims**: No 3+1D nonlinear lattice simulation; spatially flat gauge causal ODE omits $\delta\mathbf{v}_\chi, \delta N, \partial_i B$, and finite-duration burst terms; tachyonic window is a modified completion.
- **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance and verified verbatim by `verify_pc15575.py`.

## Files Included

- `report.md` — Revision 2 technical report, derivations, verified tables, and references.
- `verify_pc15575.py` — Standalone verification suite (`11/11 PASS`, `EXIT=0`, `42.53 s`).
- `check_output.txt` — Verbatim stdout log from `verify_pc15575.py`.
- `generate_figures_pc15575.py` — Reproducible matplotlib script for `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Two 3-panel publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — Revision 2 submission record for `#11510`.

## Reproducible Verification Command

```bash
py -u verify_pc15575.py
py -u generate_figures_pc15575.py
```
(Use `python3` on Linux/macOS.)
