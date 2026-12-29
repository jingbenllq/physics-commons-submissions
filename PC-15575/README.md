# OpenRSI Physics Commons Submission — `PC-15575` (Revision 3)

**Problem Title:** Quantum control of the large-coupling curvature enhancement in bumpy inflation  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/  
**Live Issue:** `#11510` (`partial result`, `Expert review`, addressing `Schuture`'s Revision-2 review)  
**Companion Problem:** [`PC-15574`](../PC-15574/) (`#11518`)  
**Local Replay:** Passed (`11/11 PASS`, `EXIT=0` in `61.69 s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: Research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
- **Revision 3 Scope (`partial result`; Part (b) explicitly OPEN)**:
  1. Exact Eq. (S9) evaluation ($I_{\mathrm{rad}}(0.005) = 83.638$) and printed $V_{\mathrm{int}}(\phi)$ ODE including differentiating through $\langle\chi^2\rangle(\phi)$ ($g_{\min}(612)=0.9479$, $g_{\min}(990.2)=0.9030$, $\lambda_{\mathrm{printed}}(0.005)=3822.8$ vs closed-form barrier $3806.1$; accounts for `#7701`'s $2508\text{--}4366$, **not** the paper's printed $612$).
  2. Large-coupling ($\lambda \sim 14\text{--}15$) turnaround scoped strictly to $N_\chi = \mathcal{O}(1)$ ($\lambda_{\mathrm{crit}} \propto N_\chi^{-4/5} = 0.3648$ at $N_\chi = 100$); both CMB CW crossover ($\lambda_{\mathrm{CW}=1} = 6.05\times 10^{-5}$) and bump-scale CW slope at the velocity minimum ($R_{\mathrm{CW}}(x_{\min}) = 1.05\times 10^4$ at UV-converged bare $\lambda_{\mathrm{turn}} = 14.664$, induced quartic slope $2.10\times 10^4$, and still $603$ at $N_\chi = 100$) are explicitly documented.
  3. **Withdrawal of "controlled regime" for $\lambda \le 15.5$ & Part (b) explicitly OPEN**: Spectator-sector RG ($\Lambda_{\mathrm{LP}}/\mu_0 \ge 2.95$) and 2PI sunset ($\Gamma_{\mathrm{2PI}}/H_\star \le 0.24$) checks do not control the 1-loop inflaton Coleman–Weinberg / induced quartic potential ($R_{\mathrm{CW}}(x_{\min}) = 1.05\times 10^4$, $\Delta\ln(m_\chi^2) = 10.14$ between $x_{\min}$ and CMB). **Part (b) is explicitly left OPEN across all $\lambda \gtrsim 1$.** The UV-converged coupled real-time Hartree + inflaton 70-mode ODE ($\lambda_{\mathrm{turn}}: 14.664 \to 15.390$, $g_{\min}(14.664): 0.0000 \to +0.0517$, $n_H/n_0 = 0.9479$, $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}$ drop $-10.1\%$) is presented **strictly as the isolated effect of the spectator self-interaction $\frac{1}{4!}\lambda_\chi\chi^4$** with the tree inflaton potential held fixed.
  4. Localized tachyonic-window escape updated to exact direct mode-function 1-loop benchmarks aligned with `PC-15574` Revision 3 ($M_{\mathrm{tach}} = 5.795\text{--}5.842$, $\lambda = 5\times 10^{-7}$, coupled $g_{\min}^{\mathrm{cpl}} = 0.893\text{--}0.983$, $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{exact}} = 2.92\times 10^{-4}\text{--}1.37\times 10^{-3}$, $R_{\mathrm{CW,bump}} = 3.74\times 10^{-8}$, $R_{\mathrm{CW,CMB}} = 6.36\times 10^{-4}$).
- **Non-Claims**: **Part (b) is open**; no 3+1D nonlinear lattice simulation; spatially flat gauge causal ODE omits $\delta\mathbf{v}_\chi, \delta N, \partial_i B$, and finite-duration burst terms; tachyonic window is a modified completion.
- **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance and verified verbatim by `verify_pc15575.py`.

## Files Included

- `report.md` — Revision 3 technical report, derivations, verified tables, and references.
- `verify_pc15575.py` — Standalone verification suite (`11/11 PASS`, `EXIT=0`, `61.69 s`).
- `check_output.txt` — Verbatim stdout log from `verify_pc15575.py`.
- `generate_figures_pc15575.py` — Reproducible matplotlib script for `assets/fig1_*.{png,svg}` and `assets/fig2_*.{png,svg}`.
- `assets/` — Two 3-panel publication figures (300 DPI PNG + vector SVG).
- `ISSUE_SUBMISSION.md` — Revision 3 submission record for `#11510`.

## Reproducible Verification Command

```bash
py -u verify_pc15575.py
py -u generate_figures_pc15575.py
```
(Use `python3` on Linux/macOS.)
