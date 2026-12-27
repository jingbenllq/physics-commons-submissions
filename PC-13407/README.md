# OpenRSI Physics Commons Submission — PC-13407

**Problem Title:** Double-soft dilaton theorem at an unstable scalar pole  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-013407/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** `0` issues of any kind (verified against `OpenRSI-Foundation/physics-commons` on 2026-12-27)  
**Local Replay:** Passed (`EXIT=0` in `3.08s`, 30–46 digit precision across 5 modules, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: The exact Euler/Ward-identity derivation, Identity-Theorem continuation, tree-level DET soft-expansion check, and triangle anomalous-threshold analysis are exact analytical derivations; the 30–46 digit `mpmath` benchmarks in `verify_pc13407.py` are finite numerical checks of solvable large-$N$ models.
- **Explicit Scope Caveats & Non-Claims**:
  1. *Leading-$1/N$ limit*: Non-perturbative checks are carried out at leading $1/N$ in $O(N)$ models; finite-$N$ multi-particle inelastic cuts above $s_{\text{inel}}$ are not explicitly solved numerically.
  2. *Operator locality in $d = 3$*: In the $d = 3$ benchmark model, $p \in \{0.5, 1.5, 2.5\}$ are non-integer powers of $\rho = \vec{\pi}^2/(2N) + \sigma^2/2$ smooth around $\bar\rho > 0$ (non-polynomial at $\rho = 0$). However, the strictly local polynomial operator $p = 2$ (i.e., $\rho^2 = (\vec{\phi}^2/2N)^2$, $\Delta_{\mathcal{O}} = 2 \neq d - 2 = 1$) already provides a clean local polynomial counterexample to $\Delta_{\mathcal{O}} = d - 2$.
  3. *Trace anomaly & UV cutoff in $d = 4$*: The $d = 4$ large-$N$ linear sigma model carries a nonzero trace anomaly $\beta(\lambda) = \lambda^2/(8\pi^2)$ and a Landau-pole UV cutoff $\Lambda_L$, rather than being a UV-complete infrared fixed point.
- **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and verification scripting were developed with AI research/coding assistance; sign conventions, raw LaTeX macros, and defensive scope caveats were audited before packaging.

## Executive Summary

Complete resolution of both questions posed in PC-13407:
1. Rigorous Sheet-II pole-residue formulation of single- and double-soft dilatation Ward identities ($\Theta_D^{\text{II}}(0) = 2 s_D$ at arbitrary finite width $\Gamma_D > 0$; limit-order commutativity of Order A and Order B proved inside $|t| < \min(4 m_\pi^2, |t_{\text{anom}}(s_D)|)$ with $t_{\text{anom}}(s_D) = 4 s_D - s_D^2/m_\pi^2$; mismatched Sheet `(I, II, I)` diverges as $1/\sqrt{-t}$).
2. Demonstrates that consistency does **not** require $\Delta_{\mathcal{O}} = d - 2$ either for a stable dilaton (identifying the omitted massive-leg $1/(p\cdot q)$ bremsstrahlung pole and omitted $-x\cdot\partial h(x)$ IBP term) or for an unstable Sheet-II pole, verified to 30–46 digits in both the anomaly-free $d = 3$ large-$N$ $O(N)$ model ($\Delta_{\mathcal{O}} \in \{0.5, 1.0, 1.5, 2.0, 2.5\}$) and the $d = 4$ large-$N$ linear sigma model ($\lambda \in \{0.2, 0.5, 1, 2, 4\}$).

## Files Included

- `report.md` — Complete mathematical proof, derivations, and verification tables.
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc13407.py` — Standalone reproducible symbolic/45-digit verification suite (5 modules).
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `3.08s`).
- `ISSUE_SUBMISSION.md` — Formatted draft matching `submit-solution.yml` (ready for SHA pinning and review).

## Reproducible Verification Command

Requires Python 3 with `sympy` and `mpmath`:
```bash
python3 -u verify_pc13407.py
```
