# OpenRSI Physics Commons Submission — PC-13407

**Problem Title:** Double-soft dilaton theorem at an unstable scalar pole  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-013407/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** Open Issue `#10334` (`needs-changes` review by `Schuture` addressed in Revision 2)  
**Local Replay:** Passed (`EXIT=0` in `8.84s`, 35–50 digit precision across 5 modules, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: The exact Euler/Ward-identity derivation, Identity-Theorem continuation, tree-level DET off-shell current Ward identity / non-pole remainder calculation, and triangle anomalous-threshold analysis are exact analytical derivations; the 35–50 digit `mpmath` benchmarks in `verify_pc13407.py` are finite numerical checks of solvable large-$N$ models.
- **Explicit Scope Caveats & Non-Claims**:
  1. *Leading-$1/N$ limit*: Non-perturbative checks are carried out at leading $1/N$ in $O(N)$ models; finite-$N$ multi-particle inelastic cuts above $s_{\text{inel}}$ are not explicitly solved numerically.
  2. *Operator locality & detuning in $d = 3$*: In the revised $d = 3$ two-sector BMB flat-direction model, $p \in \{0.5, 1.5, 2.5\}$ are fractional powers of $-\rho_\chi > 0$ smooth around the symmetry-broken vacuum, while both $p = 1$ ($-\rho_\chi$, matching $d - 2$) and $p = 2$ ($(-\rho_\chi)^2$, $\Delta_{\mathcal{O}} = 2 \neq d - 2 = 1$) are strictly local polynomials. Note that the model includes a small scale-invariant detuning $\delta > 0$ (preserving exact classical scale invariance and zero trace anomaly) alongside the single weak explicit scale-breaking deformation $U_{\text{def}} = -g_p (-\rho_\chi)^p$ with $g_p \propto \delta \to 0^+$.
  3. *Trace anomaly & UV cutoff in $d = 4$*: The $d = 4$ large-$N$ linear sigma model carries a nonzero trace anomaly $\beta(\lambda) = \lambda^2/(8\pi^2)$ and a Landau-pole UV cutoff $\Lambda_L$, rather than being a UV-complete infrared fixed point.
- **Revision 2 Changelog (addressing `#10334`)**:
  1. Withdrew the old single-sector $d = 3$ $\eta = 0.8$ model (which collapsed to $\bar\sigma = 0$ at $g_p = 0$) and replaced it with the exact two-sector large-$N$ $O(N)_\chi \times O(N)_\pi$ BMB flat-direction model ($V_{\text{eff}}(x, y)/N = \frac{1}{24\pi}(y - \epsilon x)^2(x + y) \ge 0$ at $g_p = \delta = 0$, exact massless dilaton $M_D = 0$, true light-dilaton hierarchy $2 m_\pi = 0.03 < M_D \in [0.1224, 0.2732] \ll x_0 = 1.0$, plus $\delta \to 0^+$ scaling).
  2. Removed the misplaced citation to Cheung–Helset–Parra-Martinez (2022) (which assumes a massless soft scalar) and rewrote Module 1 / Section 2.2 to compute the non-pole dilatation-current remainder $-q_\mu R_{\text{rem}}^\mu(q; p)/F_D$ directly for arbitrary off-shell $q$ ($q^2$ arbitrary, $p^2 = m_D^2$, $t = (p - q)^2$).
- **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and verification scripting were developed with AI research/coding assistance; sign conventions, raw LaTeX macros, and defensive scope caveats were audited before packaging.

## Executive Summary

Complete resolution of both questions posed in PC-13407:
1. Rigorous Sheet-II pole-residue formulation of single- and double-soft dilatation Ward identities ($\Theta_D^{\text{II}}(0) = 2 s_D$ at arbitrary finite width $\Gamma_D > 0$; limit-order commutativity of Order A and Order B proved inside $\vert t\vert < \min(4 m_\pi^2, \vert t_{\text{anom}}(s_D)\vert)$ with $t_{\text{anom}}(s_D) = 4 s_D - s_D^2/m_\pi^2$; mismatched Sheet `(I, II, I)` diverges as $1/\sqrt{-t}$).
2. Demonstrates that consistency does **not** require $\Delta_{\mathcal{O}} = d - 2$ either for a stable dilaton (computing the exact off-shell non-pole remainder $-q_\mu R_{\text{rem}}^\mu/F_D = [2 m_D^4 - (d-2)m_D^2(q^2 - p\cdot q)]/(q^2 - 2 p\cdot q)$ and exposing the omitted $-x\cdot\partial h(x)$ IBP term) or for an unstable Sheet-II pole, verified to 35–50 digits in both the anomaly-free $d = 3$ two-sector large-$N$ BMB flat-direction model ($\Delta_{\mathcal{O}} \in \{0.5, 1.0, 1.5, 2.0, 2.5\}$) and the $d = 4$ large-$N$ linear sigma model ($\lambda \in \{0.2, 0.5, 1, 2, 4\}$).

## Files Included

- `report.md` — Complete mathematical proof, derivations, and verification tables (Revision 2).
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc13407.py` — Standalone reproducible symbolic/50-digit verification suite (5 modules, Revision 2).
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `8.84s`).
- `ISSUE_SUBMISSION.md` — Updated submission record matching Revision 2 and `#10334`.

## Reproducible Verification Command

Requires Python 3 with `sympy` and `mpmath`:
```bash
python3 -u verify_pc13407.py
```
