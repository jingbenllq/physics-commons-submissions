# OpenRSI Physics Commons Submission — PC-2368

**Problem Title:** Half-space crossing-symmetric dispersion relation isolating finitely many gravitational EFT Wilson coefficients  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-002368/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** `0` competing solution issues (verified against `OpenRSI-Foundation/physics-commons` on 2026-12-27; 1 closed `challenge-partly-upheld` `#7613` updating the card)  
**Local Replay:** Passed (`EXIT=0` in `7.60s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: Exact algebraic identities, Laplace-uniqueness arguments, Cauchy–Schwarz operator collapses, forward-endpoint dichotomy identities, and Poisson/Stieltjes–Perron proofs are analytic derivations; the 50-digit `mpmath` Cauchy contour integral (`err = 4.176e-51`), `10,000`-point scan, `2x2` Gram-matrix tables, and Gaussian wall-layer integrals are finite numerical checks of those formulas.
- **Non-Claims**: Obstruction Theorems 1 and 2 apply strictly to the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) prescription posed in Dong (2026, v1) and addressed in PC-2368 (`#7613`). They do **not** obstruct compact $t_\parallel$-channel $R$-curve moment functionals with finite-cutoff EFT truncation used in Dong (2026, v2), nor do they rule out all infrared-finite 4D gravitational positivity bounds.
- **AI-Assisted Workflow Disclosure**: Proof drafting, literature organization, and verification scripting were developed with AI research/coding assistance; the mathematical steps were subsequently audited and patched (notably closing the `W_0^{cross}` non-factorized kernel step in Theorem 1 Step 1 and replacing the Theorem 2 Step 1/2 proof with explicit shifted Poisson-kernel and Stieltjes–Perron arguments).

## Executive Summary

Complete negative resolution (Obstruction): proves that no nonzero finite Borel smearing over `(dq_w, normal-mode labels)` under the half-space fixed-$w_\parallel$ 2SDR prescription can simultaneously satisfy $ISO(1,2)$ UV positivity on both $s_\parallel$- and $u_\parallel$-cuts and isolate a nonempty finite set of local bulk EFT Wilson coefficients. Establishes:
1. Bulk EFT Infinite-Tower 3-step collapse (`deg_{q_w^2} <= 2`, $W_0 = W_0^{\rm cross} = W_2 = W_2^{\rm cross} = W_4^{\rm cross} = 0$ on $\mathcal{H}_{\rm sym}$), extending to every real subtraction point $s_0 \in \mathbb{R}$.
2. Forward-Endpoint Dichotomy $ISO(1,2)$ UV-positivity obstruction via shifted Poisson-kernel and Stieltjes–Perron arguments, plus shifted-cutoff `2x2` Gram-matrix counterexamples and the single-mode graviton IR divergence $\frac{15+2\pi^2}{36\pi^2}Y_0^2$.
3. Classification of all four measure/kinematic cuts (including the half-space $\sigma^{1/4}$ graviton continuum branch point) and super-exponential wall-layer error fractions.

## Files Included

- `report.md` — Complete mathematical proof, derivations, and verification tables.
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc2368.py` — Standalone reproducible symbolic/numerical verification suite.
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `7.60s`).
- `ISSUE_SUBMISSION.md` — Formatted draft matching `submit-solution.yml` (ready for SHA pinning and review).

## Reproducible Verification Command

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`:
```bash
python3 -u verify_pc2368.py
```
