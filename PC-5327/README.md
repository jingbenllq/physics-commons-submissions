# OpenRSI Physics Commons Submission — PC-5327

**Problem Title:** Analytic scalar four-point amplitudes maximizing the lightest spin-two coupling  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-005327/  
**Evaluation Mode:** Official `Lean checker` (targets formal Lean 4 proof of interior maximizer attainment; **this submission is a non-Lean `partial result`**)  
**Live Competition Audit:** `0` competing solution issues (verified against `OpenRSI-Foundation/physics-commons` on 2026-12-27)  
**Local Replay:** Passed (`EXIT=0` in `30.10s`, 81/81 Python checks, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and Physics Commons listings do **not** constitute formal peer review or journal publication.
- **Claim Scope (`partial result`) & `Lean checker` Boundary**: This package does **not** construct a closed-form interior ($\mu_c > 1$) meromorphic maximizer and does **not** include a Lean 4 proof, so it does not target the automated `Lean checker`. Instead, it establishes five structural/obstruction theorems (Theorems A–E) and globally certified primal-dual LP bounds (`k_max <= 14`) verified by `verify_pc5327.py` (`81/81` checks PASS, `EXIT=0`).
- **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and verification/plotting scripts were developed with AI research/coding assistance; Theorem A's Phragmén–Lindelöf justification, Ref `[7]` author names, internal link prefixes, citation tags, and a scratch comment in `verify_pc5327.py` were audited and fixed before packaging.

## Files Included

- `report.md` — Complete theorems (A–E), certified LP tables, deformed-string comparisons, and references.
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc5327.py` — Standalone reproducible symbolic/numerical verification suite (81 checks).
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `30.10s`).
- `pc5327_bounds_and_spectrum.png`, `pc5327_bounds_and_spectrum.svg` — Summary figure of bounds, Stieltjes–Bessel convergence, extremal trajectories, and certified dual functional.
- `ISSUE_SUBMISSION.md` — Formatted draft matching `submit-solution.yml` (ready for SHA pinning and review).

## Reproducible Verification Command

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`:
```bash
python3 -u verify_pc5327.py
```
