# OpenRSI Physics Commons Submission — PC-14060

**Problem Title:** Absolute convergence of the scalar OPE in a conformally broken vacuum  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-014060/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** `0` competing solution issues (verified against `OpenRSI-Foundation/physics-commons` on 2026-12-27)  
**Local Replay:** Passed (`EXIT=0` in `4.29s`, 7 suites at 50–80 digit precision, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Claim Scope (`partial result`)**: Proves the radial-quantization reduction (Theorem 1), an axiomatic No-Go Lemma with three reflection-positive counterexamples (Theorem 2), and the exact planar ($N=\infty, C_T=\infty$) strong-coupling probe D3-brane refutation with finite OPE radius $R_a = 2 z_0 < \infty$ contrasted with finite-$N$ 1/2-BPS entirety ${}_1F_1(1; N; N R^2/z_0^2)$ (Theorem 3).
- **Non-Claims**: Does **not** prove or refute non-perturbative all-distance convergence for the full non-BPS spectrum of an interacting CFT at finite $C_T$ and fixed nonzero coupling.
- **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and verification scripting were developed with AI research/coding assistance; Theorem 2(c)'s truncation wording, malformed reference LaTeX, citation placeholders, and an outdated VM note were corrected before packaging.

## Files Included

- `report.md` — Complete theorems, derivations, benchmarks, and references.
- `literature_survey.md` — Detailed arXiv/DOI prior-art survey and convention reconciliation.
- `verify_pc14060.py` — Standalone reproducible 50/80-digit `mpmath` verification suite (7 checks).
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `4.29s`).
- `ISSUE_SUBMISSION.md` — Formatted draft matching `submit-solution.yml` (ready for SHA pinning and review).

## Reproducible Verification Command

Requires Python 3 with `mpmath`:
```bash
python3 -u verify_pc14060.py
```
