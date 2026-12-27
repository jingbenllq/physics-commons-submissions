# OpenRSI Physics Commons Submission — PC-12935

**Problem Title:** Sharp lower bound on higher-spin tower decay at large central charge in 4d N=2 SCFTs  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-012935/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** `0` competing solution issues (verified against `OpenRSI-Foundation/physics-commons` on 2026-12-27; 1 closed `challenge-partly-upheld` `#7694` adding irreducibility)  
**Local Replay:** Passed (`EXIT=0` in `1.39s`, pure exact `fractions.Fraction` arithmetic, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Claim Scope (`partial result`)**: Proves the sharp lower bound $\inf \alpha = \sqrt{13/27}$ for **all irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs** ($c > 20/3$, with complete census of the 6 finite-$c$ exceptions) and **all untwisted regular-punctured ADE Class $\mathcal{S}$ theories**. It does **not** prove $\alpha \ge \sqrt{13/27}$ purely from abstract 4d $\mathcal{N}=2$ bootstrap / 2d VOA axioms for arbitrary hypothetical non-Lagrangian SCFTs (where abstract axioms currently prove only $\alpha \ge 1/\sqrt{3}$).
- **Rigor Tiers**: All Lagrangian classification checks, Casimir identities, multiset completions, and discharging inequalities are verified in pure exact `fractions.Fraction` arithmetic (`verify_pc12935.py`, `EXIT=0`). The audit of 17 known non-Lagrangian building blocks compiles published anomaly coefficients and is not an exhaustive classification of unknown non-Lagrangian theories.
- **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and verification scripting were developed with AI research/coding assistance; factual errors and typos caught during audit (including the $A_{N-1}$ full-puncture formula, $N=4$ decimal rounding, and an outdated VM-outage note) were fixed prior to packaging.

## Executive Summary

Complete exact proof for all irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs ($c > 20/3$) and all untwisted regular-punctured ADE Class $\mathcal{S}$ theories: $\inf \alpha = \sqrt{13/27}$ is provably sharp, attained uniquely by unpunctured $A_1$ Class $\mathcal{S}$ theories ($g \ge 2$) at overall weak coupling. Includes:
1. Complete census of all 6 isolated finite-$c$ irreducible Lagrangian exceptions (all $c \le 20/3$, explaining closed challenge `#7694`).
2. Local discharging certificate ($\min \Delta_{\text{local}} = +1/162 > 0$) across all non-star $USp(4)$ completions.
3. Universal Hofman–Maldacena bound $\alpha^2 \ge 1/(4(a/c)-2)$ proving Corollary 2.1 for all untwisted regular-punctured ADE Class $\mathcal{S}$ theories.
4. Audit of 17 known non-Lagrangian building blocks (all exceeding $\rho = 2/27$ by more than $2.03\times$).

## Files Included

- `report.md` — Complete mathematical proof, derivations, and verification tables.
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc12935.py` — Standalone reproducible exact-arithmetic (`fractions.Fraction`) verification suite.
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `1.39s`).
- `ISSUE_SUBMISSION.md` — Formatted draft matching `submit-solution.yml` (ready for SHA pinning and review).

## Reproducible Verification Command

Requires only Python 3 standard library (`fractions`):
```bash
python3 -u verify_pc12935.py
```
