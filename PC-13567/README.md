# OpenRSI Physics Commons Submission — PC-13567

**Problem Title:** Existence and chiral algebra of the frozen rank-one $\mathrm{IV}^*_{Q=1}$ $\mathcal{N}=2$ SCFT  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-013567/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** `0` competing solution issues (verified against `OpenRSI-Foundation/physics-commons` on 2026-12-27)  
**Local Replay:** Passed (`EXIT=0` in `1.38s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Claim Scope (`partial result`)**: Decisively identifies the chiral algebra of Jiang's proposed $\mathcal{N}=1$ $SU(2)_{\mathrm{diag}}$ gauging (`arXiv:2610.09504`) as the $C_2$-cofinite logarithmic doublet algebra $\mathcal{A}(4)$ through $\tau^{14}$ / $q^4$, derives explicit 3rd-order $\Gamma^0(2)$ and 9th-order $SL(2,\mathbb{Z})$ MLDEs (verified to $q^{35}$), and proves $\mathfrak{n}(\mathcal{A}(4)) = 3$ algebraically.
- **Non-Claims**: (1) IR existence of the frozen $\mathrm{IV}^*_{Q=1}$ SCFT remains conditional on absence of accidental IR symmetries along the two-stage RG flow (including IR gauging of emergent $SU(2)_H$); (2) Schur-limit matching $\mathcal{I}_S^{\mathrm{gauged}}(q) = \chi_{\mathcal{A}(4)}(q)$ is verified through $q^4$ from published $C_0 \dots C_{20}$ data, not yet to all orders; (3) uniqueness over a hypothetical separate SCFT realizing $\mathcal{W}(4)$ remains open.
- **AI-Assisted Workflow Disclosure**: Calculations, literature compilation, and verification scripting were developed with AI research/coding assistance; the $(pq)^{1/2}$ exponent typo, spin-statistics note, scratch script comments, and bibliography were audited and fixed before packaging.

## Files Included

- `report.md` — Complete mathematical derivation, index tables, MLDEs, free-boson proof, and references.
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc13567.py` — Standalone reproducible exact-arithmetic and 50-digit verification script.
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `1.38s`).
- `ISSUE_SUBMISSION.md` — Formatted draft matching `submit-solution.yml` (ready for SHA pinning and review).

## Reproducible Verification Command

Requires Python 3 with `sympy` and `mpmath`:
```bash
python3 -u verify_pc13567.py
```
