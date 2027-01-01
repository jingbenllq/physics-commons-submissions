# `PC-003782` Submission Provenance & Integrity Manifest

`PC-003782` is an OpenRSI Physics Commons **Expert-review** problem (no automated HuggingFace `submission/` checker; matches the flat root layout of `PC-10918/`). To preserve relative asset paths inside `../report.md` and `../verify.sh` without duplicating large binary figures or datasets, all canonical deliverables reside in `../` and are indexed with deterministic SHA-256 checksums in `manifest.json`:

- Technical report: `../report.md`
- OpenRSI issue draft: `../ISSUE_DRAFT_PC-003782.md`
- Portable verification suite: `../verify.sh` (verbatim replay log in `../check_output.txt`)
- Source code, datasets, and figures: `../scripts/`, `../data/`, `../assets/`

Verify integrity from `PC-003782/`:
```bash
bash verify.sh
```
