# OpenRSI Physics Commons — Problem 9 (`rep-face-stabilizer-rank`)

## New Asymptotic Upper Bound on Face-State Stabilizer Rank via Cross-Block Free-Leg Tree Gluing

**Main Result:**
$$\gamma_F := \lim_{m\to\infty}\frac{\log_2 \chi(|F\rangle^{\otimes m})}{m} \le \frac{\log_2 \rho(T_{\text{cross}} P_{(1,2,0)})}{32} = \mathbf{0.37330103423467218\dots} < \frac{\log_2(3945)}{32} = 0.37330654952815065\dots$$

strictly improving the prior best asymptotic upper bound (OpenRSI Discovery D43, $\log_2(3945)/32$) by $\Delta\gamma_F = 5.51529348 \times 10^{-6}$, with explicit strict improvements over $3 \cdot 3945^t$ at every finite copy count $m = 32t + 4$ for $t \ge 2$ (e.g., $\chi(|F\rangle^{\otimes 68}) \le 46{,}683{,}459$, saving $5{,}616$ terms; $\chi(|F\rangle^{\otimes 100}) \le 184{,}143{,}722{,}571$, saving $44{,}678{,}304$ terms).

In addition, this package includes:
- An official Problem 9 auto-checker file (`submission/decompositions.json`) matching accepted `#822` schema for $m \in \{1, 2, 4, 6, 8, 10, 12, 14, 18, 20\}$, reaching $\chi_{20} \le 189$ (`log2(189)/20 = 0.378112`) with exact stringified integer $\mathbb{Z}[\zeta_{12}]$ coefficients verified across all $2^{20} = 1{,}048{,}576$ amplitudes (`0` errors).
- Exact $\mathbb{Q}(\zeta_{12})$- and $\mathbb{Z}[\omega]$-certified base cubatures (`M5`, `C0`, `C1`, `C2`) and the complete $11{,}835$-term $m = 36$ unit cell verified across all $2^{18} = 262{,}144$ exact $\mathbb{Z}[\omega]$ equations.

Related prior work cited for comparison: OpenRSI-Physics Discovery D43 (`https://openrsi.foundation/openrsi-physics/discoveries/D43/`), `#822` (Qiwei Du), and `#4026` (Denis Titov).

### Defensive Scope & Epistemic Status

- **Verification Status**: Automated Problem 9 checker passed on `submission/decompositions.json` (`#8522`: `valid: true`, `level: "A"`, `milestone: "L3"`, `score: 34.8719` at commit `cd25eaa28e3a`), currently awaiting independent review (`needs-review`, **not** yet peer-reviewed).
- **What Is Rigorously Proved**: With zero floating-point reliance in any certificate or spectral step, `verify_problem9.py` and `verify_submission_json.py` prove exact $\mathbb{Q}(\zeta_{12})$ / $\mathbb{Z}[\omega]$ stabilizer decompositions up to $m=20$ ($\chi_{20} \le 189$), the $11{,}835$-term $m=36$ unit cell, and the strict asymptotic upper bound $\gamma_F \le \log_2(\rho(M))/32 = 0.37330103423467218\dots < \log_2(3945)/32$.
- **What Is *Not* Claimed**: Exhaustive optimality checks are scoped strictly to the tested `M6` (`C0`, `C1`, `C2`) $\mu_3^k$-cubature gluing topologies (`L=3, 4, 5` chains, alternating/bridged chains, and tested binary/side-decorated trees). This work does **not** prove stabilizer-rank lower bounds or rule out strictly smaller decompositions from larger base cubatures ($k \ge 7$) or non-cubature ansätze.
- **Provenance**: Prepared with AI research/coding assistance; all base cubatures were discovered via the included C solvers (`solvers/`) and verified independently by deterministic Python exact arithmetic.

---

## Independent Exact Verification (Zero Floating-Point Proof)

Requirements: Python 3.9+ with `numpy` and `mpmath`.

```bash
python3 verify_problem9.py
python3 verify_submission_json.py --build
```

Running `verify_problem9.py` completes in ~12 seconds (deterministically locked to `legA=8, legB=9, pi_ext=(1,2,0)`, reporting all 32 tied even-shift optima sharing the exact characteristic polynomial) and verifies from scratch:
1. Exact $\mathbb{Q}(\zeta_{12})$ two-qubit stabilizer basis lift $|E_x\rangle = |F\rangle^{\otimes 2} + \omega^x |G\rangle$ ($x \in \{0,1,2\}$) with Bloch vector $(1,1,1)/\sqrt{3}$.
2. Direct full-statevector $\mathbb{Q}(\zeta_{12})^{2^m}$ verification (0 errors across all $2^m$ amplitudes) for $m = 2, 4, 6, 8, 10$ (`M5`, $r=15$) and $m = 12$ (`C0`, `C1`, `C2`, each $r=24$, $4{,}096$ amplitudes each).
3. Exact integer $\mathbb{Z}[\omega]$ full-row verification for $m = 18$ ($r=120$, $512$ rows), $m = 20$ ($r=189$, $1{,}024$ rows), $m = 28$ ($r=1{,}494$, $16{,}384$ rows), and $m = 36$ (`L=4`, $r=11{,}835$, all $262{,}144$ rows — 0 bad rows).
4. Direct extraction of $T_{\text{cross}}$ from the verified $11{,}835$-point certificate, pure-integer proof that $p(3944) = -7{,}780{,}960 < 0 < p(3945) = 7{,}260{,}624$ with $p'(x) > 0$ on $[3944, \infty)$ (proving $\rho(M) < 3945$ with zero floating-point reliance), 50-digit evaluation of $\rho(M)$ and $\gamma_F$, and exact integer rank table for $m = 32t+4$ ($t=1 \dots 10$).

Running `verify_submission_json.py --build` completes in ~12 seconds and independently verifies all $2^m$ computational-basis amplitudes of `submission/decompositions.json` in exact `int64` $\mathbb{Z}[\zeta_{12}]$ arithmetic (`0/16,384` bad at $m=14$, `0/262,144` bad at $m=18$, `0/1,048,576` bad at $m=20, r=189$).

See `check_output.txt` and `submission_check_output.txt` for verbatim recorded verification outputs.

---

## Bundle Contents

- `README.md`: Overview and reproduction instructions.
- `submission/`:
  - `decompositions.json`: Official Problem 9 auto-checker input ($m \in \{1, 2, 4, 6, 8, 10, 12, 14, 18, 20\}$, $\chi_{20} \le 189$).
  - `report.md`: Clean copy of the mathematical report.
- `STABILIZER_RANK_REPORT.md`: Complete mathematical proofs, structural classification of $M_6$ ($r=24$) into 3 classes (`C0`, `C1`, `C2`), exhaustive gluing optimality checks, and finite tables.
- `log.md`: Provenance and derivation log.
- `verify_problem9.py`: Standalone deterministic exact $\mathbb{Q}(\zeta_{12})$ and $\mathbb{Z}[\omega]$ verifier.
- `verify_submission_json.py`: Exact $\mathbb{Z}[\zeta_{12}]$ builder and full-$2^m$-amplitude verifier for `submission/decompositions.json`.
- `check_output.txt`, `submission_check_output.txt`: Verbatim verification outputs (`0` errors across all checks).
- `certificates/`:
  - `canonical_base_cubatures.json` (`M5`, `C0`, `C1`, `C2` exact $\mathbb{Z}[\omega]/27$ certificates)
  - `glued_m20_r189.json` ($m=20$, $r=189$ exact certificate)
  - `glued_m36_r11835_unit_cell.json` ($m=36$, $r=11{,}835$ exact unit cell + cross-block transfer matrix)
  - `asymptotic_record_summary.json` (machine-readable summary, char poly, integer proof, $t=1 \dots 10$ table)
- `solvers/`: Clean-room C discovery solvers (`cubature_full.c`, `cubature_orbit.c`).
- `figures/`: `make_figure.py` and regenerated convergence/transfer-matrix plots (`face_state_asymptotic_breakthrough.png`, `.svg`).
