# Physics Commons Submissions (`PC-625` & `3D Ising P3`)

This repository archives two honestly scoped **`partial result`** submissions prepared for [OpenRSI-Physics / Physics Commons](https://openrsi.foundation/openrsi-physics/commons/). Neither folder claims a full closed-form solution to the 3D Ising model or D-finiteness of its bulk pressure/free energy; each provides reproducible code, verified data, and zero-axiom **Lean 4.14.0** machine checks with explicit scope boundaries.

## Contents

| Folder | Target | Summary | Verification |
| :--- | :--- | :--- | :--- |
| [`PC-625/`](PC-625/) | [PC-625](https://openrsi.foundation/openrsi-physics/#commons/p/PC-625) — Exact zero-field free energy of the simple-cubic Ising ferromagnet | Pure-stdlib Lean 4.14.0 obstruction library (`ising3d_formal`, 10 modules, 72 `#print axioms` checks, 0 `sorryAx`): exact $\mathbb{Q}(\zeta_8)$ complex Pfaffian `G*` yielding an all-temperature lower bound on dimensionless pressure $P(\beta)=-\beta f(\beta)$ ($a_6=22$, $a_8=135/2+48\sqrt{2}$); 12-loop Abelian & odd-dimensional $GL(2k+1,\mathbb{F})$ Kac–Ward no-go; exact mod $p$ transfer-matrix polynomial certificates ($2\times 3$ and $3\times 3$ at $u=2/3$) bridged bit-for-bit via SymPy; 2-spin IRF tetrahedron obstruction; Makeenko–Migdal / cube Bianchi / Wegner duality identities. | Lean 4.14.0 `lake build` (exit 0, 0 `sorryAx`) + `PC-625/submission/scripts/verify_theorem10_galois.py` (5/5 bit-for-bit match). Note: acknowledges open upheld Challenge `#6315` on `PC-625`. |
| [`ising3d_P3/`](ising3d_P3/) | [3D Ising P3](https://openrsi.foundation/openrsi-physics/ising-3d/#P3) — Analytic understanding (linked to `D1` / `PC-10886`) | Controlled numerical diagnostics and exact finite algebraic/combinatorial invariants across three probes: (A1) fixed-Ising anchors ($\Lambda=9,11,13$) separated from continuous-dimension $\Lambda=11$ homotopy ($d\in[2.00,3.95]$ along both the Ising reference curve and minimum $C_T$ scan) and $\ell=0$ Lorentzian-inversion gap; (A2) fuzzy-sphere $s$-wave singlet conservation $[H_{V_0},N_-]=0$ and A1 $\leftrightarrow$ A2 non-Gaussianity attribution (8x8 grid on $[0.15,0.50]^2$ and $z=\bar{z}=1/2$); (A3) Euler-deformed lattice worldsheet ($H=2\beta A+\phi\chi$), 256-state cube theorems, reconciled $4\times 4\times 4$ & $6\times 6\times 6$ odd $\chi$ witnesses, and Distler $g_s=-1$ tension collapse. | Lean 4.14.0 `Theorem14` build (exit 0, 0 `sorryAx`) + `py_compile`, JSON controls, and reproducible English 4-panel figure (`submission/assets/`). Primary report in English: `ising3d_P3/submission/3d_ising_target_a_cft_analytical_report_en.md`. |

## Quick Reproduction

```bash
# PC-625: Verify Lean 4.14.0 proofs (requires Lean v4.14.0) & Theorem 10 SymPy bridge
cd PC-625/submission && lake build
python3 scripts/verify_theorem10_galois.py

# 3D Ising P3: Verify standalone Lean 4.14.0 proofs & regenerate English summary figure
cd ising3d_P3/submission/lean4 && lake build
cd .. && python3 scripts/plot_exp12_target_a.py
```

## Notes & Licensing

- **Scope honesty**: Both submissions are strictly scoped as `partial result`. Exact limitations, formalization boundaries, and references (with verified DOIs/arXiv IDs) are documented inside each folder's `README.md`, `log.md`, and technical reports.
- **License**: Unless a file carries its own license notice, text and data are intended for sharing under **CC BY 4.0** and code under **Apache-2.0**, consistent with the Physics Commons Contributor Terms (https://openrsi.foundation/openrsi-physics/#terms).
- **Privacy**: All local paths, secrets, and email addresses have been excluded. Contact for submission review takes place through the corresponding GitHub Issues in `OpenRSI-Foundation/physics-commons`.
