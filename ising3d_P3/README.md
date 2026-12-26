# 3D Ising P3 Submission: Controlled Numerical Diagnostics and Exact Algebraic/Combinatorial Invariants for the 3D Ising CFT

## Summary

This package addresses **3D Ising Track 1, Block P3 (*Analytic understanding*)** (`https://openrsi.foundation/openrsi-physics/ising-3d/#P3`, linked to `D1` / `PC-10886`), presenting three coordinated numerical-diagnostic and exact algebraic/combinatorial analyses across conformal bootstrap, quantum fuzzy-sphere regularization, and 3D Ising worldsheet Euler deformation, paired with pure **Lean 4.14.0 zero-axiom machine proofs** (`Theorem14_CFTFuzzyEulerInvariants.lean`):

1. **Stage A1 — Fixed-Ising Anchors ($\Lambda=9,11,13$) & Continuous-Dimension Homotopy ($d \in [2.00, 3.95], \Lambda=11$)**:
   - **Fixed-Ising anchors** (Table 1, strictly separated from the continuous-dimension homotopy): at $d=2$ ($\Delta_\sigma=1/8$), $\mathcal{D}_{\mathrm{BPZ}} = 9.7030\times 10^{-4} \to 3.4677\times 10^{-4} \to 1.4143\times 10^{-4}$ and $\Delta\Delta_{\ell=0} = 2.607878 \to 2.603231 \to 2.600567$ across $\Lambda = 9, 11, 13$; at $d=3$ ($\Delta_\sigma=0.518148806$), $\mathcal{D}_{\mathrm{BPZ}}$ saturates at $0.176287 \to 0.177514 \to 0.180059$ and $\Delta\Delta_{\ell=0} = 0.616095 \to 0.610304 \to 0.602242$. Lean 4 `Theorem14.bpz_level2_null_curve_and_d3_non_closure` formalizes the elementary algebraic inequality separating the 2D level-2 BPZ curve ($\Delta_\varepsilon^{\mathrm{BPZ}}=(8\Delta_\sigma+2)/3 \ge 2$ for $\Delta_\sigma \ge 1/2$) from the 3D Ising scalar range ($\Delta_\varepsilon \le 3/2$).
   - **Continuous-dimension $\Lambda=11$ homotopy ($\ell_{\max}=12$)**: evaluated along the literature **Ising reference curve** $\Delta_\sigma^{\mathrm{Ising}}(d)$ (Table 2a), $\mathcal{D}_{\mathrm{BPZ}}$ increases smoothly from $3.4768\times 10^{-4}$ ($d=2.00$) to $0.177718$ ($d=3.00$) and $0.260804$ ($d=3.95$), while the unsubtracted $\ell=0$ Lorentzian-inversion gap $\Delta\Delta_{\ell=0}$ shrinks monotonically from $2.603233$ ($d=2.00$) to $0.609388$ ($d=3.00$) and $0.027537$ ($d=3.95$), correlating empirically with $1 - C_T/C_T^{\mathrm{free}}$ (Pearson $r = 0.991227$, and with $\eta$ at $r = 0.995608$). Side-by-side comparison with the **minimum $C_T$ scan** (Table 2b, explicitly labeled as minimum $C_T$ points that differ from the Ising theory at finite $\Lambda=11$: $d=2.00$ hits $\Delta_\sigma=0.105, \Delta_\varepsilon=0.779544, \mathcal{D}_{\mathrm{BPZ}}=0.048980, \Delta\Delta_{\ell=0}=2.039405$; $d=3.00$ shifts to $\Delta_\sigma=0.526600, \Delta_\varepsilon=1.471298, \mathcal{D}_{\mathrm{BPZ}}=0.163854, \Delta\Delta_{\ell=0}=0.672737$; Pearson $r=0.971001$) quantifies selection-rule sensitivity.
2. **Stage A2 — Fuzzy-Sphere $s$-Wave Singlet Selection Rule ($[H_{V_0}, N_-] = 0$) & A1 $\leftrightarrow$ A2 Non-Gaussianity Attribution**:
   - By Pauli exclusion and $SU(2)$ spin-rotation invariance, the dominant $m_{\mathrm{rel}}=0$ ($J=2s$) Haldane pseudopotential $H_{V_0}$ projects purely onto spin-singlet pairs and therefore satisfies $[H_{V_0}, N_-] = 0$ and $H_{V_0}|X_+\rangle = 0$ (verified directly via ED at $N_m=6$ with `0.0` Frobenius residual; formalized in Lean 4 `Theorem14B` at the 2-spin $4\times 4$ singlet-projector level and for abstract Fock magnon-hop swaps `swapMagnon`, rather than the full second-quantized Haldane operator).
   - Explains why at tractable finite sizes ($N_m=4,6,8,10$, $h_c^*=3.15$, $V_0=4.75, V_1=1.0$), the $2.67\%$ ($146/5476$) $N_- \le 2$ subspace captures $\mathcal{F}^2 = 0.985168$ of $|\Omega\rangle$ with low orbital entanglement $S_{\mathrm{vN}} = 0.308544$, while explicitly noting that $|\langle \Omega | X_+ \rangle|^2$ decays monotonically ($0.956183 \to 0.919028 \to 0.883502 \to 0.849512$) as a finite-size overlap expected to vanish as $N_m \to \infty$.
   - Cross-framework A1 $\leftrightarrow$ A2 non-Gaussianity attribution ($\Lambda=13$): over an $8\times 8$ Euclidean grid on $[0.15, 0.50]^2$, defining each channel $\delta g_c$ as the difference between the interacting block channel and the corresponding generalized-free-field (GFF) block (so $\delta g_\varepsilon = g_\varepsilon^{\mathrm{Ising}} - g_{2\Delta_\sigma,\ell=0}^{\mathrm{GFF}}$), the $\varepsilon$-channel $\ell^2$ norm divided by the sum of the channel $\ell^2$ norms is $\|\delta g_\varepsilon\|_2 / \sum_c \|\delta g_c\|_2 = 3.780212 / 3.805000 = 99.3485\%$. Separately, at the single point $z=\bar{z}=1/2$, $g_{\mathrm{A1}}(1/2)=1.767167$ vs. $g_{\mathrm{GFF}}(1/2)=2.487577$ ($\delta g_{\mathrm{NG}}(1/2)=-0.720410$), with $\delta g_\varepsilon(1/2) = -0.724985$ ($100.64\%$ of $\delta g_{\mathrm{NG}}(1/2)$, partially offset by $\delta g_T(1/2)=+0.005684$), while $g_{\mathrm{FS}}(1/2)$ converges monotonically from $1.664119$ ($N_m=4$) to $1.727038$ ($N_m=10$) toward $g_{\mathrm{A1}}(1/2)$.
3. **Stage A3 — 3D Ising Worldsheet Local Euler Deformation ($H = 2\beta A + \phi\chi$, $g_s = e^\phi$), 256-State Cube Theorems & Distler $g_s=-1$ Sign Cancellation**:
   - Exhaustively proves in Lean 4 `Theorem14A` the 256-state cube uniform max-vertex theorem (`cube_uniform_max_vertex_theorem`) and unique majority-sign theorem (`cube_unique_majority_sign_theorem`).
   - Reconciles explicit odd $\chi$ separation witnesses on two lattice sizes:
     - **Lean 4 ($4\times 4\times 4$ periodic torus)**: `witnessSphere4` $(6, 12, 0, 2, 2, 2)$; `witnessBranchRect4` $(A, E, B, \chi_{\mathrm{naive}}, \chi_{\mathrm{BP}}, \chi_{\mathrm{NT}_+}) = (24, 48, 3, 5, 2, 2)$; `witnessOddChiBridge4` $(34, 68, 0, 7, 7, 2)$ ($\chi_{\mathrm{BP}} = 7$ vs. $\chi_{\mathrm{NT}_+} = 2$).
     - **Python `exp12c` ($6\times 6\times 6$ periodic cube controls)**: `single_branch_point_rectification` ($A=24, E_{\mathrm{base}}=48, N_{\mathrm{branch}}=1, \chi_{\mathrm{naive}}=3 \to \chi_{\mathrm{BP}}=2$); `balanced_bridge_odd_chi_witness` ($A=32, E_{\mathrm{base}}=64, N_{\mathrm{branch}}=0, V_{\max}=35, \chi_{\mathrm{BP}}=3$ vs. $\chi_{\mathrm{NT}_+}=2$).
   - On exact $3\times 3\times \infty$ transfer matrices, odd $\chi$ weight vanishes identically under `NT_+` ($\le 4.44\times 10^{-16}$) whereas `BP` carries $29.201\%$ ($3^3$) / $37.924\%$ ($3^2\times 4$) odd $\chi$ weight at $\beta=0.05$, driving Distler $g_s=-1$ cancellation $|Z_3(-1)/Z_3(+1)| = 0.415981$ and a $4.90\times$ domain-wall tension collapse ($\sigma_{\mathrm{DW}}: 0.309557 \to 0.063111$), retaining $4.849\%$ odd $\chi$ weight at $\beta_c = 0.221655$. Maps $L=6$ $(\beta,\phi)$ phase-boundary contraction and $L=8$ `NT_sym` topological hysteresis.

**Scope & Honesty Statement**: Submitted strictly as `Claim: partial result` under Block `P3` (accepted on Physics Commons `#7542` with status `AI-checked` — **not** peer-reviewed journal publication). It provides controlled numerical diagnostics and exact finite algebraic/combinatorial characterizations; it does **not** derive closed-form 3D Ising critical exponents or prove new all-orders CFT theorems.

### Defensive Scope & Finite-Size Boundaries (Read Before Citing)

- **Stage A1 (Bootstrap Diagnostics)**: Continuous-dimension curves are evaluated at finite derivative truncation $\Lambda = 11$ ($\ell_{\max} = 12$), and fixed-Ising anchors up to $\Lambda = 13$. Empirical correlations (e.g., Pearson $r = 0.991227$) are descriptive finite-$\Lambda$ diagnostics, **not** asymptotic theorems; minimum-$C_T$ points at finite $\Lambda=11$ are explicitly separated from the true Ising theory (Table 2a vs. Table 2b).
- **Stage A2 (Fuzzy-Sphere Diagnostics)**: Exact diagonalization is restricted to $N_m \in \{4, 6, 8, 10\}$; as explicitly noted above, the overlap $|\langle \Omega | X_+ \rangle|^2$ decreases monotonically with $N_m$ and is expected to vanish as $N_m \to \infty$ (it is a finite-size structural diagnostic, **not** an infinite-volume variational ansatz). Inside Lean 4, `Theorem14B` formalizes the 2-spin $4\times 4$ singlet projector and abstract Fock `swapMagnon` conservation rather than the full second-quantized Haldane Hamiltonian.
- **Stage A3 (Worldsheet Diagnostics)**: Exact transfer matrices ($3\times 3\times \infty$) and Monte Carlo scans ($L=6, 8$) serve as small-lattice benchmarks demonstrating odd-$\chi$ branch-point rectification and $g_s = -1$ sign cancellation, **not** continuum-limit phase-diagram proofs; exact combinatorial statements are restricted to the proven 256-state cube theorems and explicit $4^3$ / $6^3$ witnesses.
- **Provenance**: Prepared with AI research/coding assistance; finite diagnostics and exact Lean 4 checks are separated explicitly to prevent over-claiming beyond tested cutoffs.

## Contents (`submission/`)

- `3d_ising_target_a_cft_analytical_report_en.md`: **Primary full technical report (English)** with all verified tables (Table 1 anchors, Table 2a Ising-reference homotopy, Table 2b minimum $C_T$ comparison, Tables 3–5), reconciled witnesses, formalization boundaries, and sequentially numbered references (`1`–`21`).
- `3d_ising_target_a_cft_analytical_report.md`: Corrected Simplified Chinese companion report.
- `scripts/`: Portable scripts (`exp12a_extremal_functional_d_interp.py`, `exp12b_fuzzy_sphere_hidden_algebra.py`, `exp12c_worldsheet_gs_euler_phase.py`, `plot_exp12_target_a.py`).
- `data/`: Complete verified JSON datasets (`exp12a_*.json`, `exp12b_*.json`, `exp12c_*.json`) and `exp12_lean4_verification_log.txt`.
- `assets/`: Portable English 4-panel figure (`exp12_target_a_cft_analytical_framework.{png,svg}`).
- `lean4/`: Self-contained Lean 4.14.0 package verifying `Theorem14_CFTFuzzyEulerInvariants.lean` (plus `Theorem11` and `Cyclotomic8`).

## Reproduction Commands

```bash
# 1. Verify Lean 4.14.0 zero-axiom formal proofs (requires Lean v4.14.0)
cd submission/lean4 && lake build

# 2. Verify Python script syntax, portable imports, and regenerate English 4-panel figure
cd submission
python3 -m py_compile scripts/exp12a_extremal_functional_d_interp.py scripts/exp12b_fuzzy_sphere_hidden_algebra.py scripts/exp12c_worldsheet_gs_euler_phase.py scripts/plot_exp12_target_a.py
python3 scripts/plot_exp12_target_a.py
```

(Optional full recomputation of Stage A1–A3 datasets from scratch: run `python3 scripts/exp12a_extremal_functional_d_interp.py`, `python3 scripts/exp12b_fuzzy_sphere_hidden_algebra.py`, and `python3 scripts/exp12c_worldsheet_gs_euler_phase.py` inside `submission/`.)

## Sources Used

- Li, W. (2024). *JHEP* 2024(07), 047. https://doi.org/10.1007/jhep07(2024)047
- Poland, D., & Simmons-Duffin, D. (2022). https://doi.org/10.48550/arxiv.2203.08117
- Chang, C.-H., Dommes, V., Erramilli, R. S., Homrich, A., Kravchuk, P., Liu, A., Mitchell, M. S., Poland, D., & Simmons-Duffin, D. (2025). *JHEP* 2025(03), 136 (`arXiv:2411.15300`). https://doi.org/10.1007/JHEP03(2025)136
- Zhu, W., Han, C., Huffman, E., Hofmann, J. S., & He, Y.-C. (2023). *Phys. Rev. X* 13, 021009. https://doi.org/10.1103/PhysRevX.13.021009
- Hu, L., He, Y.-C., & Zhu, W. (2023). *Phys. Rev. Lett.* 131, 031601. https://doi.org/10.1103/PhysRevLett.131.031601
- Läuchli, A. M., Herviou, L., Wilhelm, P. H., & Rychkov, S. (2025). https://doi.org/10.48550/arxiv.2504.00842
- Rychkov, S., Simmons-Duffin, D., & Zan, B. (2017). *SciPost Phys.* 2(1), 001. https://doi.org/10.21468/SciPostPhys.2.1.001
- Caron-Huot, S. (2017). *JHEP* 2017(09), 078. https://doi.org/10.1007/JHEP09(2017)078
- Caron-Huot, S., Gobeil, Y., & Zahraee, Z. (2023). *JHEP* 2023(02), 190. https://doi.org/10.1007/jhep02(2023)190
- Iqbal, N., & McGreevy, J. (2020). *SciPost Phys.* 9(2), 019. https://doi.org/10.21468/SciPostPhys.9.2.019
- Chen, Y.-A. (2020). *Phys. Rev. Res.* 2(3), 033527. https://doi.org/10.1103/physrevresearch.2.033527
- El-Showk, S., Paulos, M., Poland, D., Rychkov, S., Simmons-Duffin, D., & Vichi, A. (2014). *Phys. Rev. Lett.* 112(14), 141601 (`arXiv:1309.5089`). https://doi.org/10.1103/PhysRevLett.112.141601
- Cappelli, A., Maffi, L., & Okuda, S. (2019). *JHEP* 2019(01), 161 (`arXiv:1811.07751`). https://doi.org/10.1007/JHEP01(2019)161
- Bonanno, C., Cappelli, A., Kompaniets, M., Okuda, S., & Wiese, K. J. (2023). *SciPost Phys.* 14(5), 135 (`arXiv:2210.03051`). https://doi.org/10.21468/SciPostPhys.14.5.135
- Viswanathan, G. M., Portillo, M. A. G., Raposo, E. P., & da Luz, M. G. E. (2022). *Entropy* 24(11), 1665. https://doi.org/10.3390/e24111665
