# Work Log — 3D Ising P3 (Target A: Extremal Functionals, Fuzzy Sphere & Worldsheet Euler Invariants)

## Stage A1 (`exp12a_extremal_functional_d_interp.py`)
- Built radial Casimir conformal block engine (`PDE residual <= 9.464e-16` across `d in {2.0, 2.5, 3.0, 3.5, 4.0}`, `ell in {0, 2, 4}`) and scaled Taylor-jet crossing solver (`Lambda = 9, 11, 13`).
- Verified `d=2` Ising block (`lam_sse = 0.500000000002`, `CT/CT_free = 0.5000000010`) and `d=4` free scalar (`lam_ppp = 1.4142135625`).
- Computed continuous-dimension homotopy `d in [2.00, 3.95]` (`Lambda=11`) and analytically continued 1D Caron-Huot Lorentzian inversion (`Thomae error <= 2.111e-16`), measuring `D_BPZ(d=2, Lambda=13) = 1.4143e-4` vs `D_BPZ(d=3, Lambda=13) = 0.180059` (and `0.177514` at `Lambda=11` anchor, `0.163865` at kink scan) and empirical correlation `corr(DeltaDelta_{l=0}, 1 - C_T/C_T_free) = 0.960870`.

## Stage A2 (`exp12b_fuzzy_sphere_hidden_algebra.py`)
- Performed exact diagonalization on `N_m = 4, 6, 8, 10` (`h_c* = 3.15, V_0 = 4.75, V_1 = 1.0`) in fixed `(L_z, Z_2)` blocks (`dim_even(N_m=10) = 5476`).
- Verified exact `s`-wave singlet magnon conservation `||[H_{V0}, N_-]||_F = 0.0` and `||H_{V0}|X_+>|| = 0.0` at `N_m=6` (a consequence of Pauli exclusion and `SU(2)` invariance of the `m_rel=0` singlet pseudopotential), explaining the finite-size low-rank structure (`F^2(N_- <= 2) = 0.985168` inside `2.67%` = `146/5476` of the Hilbert space, while `|<Omega|X_+>|^2` decays monotonically `0.956183 -> 0.849512`).
- Verified conformal generator closure (`sigma -> d sigma >= 0.99668`, `eps -> d eps >= 0.99819`) and A1 <-> A2 non-Gaussianity attribution (`99.3485%` from scalar `eps` exchange at `z=zbar=1/2`).

## Stage A3 (`exp12c_worldsheet_gs_euler_phase.py`)
- Exhaustively classified all 256 `2x2x2` cube vertex configurations (`uniform_max=True`, `unique_majority=True`, 32 balanced ties at `n_+=4, f_4>0`).
- Verified `phi=0` exact `3x3xLz` transfer-matrix agreement with standard 3D Ising (`max_rel_err <= 1.132e-14`), exact odd-`chi` absence in `NT_+` (`<= 4.44e-16`), `BP` Distler `g_s=-1` cancellation (`|Z_3(-1)/Z_3(+1)| = 0.415981`, `sigma_DW` drop `4.90x` at `beta=0.05`, `4.849%` odd-`chi` remaining at `beta_c`), and complex Fisher/dilaton zeros.
- Reconciled odd-`chi` witnesses: `L=6` Python controls (`single_branch_point_rectification`: `A=24, E_base=48, N_branch=1, chi_naive=3 -> chi_BP=2`; `balanced_bridge_odd_chi_witness`: `A=32, E_base=64, N_branch=0, V_max=35, chi_BP=3` vs `chi_NT+=2`) vs. `4x4x4` Lean 4 formal witnesses (`witnessBranchRect4`: `(24,48,3,5,2,2)`; `witnessOddChiBridge4`: `(34,68,0,7,7,2)`).
- Executed C-accelerated `L=4, 6, 8` MC scans (`100` random incremental Delta-chi checks passed) mapping the `63`-point `(beta, phi)` phase diagram and strong `NT_sym` weak-coupling hysteresis (`0.7500` at `beta=0, phi=-1.4`, `0.9732` at `beta=beta_c, phi=-1.4`).

## Lean 4.14.0 Verification & Bundle Repair Audit
- Original standalone Lean 4.14.0 `lake build` log preserved verbatim in `check_output.txt` (`Theorem14`, pure stdlib, 0 `sorryAx`, 9 `#print axioms` checks). All `.lean` files left byte-identical during repair.
- Repaired citations (`Chang et al. 2025`, `Hu et al. 2023`, sequential refs `1`–`18`), reconciled `L=6` vs `4x4x4` witness numbers across all docs, calibrated P3 claims honestly, added full English report (`3d_ising_target_a_cft_analytical_report_en.md`), converted `plot_exp12_target_a.py` to portable English (`DejaVu Sans`), removed `__pycache__`, and re-verified syntax/imports/figure regeneration (`check_output.txt`).
