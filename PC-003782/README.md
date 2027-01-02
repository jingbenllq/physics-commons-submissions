# OpenRSI Physics Commons Submission — `PC-003782` (Revision-3)

**Problem Title:** Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/  
**Live Issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/17826 (`needs-changes` rev-2; this Revision-3 addresses both points from `Schuture` comment `8300106082`)  
**Claim Type:** `partial result` (Expert review)  
**Local Replay:** Portable suite `bash verify.sh` (read-only against curated `data/`; compiles all 4 C++17 solvers with OpenMP, verifies exact Kepler + Duhamel transfer equivalence + live `N=32^3` PM mono `m0`/`m1`, ext-mass `sig=0.05` `dt=1.0->0.5` convergence & linear `m=2` quench-free check + live `N=16^3` 3D rad-hydro TT GW smoke test, asserts curated Rev-3 & retained metrics; verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not equivalent to formal human peer review or journal publication).
- **Verified Revision-3 Scope (`partial result`):**
  1. **Early-eMD `deta_gw` Phase Control, Exact Boundary Snap & Static-Mode Subtracted Early/Late Split (`data/rev3/`, `data/pc3782_timestep_convergence.csv`):** Updated `scripts/pc3782_cosmo_pm_gw.cpp` to enforce `deta_gw = 0.45 * dt_scale / k_res` throughout `t < t_evap_begin`, snap exactly onto `t_evap_begin` using the midpoint step `deta_end = dt_rem / (a + 0.5 * Hc * dt_rem)`, and transfer the quasi-static matter-era quadrupole `u_stat = F_prev / max(k^2 - 0.5*Hc^2*Om_m, 0.01*k^2)` from `u_early` to `u_late` at `t_evap_begin` (preserving `u_early + u_late = u_tot` identically; max residual `7.41e-9` across all 23 clean post-snap runs).
     - **3-level `N=32^3, a_ratio=60` (`dt=1.00 -> 0.50 -> 0.25`):** `Omega_GW_tot` drifts drop to `<= 2.07%` (`sigma_M=0.00`), `<= 2.15%` (`0.05`), `<= 2.70%` (`0.20`); `Omega_GW_early_fin` ratio `e2/e4 = 0.975–0.990` (`0.00`), `0.998–1.000` (`0.05`), `0.999–1.000` (`0.20`).
     - **2-level `N=64^3, a_ratio=120` (`dt=1.00 -> 0.50`):** `Omega_GW_tot` drifts are `3.47%–6.40%` (`sigma_M=0.00`), `1.85%–13.78%` (`0.05`), `1.44%–12.32%` (`0.20`); `early` ratio `e1/e2 = 0.928–0.999` (`0.00`), `0.969–1.007` (`0.05`), `0.969–0.999` (`0.20`).
     - **Quench-artifact withdrawal & extended-mass finding:** Legacy Revision-2 `early/tot = 21%–32%` and `cross/tot = -58% to -105%` (and linear `m=2` `35.8% / -67.0%`) are **withdrawn** as step-function quench + pre-evaporation `deta_gw` artifacts. With static-mode subtraction (`dt_scale=0.50`), `early/tot` drops to `1.40e-9–3.73e-6` (`0.00`), `6.31e-5–3.67e-3` (`0.05`), `1.38e-4–5.23e-3` (`0.20`), and linear `m=2` gives `<= 0.70%` at `N=32^3`, `<= 0.27%` at `N=64^3 sig=0.05`, and `<= 0.14%` for `k >= 2.77 k_NL` at `N=64^3 sig=0.20` (`2.43%` only at the `k=1.13 k_NL` destructive dip). Across `N=64^3` extended-mass runs, `m0/m1 = 0.462–0.826` (`0.05`) and `0.515–0.718` (`0.20`), while nonlinear clustering enhances total GW power by `m0/m2 = 1.50–6.22x` relative to the strongly suppressed extended-mass linear control.
  2. **Aligned Expanding-Halo Duhamel Equations & Removal of `q_0=1` Power-Law Fit (`scripts/pc3782_expanding_halo_transfer.py`, `data/expanding_halo_transfer.json`):** `report.md` §§1–2 now match the code symbol-for-symbol (`dPhi_m/dtau` derivative, non-inverted `R(tau)/R_0 = (tau^2 + tau_fr^2)^(-1/6) (1 + tau_fr^2)^(1/6)`, explicit `omega_k * tau_fr >> 1` validity condition for `-8/15` plus Case B `omega_k * tau_fr << 1`). The straight-line fit (`-1.736` / `-0.471`) across the non-monotonic 3-decade `q_0=1` oscillation is removed and replaced by `[5.02e-7, 8.40e-4]` on `[3, 12] k_NL`.
  3. **Retained Flagship Monochromatic `N=128^3`, Direct 3D TT Shock Damping & `Module 1A`:** Retained monochromatic `N=128^3` `rev1` (`sig=0.00`, 2 seeds: `dyn/statM0 = 0.360 ± 0.012` at `4 k_NL` to `0.138 ± 0.012` at `15 k_NL`, `m0/m2 = 1.170e-3`, `n_UV[10, 15.5] = -0.563` at `dt=0.50`), direct 3D HLL+MC special-relativistic rad-hydro + TT GW (`0.0798` at `k=10 k_eva`, `0.2269` at `k=40 k_eva`, `delta_PBH=40`, `N=32^3`; moderate-contrast enhancement `1.154x, 1.240x, 1.094x`), and exact Kepler + 63 `N`-body Plummer cluster runs (`alpha: 1.000 -> 1.825`, `W_late(k R_0=2) = 0.2693`).
- **Explicit Non-Claims (What Remains OPEN):**
  - **Uncoupled Newtonian-Gauge 3D PM + 3D Special-Relativistic Rad-Hydro (Not Coupled 3+1D BSSN GR-RHD):** Conditional BBN-relief factors (`~3.8×10^3–1.1×10^4×` at `15 k_NL, delta_PBH=40`) rely on multiplying uncoupled 3D results.
  - **1D Slab Is Not a Conservative Upper Bound on 3D GW Power:** 1D slab suppression (`4.85e-4` to `2.72e-3`) is ~80–160× stronger than 3D (`0.0798` to `0.2269`).
  - **`N=128^3` Extended-Mass & Early-`deta_gw` Runs Not Re-Run:** Flagship monochromatic `N=128^3` (`dt=1.00 -> 0.50`, `14.3%–29.1%` shift) predates Revision-3 early-eMD `deta_gw` enforcement; `N=128^3` with early `deta_gw` and `dt_scale=0.25` remain OPEN.
  - **Sub-Grid Hard PBH Binaries Excluded:** Two-body hard binaries and mergers inside virialized cores (`k >> k_UV`) lie below PM softening.
- **AI-Assisted Workflow Disclosure:** Simulation code, derivations, analysis scripts, figures, and prose were developed with AI research/coding assistance and verified locally via `bash verify.sh` (`check_output.txt`).

## Reproducible Verification Command

```bash
cd PC-003782
bash verify.sh
```
(Requires `bash`, `g++` C++17 with OpenMP, and `python3` with `numpy`, `scipy`. Override Python via `PYTHON=/path/to/python3 bash verify.sh`.)
