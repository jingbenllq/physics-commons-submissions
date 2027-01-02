# Title
[PC-003782] Solution: Time-converged 3D PM+evaporation GW suite (with early-eMD phase control), exact expanding-halo Duhamel transfer, and direct 3D relativistic TT shock damping for nonlinear PBH domination

# Body
### Problem

PC-003782 Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination (https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/)

### Which open part does this address?

Partial result (Revision-3 of `#17826`, resolving both remaining review points in `Schuture` comment `8300106082`, building on Revision-2 which resolved comment `8277149012`) addressing the open nonlinear regime `k_NL < k < k_UV` of PBH-domination SIGWs within an explicitly scoped **Newtonian-gauge 3D PM + Hawking evaporation + linearized 3D acoustic radiation** suite coupled with an **independent 3D conservative special-relativistic radiation-hydrodynamics + exact 3D TT GW shock-damping solver**: (i) GW-phase timestep enforcement (`deta_gw`) throughout all eras including `t < t_evap_begin`, exact midpoint onset boundary snap, quasi-static matter-era quadrupole subtraction eliminating step-function quench artifacts, and verified time-step convergence for extended masses (`sigma_M = 0.05, 0.20`) at `N=32^3` (3-level) and `N=64^3` (2-level); (ii) symbol-for-symbol alignment of the expanding-halo Duhamel integral equations (with `omega_k * tau_fr >> 1` condition) and removal of the `q_0=1` straight-line fit; (iii) retained flagship monochromatic `N=128^3` static-halo reconciliation (`mode=1`, `k_UV/k_NL <= 15.07`); and (iv) direct 3D TT GW shock damping (`N=24^3, 32^3`, `delta_PBH <= 40`). **Full coupled 3+1D BSSN/CCZ4 relativistic radiation hydrodynamics, re-running `N=128^3` with Revision-3 early-`deta_gw` and `dt_scale=0.25`, and sub-grid hard PBH binary mergers (`k >> k_UV`) remain explicitly OPEN.**

### Earlier submissions this builds on

Revision-3 of open submission `#17826` (Rev-1 commit `3e095a1b135a0f250c043a9e88387f18aa1b0395`; Rev-2 commit `f7ef256b99dfc3dcfc940fc4fdeb5e5c2a8f0910`), resolving comment `8300106082` (and previously comment `8277149012`) and building on prior open submission `#14941` (`accepted = 0` on `PC-003782`).

### Result

Verified by read-only portable replay `bash verify.sh` (`EXIT=0`, verbatim stdout in `check_output.txt`, curated metrics in `data/pc3782_master_metrics.json`, SHA-256 manifest in `submission/manifest.json`):

1. **Early-eMD `deta_gw` Phase Control, Extended-Mass Convergence & Static-Mode Subtracted Early/Late Split (`data/rev3/`, `data/pc3782_timestep_convergence.csv`, resolves `#17826` comment `8300106082` Point #1):**
   - Updated `scripts/pc3782_cosmo_pm_gw.cpp` to enforce `deta_gw = 0.45 * dt_scale / k_res` during `t < t_evap_begin`, snap onto `t_evap_begin` with the exact midpoint step `deta_end = dt_rem / (a + 0.5 * Hc * dt_rem)`, and transfer the quasi-static matter-era quadrupole `u_stat = F_prev / max(k^2 - 0.5*Hc^2*Om_m, 0.01*k^2)` from `u_early` to `u_late` at `t_evap_begin` (exact superposition residual `<= 7.41e-9` across all 23 clean post-snap runs).
   - **3-level `N=32^3, a_ratio=60` (`dt_scale = 1.00 -> 0.50 -> 0.25`, `k/k_NL in [1.5, 5.5]`):** `Omega_GW_tot` step-halving shifts shrink to `0.83%–2.01%` (`sigma_M=0.00`), `0.54%–2.14%` (`0.05`), and `0.59%–2.56%` (`0.20`); propagated early ratio `e2/e4 = 0.975–0.990` (`0.00`), `0.998–1.000` (`0.05`), and `0.999–1.000` (`0.20`).
   - **2-level `N=64^3, a_ratio=120` (`dt_scale = 1.00 -> 0.50`, `k/k_NL in [1.5, 8.9]`):** `Omega_GW_tot` shifts are `3.47%–6.40%` (`0.00`), `1.85%–13.78%` (`0.05`), and `1.44%–12.32%` (`0.20`); early ratio `e1/e2 = 0.928–0.999` (`0.00`), `0.969–1.007` (`0.05`), and `0.969–0.999` (`0.20`), eliminating the prior `4530x` (`legacy_N64`) jump.
   - **Quench-artifact withdrawal & extended-mass finding:** Legacy Rev-2 `early/tot = 21%–32%` and `cross/tot = -58% to -105%` (and linear `m=2` `35.8% / -67.0%`) are **withdrawn**. In clean post-snap `N=64^3` (`dt_scale=0.50`), `early/tot` drops to `1.40e-9–3.73e-6` (`0.00`), `6.31e-5–3.67e-3` (`0.05`), and `1.38e-4–5.23e-3` (`0.20`). Linear `m=2` gives `<= 0.70%` at `N=32^3`, `<= 0.27%` at `N=64^3 sig=0.05`, and `<= 0.14%` for `k >= 2.77 k_NL` at `N=64^3 sig=0.20` (`2.43%` only at the `k=1.13 k_NL` destructive dip). Across `N=64^3` extended-mass runs, `dyn/statM0 = 0.462–0.826` (`0.05`) and `0.515–0.718` (`0.20`), while nonlinear clustering enhances total GW power by `dyn/lin = 1.50–6.22x` relative to the strongly suppressed extended-mass linear control.

2. **Aligned Expanding-Halo Duhamel Transfer & Removal of `q_0=1` Fit (`scripts/pc3782_expanding_halo_transfer.py`, `data/expanding_halo_transfer.json`, resolves `#17826` comment `8300106082` Point #2):**
   - `report.md` §§1–2 now match the code symbol-for-symbol: `I_Phi(Omega_k; A_0, q_0) = int_0^1 dtau [dPhi_m/dtau] exp(i Omega_k tau)` with `Omega_k = (2/(3 sqrt(3))) (k/k_eva)` and non-inverted `R(tau)/R_0 = (tau^2 + tau_fr^2)^(-1/6) (1 + tau_fr^2)^(1/6)`.
   - Explicitly states Case A (`Omega_k * tau_fr >> 1 => S_vir^4 ~ k^(-9/5)`, `n_UV -> -8/15`) and Case B (`Omega_k * tau_fr << 1 => |I_dyn| ~ Omega_k^(-2/3)`). Over `[1, 16] k_NL`, `Omega_k * tau_fr = 4.24 -> 1.61` (pre-asymptotic transition), giving static `b_lin = 0.3338` (`n_UV^static = +1.265`) and core (`q_0=0`) slope `-1.644` (`n_UV^dyn = -0.379`).
   - Removed the `q_0=1` straight-line fit (`-1.736` / `-0.471`); replaced by the measured oscillatory range `[5.021e-7, 8.405e-4]` on `[3, 12] k_NL`.

3. **Retained Monochromatic Flagship `N=128^3`, Direct 3D TT Shock Damping & `Module 1A`:**
   - Retained `rev1` monochromatic `N=128^3` 2-seed ensemble (`sig=0.00`, `k_UV/k_NL = 15.07`, pre-Rev-3 early `deta_gw`, `dt=1.00->0.50` shift `14.27%–29.13%`): `dyn/statM0 = 0.360 +/- 0.012` (`4 k_NL`) to `0.138 +/- 0.012` (`15 k_NL`; `s1001`: `0.1298`, `dyn/lin = 1.170e-3`), `n_UV[10, 15.5] = -0.563` (`dt=0.50`) vs static `+0.420/+0.537` and linear `+3.240`.
   - Direct 3D HLL+MC special-relativistic rad-hydro + 3D spectral TT GW (`N=24^3, 32^3`): moderate-contrast enhancement (`1.154x, 1.240x` at `k=10 k_eva`; `1.094x` at `k=40 k_eva`) and high-contrast (`delta_PBH=40, N=32^3`) suppression to **`0.0798`** (`12.5x`, `k=10`) and **`0.2269`** (`4.4x`, `k=40`) with `3.64%–3.67%` vortical KE. The 1D slab limit (`4.85e-4` to `2.72e-3`) is ~80–160x stronger suppression and is **not** a conservative upper bound on 3D GW power.
   - Exact 2-body Kepler & 63 direct 3D N-body Plummer-cluster runs (`Module 1A`): `alpha: 1.000 -> 1.825`, `R_half(M=0.5)/R_0: 1.004 -> 1.878`, `W_late(k R_0=2) = 0.2693` at `A_0=0.015`.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Read-only replay of bash verify.sh compiled all 4 C++17 solvers with OpenMP, verified exact Kepler + fresh-vs-curated Duhamel transfer (<1e-6, updated schema), live N=32^3 mono m0/m1 + ext-mass sig=0.05 dt=1->0.5 + linear m2 quench-free check + live N=16^3 3D rad-hydro TT GW regressions, and asserted all curated Rev-3 and retained datasets with EXIT=0 (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-003782

### AI trajectory

not exported (complete derivations, C++17/Python scripts, curated data tables, 3 figures, and verbatim `check_output.txt` are archived in Materials)

### Sources used

- https://arxiv.org/abs/1904.12878 (K. Inomata, K. Kohri, T. Nakama, and T. Terada, JCAP 10 (2019) 071)
- https://arxiv.org/abs/1904.12879 (K. Inomata, K. Kohri, T. Nakama, and T. Terada, Phys. Rev. D 100, 043532, 2019)
- https://arxiv.org/abs/2003.10455 (K. Inomata, M. Kawasaki, K. Mukaida, T. Terada, and T. T. Yanagida, Phys. Rev. D 101, 123533, 2020)
- https://arxiv.org/abs/2010.11573 (T. Papanikolaou, V. Vennin, and D. Langlois, JCAP 03 (2021) 053)
- https://arxiv.org/abs/2012.08151 (G. Domènech, C. Lin, and M. Sasaki, JCAP 04 (2021) 062)
- https://arxiv.org/abs/2207.11041 (T. Papanikolaou, JCAP 10 (2022) 089)
- https://arxiv.org/abs/2109.01398 (G. Domènech, Universe 7, 398, 2021)
- https://arxiv.org/abs/1002.3278 (K. Jedamzik, M. Lemoine, and J. Martin, JCAP 04 (2010) 021)
- https://arxiv.org/abs/2012.09255 (I. Dalianis and C. Kouvaris, JCAP 07 (2021) 046)
- https://arxiv.org/abs/2212.00425 (B. Eggemeier, J. C. Niemeyer, K. Jedamzik, and R. Easther, Phys. Rev. D 107, 043503, 2023)
- https://arxiv.org/abs/2403.15126 (I. Dalianis and C. Kouvaris, JCAP 10 (2024) 006)
- https://arxiv.org/abs/2409.12125 (G. Domènech and J. Tränkle, Phys. Rev. D 111, 063528, 2025)
- https://arxiv.org/abs/2511.07266 (K. Inomata, K. Kohri, and T. Terada, Rev. Mod. Phys. 98, 045001, 2026)

### Tools used

C++17 (`g++` with OpenMP), Python 3 (`numpy`, `scipy`, `matplotlib`), and AI research/coding assistants.

### AI models and settings

_No response_

### Harness

_No response_

### Approximate AI working time

_No response_

### Tokens or cost

_No response_

### Contributors

Jingben Liao | Huazhong University of Science and Technology | https://orcid.org/0009-0008-2732-7720 | jingbenllq | solver

### Notes

- Exact claim scope: `partial result` — Newtonian-gauge 3D PM + Hawking evaporation + linearized 3D acoustic radiation (23 clean post-snap Rev-3 runs at `N=32^3, 64^3` + 45 retained `rev1` runs including flagship monochromatic `N=128^3`, `k_UV/k_NL <= 15.07`), exact 2-body Kepler & 63 direct 3D N-body Plummer-cluster runs, exact expanding-halo Duhamel transfer, and an independent 3D conservative special-relativistic rad-hydro + TT GW shock-damping audit (`N=24^3, 32^3`, `delta_PBH <= 40`).
- Legacy Rev-2 `early/tot = 21%–32%` / `cross/tot = -58% to -105%` extended-mass claims and the `q_0=1` straight-line fit (`-1.736` / `-0.471`) have been explicitly withdrawn.
- Explicitly OPEN: fully coupled 3+1D BSSN/CCZ4 relativistic radiation hydrodynamics, re-running `N=128^3` with Revision-3 early-eMD `deta_gw` and `dt_scale=0.25` (retained `rev1` monochromatic `N=128^3` shows `14.3%–29.1%` shift between `dt_scale=1.00` and `0.50`), and sub-grid hard PBH binary mergers (`k >> k_UV`). The 1D slab limit (`4.85e-4` to `2.72e-3`) is ~80–160x stronger than 3D and is not a conservative upper bound on 3D GW power; BBN-relief factors remain conditional on the uncoupled 3D synthesis.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. All hardcoded sandbox paths, personal emails, and `__pycache__` artifacts have been excluded.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
