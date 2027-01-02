# Title
[PC-003782] Solution: Time-converged 3D PM+evaporation GW suite, exact expanding-halo Duhamel transfer, and direct 3D relativistic TT shock damping for nonlinear PBH domination

# Body
### Problem

PC-003782 Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination (https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/)

### Which open part does this address?

Partial result (Revision-2 of `#17826`, resolving all three technical review points in `Schuture` comment `8277149012`) addressing the open nonlinear regime `k_NL < k < k_UV` of PBH-domination SIGWs within an explicitly scoped **Newtonian-gauge 3D PM + Hawking evaporation + linearized 3D acoustic radiation** suite coupled with an **independent 3D conservative special-relativistic radiation-hydrodynamics + exact 3D TT GW shock-damping solver**: (i) second-order time-step refinement (`N=64^3` 3-level `dt_scale=1.00->0.50->0.25` and `N=128^3` 2-level `1.00->0.50`); (ii) exact expanding-halo Duhamel transfer integration and true non-expanding static-halo control (`mode=1`, `M_grav=M_0`) across 45 completed 3D PM runs (`k_UV/k_NL <= 15.07`); (iii) direct 3D TT GW shock damping (`N=24^3, 32^3`, `delta_PBH <= 40`) contrasting moderate-contrast focusing against high-contrast suppression and the stronger 1D slab limit; and (iv) exact propagated early+late+cross linear tensor superposition at `eta_fin`. **Full coupled 3+1D BSSN/CCZ4 relativistic radiation hydrodynamics, `N=128^3 dt_scale=0.25`, and sub-grid hard PBH binary mergers (`k >> k_UV`) remain explicitly OPEN.**

### Earlier submissions this builds on

Revision-2 of open submission `#17826` (commit `3e095a1b135a0f250c043a9e88387f18aa1b0395`), addressing all three review points in comment `8277149012` and prior open submission `#14941` (`accepted = 0` on `PC-003782`).

### Result

Verified by read-only portable replay `bash verify.sh` (`EXIT=0`, verbatim stdout in `check_output.txt`, curated metrics in `data/pc3782_master_metrics.json`, SHA-256 manifest in `submission/manifest.json`):

1. **Time-Step Convergence Audit (`data/pc3782_timestep_convergence.csv`, resolves `#17826` Point #1):**
   - Upgraded `scripts/pc3782_cosmo_pm_gw.cpp` with symplectic drift-kick-drift particle integration, midpoint mass-loss evaluation, exact analytical exponential/trigonometric propagators for radiation and tensor modes, and explicit `--dt_scale`.
   - At `N=64^3, a_ratio=120, sigma_M=0` (`dt_scale=1.00 -> 0.50 -> 0.25`), step-halving shifts in `Omega_GW` drop ~4:1 from `-21.94% / -18.57% / -20.35% / -23.08% / -28.88%` to `-8.80% / -6.88% / -5.20% / -6.35% / -6.95%` at `k/k_NL = 3, 4, 6, 8, 10` (static-halo `m1` at `8 k_NL`: `-18.86%` for `1.00 -> 0.50`).
   - At flagship `N=128^3, a_ratio=260, sigma_M=0` (`dt_scale=1.00 -> 0.50`; **`dt_scale=0.25` was not run**), absolute `Omega_GW` shifts by `14.27%–29.13%` (`4–15 k_NL`), while `gamma_NL = 2.138` vs `2.138`, `k_peak/k_NL = 9.65 -> 10.40`, and post-turnover UV slope `n_UV[10, 15.5] = -0.913 -> -0.563` (analytic `-8/15 = -0.533`).

2. **Exact Expanding-Halo Duhamel Transfer & True Static-Halo Control (`data/expanding_halo_transfer.json`, `data/cosmo_pm_gw_summary.csv`, resolves `#17826` Point #2):**
   - Exact oscillatory Duhamel quadrature reproduces static-halo `b_lin = 0.3338` (`n_UV^static = +1.265`) and expanding-halo `T_GW(k)` slope `-1.644` (core, `q_0=0`) / `-1.736` (with form factor, `q_0=1`), flipping predicted `n_UV` to `-0.379 / -0.471` (`-0.533` asymptotic).
   - Replaced legacy frozen-velocity `mode=3` (stalled at `max Delta_delta^2 = 23.07`) with true non-expanding static-halo control `mode=1` (`M_grav=M_0`, `M_rad=M_0 tau^{1/3}`, `max Delta_delta^2 = 134.6`). Across all **45 completed 3D PM runs**, `Omega_dyn/Omega_statM0 < 1` at every wavenumber.
   - Flagship `N=128^3` 2-seed monochromatic ensemble (`sigma_M=0`, `k_UV/k_NL = 15.07`): `Omega_dyn/Omega_statM0` drops monotonically from `0.360 +/- 0.012` (`4 k_NL`) to `0.338 +/- 0.004` (`6`), `0.279 +/- 0.008` (`8`), `0.229 +/- 0.010` (`10`), `0.187 +/- 0.016` (`12`), and `0.138 +/- 0.012` (`15 k_NL`, single seed `s1001`: `0.1298`, `dyn/lin = 1.170e-3`). Static-halo `m1` remains positive (`+0.420 / +0.537`) and linear `m2` rises (`+3.240`).
   - Exact 2-body Kepler & 63 direct 3D N-body Plummer-cluster runs (`Module 1A`) remain verified (`alpha: 1.000 -> 1.825`, `R_half(M=0.5)/R_0: 1.004 -> 1.878`, `W_late(k R_0=2) = 0.2693` at `A_0=0.015`).

3. **Direct 3D Special-Relativistic TT GW Shock Damping & Exact Early/Late Tensor Superposition (`data/radhydro_3d_tt_shock_damping.csv`, resolves `#17826` Point #3):**
   - New unsplit 3D HLL+MC special-relativistic radiation hydrodynamics coupled directly to 3D spectral TT tensor modes (`N=24^3, 32^3`, `delta_PBH <= 40`, `k/k_eva in {10, 40}`): calibrated against each grid's `delta_PBH=0.01` baseline, moderate contrasts show slight multi-axis shock-focusing enhancement (`1.154x` at `delta=1, k=10`; `1.240x` at `delta=5, k=10`; `1.094x` at `delta=5, k=40`), while high contrast (`delta_PBH=40`) suppresses 3D TT GW power to **`0.0798`** (`12.5x`, `N=32^3`; `0.0943` at `N=24^3`) at `k=10 k_eva` and **`0.2269`** (`4.4x`, `N=32^3`; `0.260` at `N=24^3`) at `k=40 k_eva` with `3.64%–3.67%` vortical KE.
   - The 1D slab limit (`4.85e-4` to `2.72e-3`) is **~80–160x stronger (lower residual power) than 3D** due to absent 3D geometric shock focusing and is **not** a conservative upper bound on 3D GW power. Any BBN-relief factor (`~3.8e3–1.1e4x` at `15 k_NL, delta_PBH=40`) is strictly conditional on multiplying these uncoupled 3D PM + 3D special-relativistic rad-hydro results.
   - Exact early+late+cross linear tensor superposition propagated to `eta_fin` closes to `<= 8.8e-9` across all 45 runs: at `N=128^3`, `early/tot` is `1.59e-5–2.65e-4` for `sigma_M=0` (`|cross/tot| <= 2.28e-3`), rising to `21.1%–28.2%` (`sigma_M=0.05`) and `22.8%–32.3%` (`sigma_M=0.20`) with destructive `cross/tot = -57.9% to -105.1%`.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Read-only replay of bash verify.sh compiled all 4 C++17 solvers, verified exact Kepler + fresh-vs-curated Duhamel transfer (<1e-6), live N=32^3 PM (m0 vs m1) and N=16^3 3D rad-hydro TT GW regressions, and asserted all curated datasets with EXIT=0 (verbatim log in check_output.txt).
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

- Exact claim scope: `partial result` — Newtonian-gauge 3D PM + Hawking evaporation + linearized 3D acoustic radiation (45 runs, `k_UV/k_NL <= 15.07`), exact 2-body Kepler & 63 direct 3D N-body Plummer-cluster runs, exact expanding-halo Duhamel transfer, and an independent 3D conservative special-relativistic rad-hydro + TT GW shock-damping audit (`N=24^3, 32^3`, `delta_PBH <= 40`).
- Explicitly OPEN: fully coupled 3+1D BSSN/CCZ4 relativistic radiation hydrodynamics, `N=128^3 dt_scale=0.25` step refinement (`14.3%–29.1%` shift between `dt_scale=1.00` and `0.50` in absolute `Omega_GW`), and sub-grid hard PBH binary mergers (`k >> k_UV`). The 1D slab limit (`4.85e-4` to `2.72e-3`) is ~80–160x stronger than 3D and is not a conservative upper bound on 3D GW power; BBN-relief factors remain conditional on the uncoupled 3D synthesis.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. All hardcoded sandbox paths, personal emails, and `__pycache__` artifacts have been excluded.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
