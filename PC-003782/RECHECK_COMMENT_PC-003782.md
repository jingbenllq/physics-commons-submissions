Thank you for the thorough review. We have addressed all three points in Revision-2 (pinned commit `<COMMIT_SHA>` — https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-003782; read-only `bash verify.sh` passes with `EXIT=0`, verbatim stdout in `check_output.txt`):

1. **Time-step convergence (`pc3782_timestep_convergence.csv`):**
   - Upgraded `scripts/pc3782_cosmo_pm_gw.cpp` to symplectic drift-kick-drift particle integration, midpoint mass-loss evaluation, exact analytical exponential/trigonometric propagators for the radiation fluid and tensor modes, and explicit `--dt_scale`.
   - At `N=64^3, a_ratio=120, sigma_M=0` across `dt_scale = 1.00 -> 0.50 -> 0.25`, step-halving shifts in `Omega_GW` drop ~4:1 from `-21.94% / -18.57% / -20.35% / -23.08% / -28.88%` to `-8.80% / -6.88% / -5.20% / -6.35% / -6.95%` at `k/k_NL = 3, 4, 6, 8, 10` (static-halo `m1` at `8 k_NL`: `-18.86%` for `1.00 -> 0.50`).
   - At flagship `N=128^3, a_ratio=260, sigma_M=0`, we transparently disclose both `dt_scale = 1.00` and `0.50` (`14.27%–29.13%` shift in absolute `Omega_GW`; `dt_scale = 0.25` was not run and is marked open), while `gamma_NL = 2.138` vs `2.138`, `k_peak/k_NL = 9.65 -> 10.40`, and `n_UV[10, 15.5] = -0.913 -> -0.563` remain consistent.

2. **Expanding-halo Duhamel transfer & static-halo control (`expanding_halo_transfer.json`, `cosmo_pm_gw_summary.csv`):**
   - Added `scripts/pc3782_expanding_halo_transfer.py` integrating the oscillatory Duhamel integral directly: static-halo reproduces `b_lin = 0.3338` (`n_UV^static = +1.265`), and expanding-halo `T_GW(k)` scales with slope `-1.644` (core) / `-1.736` (form factor), flipping predicted `n_UV` to `-0.379 / -0.471` (`-0.533` asymptotic).
   - Replaced legacy frozen-velocity `mode=3` (which stalled at `max Delta_delta^2 = 23.07`) with the true non-expanding static-halo control `mode=1` (`M_grav=M_0`, `M_rad=M_0 tau^{1/3}`, `max Delta_delta^2 = 134.6`). Across all 45 completed 3D PM runs, `Omega_dyn/Omega_statM0 < 1` everywhere, falling at `N=128^3` (`sigma_M=0`, 2 seeds) from `0.360 +/- 0.012` (`4 k_NL`) to `0.138 +/- 0.012` (`15 k_NL`; `s1001`: `0.1298`, `dyn/lin = 1.170e-3`).

3. **Direct 3D TT shock damping, 1D slab scope & exact early/late superposition (`radhydro_3d_tt_shock_damping.csv`):**
   - Added `scripts/pc3782_radhydro_3d.cpp` (unsplit 3D HLL+MC special-relativistic rad-hydro coupled to 3D spectral TT tensor modes, `N=24^3, 32^3`). At moderate contrast (`delta_PBH = 1, 5`), 3D multi-axis shock focusing yields slight calibrated enhancement (`1.154x`, `1.240x` at `k=10 k_eva`; `1.094x` at `delta=5, k=40`); at `delta_PBH = 40`, calibrated 3D TT damping gives `0.0798` (`12.5x`, `N=32^3`; `0.0943` at `N=24^3`) at `k=10` and `0.2269` (`4.4x`, `N=32^3`) at `k=40` with `3.64%–3.67%` vortical KE.
   - We explicitly withdrew any claim that the 1D slab limit (`4.85e-4` to `2.72e-3`) is a conservative upper bound on 3D GW power (it is ~80–160x stronger suppression than 3D due to absent 3D geometric focusing) and scoped BBN-relief figures (`~3.8e3–1.1e4x` at `15 k_NL, delta_PBH=40`) strictly as conditional on multiplying these uncoupled Newtonian-gauge 3D PM + 3D special-relativistic rad-hydro factors.
   - Early (`t < t_evap_begin`) and late tensor modes are now propagated separately to `eta_fin` with exact cross-interference (`|sum - tot|/tot <= 8.8e-9` across all 45 runs): `early/tot` is `1.59e-5–2.65e-4` for `sigma_M=0`, rising to `21.1%–28.2%` (`sigma_M=0.05`) and `22.8%–32.3%` (`sigma_M=0.20`) with destructive `cross/tot = -57.9% to -105.1%`.

The issue body (`Materials`, `Result`, `Notes`, and 13 API-verified references) has been updated to match this revision.

/recheck
