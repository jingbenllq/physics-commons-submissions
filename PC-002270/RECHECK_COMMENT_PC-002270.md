Thank you for the thorough review. We have addressed all three points in Revision-2 (pinned commit `<COMMIT_SHA>` — https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-002270; read-only `bash verify.sh` passes with `EXIT=0`, verbatim stdout in `check_output.txt`):

1. **Late-time saturation, direct bracketing & multi-seed UQ (`pc2270_late_time_saturation.csv`, `pc2270_accuracy_boundaries.csv`):**
   - Extended flagship `N=48^3` antithetic runs to `k_* eta = 240` (`A=3e-3`: `-5.729% -> -5.675%`; `A=5e-3` def.: `-7.420% -> -7.053%`, max rel. drift `4.95%`; `A=5e-3` zero-dissipation `nu=0, c_av=0` to `eta=200`: `-7.141% -> -6.973%`; `A=1e-2, c_av=0.35`: `-10.172% -> -9.683%`) and paired `N=64^3` (`A=5e-3`) to `eta=160` (`-7.701% -> -7.791%`, `4.52%` vs `N=48^3`).
   - Expanded the `N=48^3` grid to **32 runs** (`clip_frac == 0`) with multi-seed ensembles across all 5 regimes (`n=2–5`, rel. SD `0.5%–14.0%`, combined in quadrature with `4.95%` late-time and `4.52%` grid budgets), directly bracketing **14 of 15** `1%/5%/10%` thresholds (including `USR Strong beta=+4`: `(1.08+/-0.08)e-4 / (5.60+/-0.39)e-4 / (1.17+/-0.08)e-3`). The sole unbracketed corner (`Gaussian Broad 10%`) sits above the `A=1.6e-2` shock-onset ceiling and is labeled `extrapolated_above_shock_ceiling`.

2. **Step- & grid-converged antithetic `pert4` decomposition (`pc2270_pert4_decomposition.csv`):**
   - Added `--pert_anti 1` (`+/-zeta_g` pairing before the USR log map) with `ham_tol=1e-12`: Gaussian `R23 == 0.000%` identically (vs raw `+1.071%`).
   - Verified `O(e1^2)` step convergence across `e1 = 0.15 -> 0.075 -> 0.0375` (`N=32^3, eta=120`): Gaussian (`A=3e-3, beta=0`) `R24 = -16.004% -> -16.333% -> -16.418%` (ratio `3.87`, `R33 = +8.030%`); USR (`A=2e-3, beta=+2`) `R23 = -6.233%` constant, `R24 = -10.953% -> -11.099% -> -11.137%` (ratio `3.84`).
   - Flipping `beta = +2 -> -2` flips antithetic `R23` from `-6.233%` to `+6.233%` identically (`R33, R24` unchanged); refining `N=32^3 -> 48^3` strengthens `R24` from `-16.333%` to `-17.796%`.

3. **4D nonlinear coordinate-transformation covariance test (`--mode gauge4`, `pc2270_gauge4_invariance.csv`):**
   - Added `--mode gauge4` transforming the 4D metric `g_mu_nu -> J^T g J` across `G1–G4` (`g_amp=0.80`, `N=48^3`, `W1 & W2`) and recomputing warped Christoffel symbols and lattice Magnetic Weyl `B_(a)(b)(u)`: naive `K_ij^TT` inflates `6.65x` (Gaussian `W2`) and `66.83x` (USR `W2`), vs `1.09%` and `6.39%` 4-chart Magnetic Weyl spread.
   - We explicitly disclose that tetrad pushforward (`J^{-1}`) and proper-time event pullback (`F^{-1}`) use the **known** analytic coordinate map `F`, so this establishes 4D lattice tensor covariance under known diffeomorphisms (not blind geodesic-ODE + Fermi-Walker transport extraction without prior knowledge of `F`, which remains explicitly open).

The issue body (`Materials`, `Result`, `Notes`, and 14 API-verified references with machine citation placeholders removed) has been updated to match this revision.

/recheck
