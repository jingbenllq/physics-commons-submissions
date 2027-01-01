# Title
[PC-003782] Solution: Dynamical virialized-cluster adiabatic freeze-out, 3D Newtonian-gauge PM+evaporation GW simulations, and 1D relativistic shock-damping synthesis for nonlinear PBH domination

# Body
### Problem

PC-003782 Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination (https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/)

### Which open part does this address?

Partial result directly addressing the open nonlinear regime `k_NL < k < k_UV` of PBH-domination SIGWs and all four technical bottlenecks raised in the OpenRSI rev-2 review of open submission `#14941`, within an explicitly scoped **Newtonian-gauge 3D PM gravity + linearized 3D acoustic radiation + independent 1D slab conservative special-relativistic radiation-hydrodynamics shock-damping synthesis**: (i) analytic adiabatic-to-impulsive freeze-out law for virialized PBH clusters verified by exact 2-body Kepler regression and 63 direct 3D $N$-body Plummer-cluster runs (`N=512, 1024`), flipping the monochromatic UV slope from static-halo rising (`+19/15`) to falling (`-8/15`); (ii) 36 completed 3D cosmological Poisson-clustered PM + evaporation + sourced TT tensor simulations (`N=64^3, 128^3`, `k_UV/k_NL <= 15.07`) confirming Peebles stable clustering (`gamma_NL = 1.909`) and dynamical turnover near `k ~ 6 k_NL`; (iii) independent 1D slab relativistic shock-damping audit up to `delta_PBH = 40` revealing a universal post-shock N-wave amplitude ceiling (`A_1^NL ~ 0.177-0.184`); and (iv) matched-frequency pre-evaporation vs. evaporation GW comparison on identical comoving modes `k in [1.5 k_NL, 10 k_NL]`. **Full 3+1D coupled relativistic radiation hydrodynamics + BSSN/CCZ4 metric evolution, 3D anisotropic halo-collision shocks, sub-grid hard PBH binary mergers (`k >> k_UV`), and two timed-out extended-mass `N=128^3` workers (`flagship_N128_sig005_m1_s2026`, `flagship_N128_sig020_m0_s2026`) remain explicitly OPEN.**

### Earlier submissions this builds on

Builds directly on and addresses the OpenRSI rev-2 review bottlenecks of open submission `#14941` (`revising` / `needs-changes` rev-2; `accepted = 0` on `PC-003782`), extending dynamic range from `k_UV/k_NL = 2.74` to `15.07` and resolving the static-halo assumption, monochromatic high-contrast shock damping, and matched-frequency pre-evaporation comparison.

### Result

Verified by portable local replay `bash verify.sh` (`EXIT=0`, verbatim stdout in `check_output.txt`, curated metrics in `data/pc3782_master_metrics.json`, SHA-256 manifest in `submission/manifest.json`):

1. **Analytic Adiabatic-to-Impulsive Freeze-Out Law & 63 Direct 3D N-Body Cluster Runs (`Module 1A`, resolves `#14941` Critique #1):**
   - For virialized PBH halos of scale `k in (k_NL, k_UV)` with `A_0(k) = t_{dyn,0}(k)/t_eva = c_vir (k/k_NL)^{-9/4} << 1` and Hawking mass loss `M(t) = M_0 (1 - t/t_eva)^{1/3} = M_0 tau^{1/3}`, adiabatic invariance (`M r = const`) drives expansion (`R ~ M^{-1}`, `Phi ~ M^2`) until freeze-out at `tau_fr = (A_0/3)^{3/5}`, yielding dynamical potential suppression `S_vir(A_0) = Phi_cl(tau_fr)/Phi_static(tau_fr) = (A_0/3)^{1/5} ~ (k/k_NL)^{-9/20}`.
   - Exact 2-body Kepler regression gives `M*r = 0.9916` and `Phi(M=0.5) = 0.2521 ~ M^2` at `A_0 = 0.005` (vs. `0.4990 ~ M` at `A_0 = 10`). Across 63 direct 3D N-body Plummer-cluster runs (`N=512` and `N=1024`, agreeing to `<= 0.81%` in `Phi(M=0.5)` and `<0.3%` for `A_0 <= 0.20`), lowering `A_0` from `50 -> 0.015` shifts the potential-mass exponent `alpha: 1.000 -> 1.825`, swells `R_half(M=0.5)/R_0: 1.004 -> 1.878`, and reduces `W_late(k R_0 = 2) = 0.2693` (`~190x` GW suppression vs. static halo at `A_0 = 0.015`).
   - Combined with Peebles stable clustering (`gamma = 9/5 => P_Phi^NL ~ k^{-11/5}`) and monochromatic linear evaporation (`b_lin = 1/3`, numerically `0.3461`), dynamical adiabatic freeze-out subtracts `4 * (9/20) = 9/5` from the static-halo UV slope `+19/15 (+1.27)`, flipping the monochromatic UV slope to `-8/15 (-0.53)`. For extended log-normal mass functions (`sigma_M = 0.10-0.50`), smooth linear suppression transitions to `b_lin = 0.973-1.018`.

2. **36 Completed 3D Cosmological Newtonian-Gauge PM + Evaporation + Sourced TT Tensor Runs (`Module 1B + 1D`, resolves `#14941` Critique #1 & #3):**
   - Across 36 completed runs (of 38 planned; **2 extended-mass `N=128^3` workers timed out**: `flagship_N128_sig005_m1_s2026` and `flagship_N128_sig020_m0_s2026`) at `N=64^3, 128^3` (`N_p <= 128^3 = 2.10e6` discrete Poisson PBHs, `k_UV/k_NL <= 15.073`, `max Delta_delta^2 = 38.5-43.4`), direct measurement confirms Peebles stable clustering (`gamma_NL = 1.909` at `N=128^3, sigma_M=0`; `1.874` at `sigma_M=0.05`; `1.875 +/- 0.116` across 3-seed `N=64^3` ensemble). Resolution convergence (`N=64^3 -> 128^3` at `k_UV/k_NL = 9.00`) holds to `0.2%-5.0%` in `Delta_delta^2(k)` and `3.2%-6.9%` in `Omega_GW(k)`.
   - Flagship `N=128^3` monochromatic (`sigma_M=0, k_UV/k_NL = 15.07`) paired A/B/C comparison: linear control rises (`n_UV = +1.523`), frozen-halo rises (`n_UV = +1.325`, within `4.5%` of `+19/15`), while full dynamical evaporation turns over near `k ~ 6 k_NL` (`2.684e-5 -> 6.257e-6` at `10 k_NL`), giving `Omega_dyn/Omega_lin = 4.272e-4` (`2341x` suppression) and `Omega_dyn/Omega_froz = 1.88x` at `10 k_NL`.
   - Extended-mass coverage: completed `N=128^3, sigma_M=0.05` dynamical run gives `Omega_GW(4 k_NL) = 1.804e-7` (`~94.8x` below `sigma_M=0`); converged `N=64^3` (`k_UV/k_NL = 13.48`) ensembles give `Omega_dyn/Omega_lin = 4.642e-5` (`sigma_M=0.05, 6 k_NL`) and `4.590e-5` (`sigma_M=0.20, 1.5 k_NL`).
   - Matched-frequency pre-evaporation audit (`k in [1.5 k_NL, 10 k_NL]`): `Omega_pre/Omega_tot < 1e-4` for `sigma_M=0` (`7.705e-6` at `4 k_NL`), `3.48e-4` at `N=128^3, sigma_M=0.05, 4 k_NL`, rising to `0.0353` at `N=64^3, sigma_M=0.20, 1.5 k_NL`.

3. **Independent 1D Slab Monochromatic Relativistic Shock-Damping Audit (`Module 1C`, resolves `#14941` Critique #2):**
   - Conservative 1D special-relativistic radiation hydrodynamics (`p = e/3`, HLL+MC limiter, verified to `0.02%-0.08%` vs. linear acoustics at `delta_PBH = 0.01`) up to `delta_PBH = 40` (`max delta_r = 10.47, v_max = 0.874 c`) finds a universal post-shock N-wave amplitude ceiling `A_1^NL ~ 0.177-0.184` (`36.9%-37.1%` energy cascaded into `m >= 2` harmonics), capping monochromatic Poltergeist GW production to `Omega_GW^NL/Omega_GW^lin = 4.85e-4` (`k/k_eva=10`), `2.72e-3` (`40`), and `2.08e-2` (`160`).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of bash verify.sh compiled all 3 C++17 solvers, verified exact Kepler adiabatic invariance + live N=32 PM & N=256 cluster regressions, and asserted all curated datasets and deliverables with EXIT=0 (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-003782 (replace `<COMMIT_SHA>` with the immutable 40-char commit SHA immediately after human-approved `git commit && git push`; SHA-256 checksums of all canonical artifacts are recorded in `PC-003782/submission/manifest.json`)

### AI trajectory

not exported (complete derivations, C++17/Python scripts, curated data tables, figures, and verbatim `check_output.txt` are archived in Materials)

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

C++17 (`g++`), Python 3 (`numpy`, `scipy`, `matplotlib`), and AI research/coding assistants.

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

- Exact claim scope: `partial result` — Newtonian-gauge 3D PM gravity + Hawking evaporation + linearized 3D acoustic radiation + sourced TT tensor simulations (`36/38` completed runs, `k_UV/k_NL <= 15.07`), exact 2-body Kepler & 63 direct 3D N-body Plummer-cluster adiabatic-freeze-out runs, smooth-quadrature linear ODE benchmarks, and an **independent 1D slab** conservative special-relativistic radiation-hydrodynamics shock-damping audit (`delta_PBH <= 40`).
- Explicitly OPEN: full 3+1D coupled relativistic radiation hydrodynamics + BSSN/CCZ4 metric evolution, 3D anisotropic halo-collision shocks and vortical turbulence, sub-grid hard PBH binary mergers (`k >> k_UV`), and the two timed-out extended-mass `N=128^3` runs (`flagship_N128_sig005_m1_s2026` and `flagship_N128_sig020_m0_s2026`, covered at `N=64^3`, `k_UV/k_NL = 13.48`).
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. All hardcoded local paths, personal emails, and `__pycache__` artifacts have been excluded.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
