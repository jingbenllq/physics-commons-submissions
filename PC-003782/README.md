# OpenRSI Physics Commons Submission — `PC-003782` (Revision-2)

**Problem Title:** Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/  
**Live Issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/17826 (`needs-changes` rev-1; this Revision-2 addresses all 3 points from comment `8277149012`)  
**Claim Type:** `partial result` (Expert review)  
**Local Replay:** Portable suite `bash verify.sh` (read-only against curated `data/`; compiles all 4 C++17 solvers, verifies exact Kepler + Duhamel transfer equivalence + live `N=32^3` PM `m0`/`m1` + live `N=16^3` 3D rad-hydro TT GW smoke tests, asserts curated metrics; verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not equivalent to formal human peer review or journal publication).
- **Verified Revision-2 Scope (`partial result`):**
  1. **Second-Order Time-Step Convergence Audit (`data/pc3782_timestep_convergence.csv`):** Upgraded `scripts/pc3782_cosmo_pm_gw.cpp` with symplectic drift-kick-drift particle updates, midpoint mass-loss evaluation, exact analytical exponential/trigonometric propagators, and explicit `--dt_scale`. Three-level refinement (`dt_scale = 1.00 -> 0.50 -> 0.25`) at $N=64^3, a_{\mathrm{eva}}/a_0=120$ drops step-halving errors from `18.6%–28.9%` to **`5.2%–8.8%`** across $3\text{–}10\,k_{\mathrm{NL}}$. At flagship $N=128^3, a_{\mathrm{eva}}/a_0=260$, two-level refinement (`dt_scale = 1.00 -> 0.50`) yields `14.3%–29.1%` shift in absolute $\Omega_{\mathrm{GW}}$ while preserving $\gamma_{\mathrm{NL}} = 2.138$, $k_{\mathrm{peak}}/k_{\mathrm{NL}} = 9.65 \to 10.40$, and post-turnover UV slope $n_{\mathrm{UV}}[10, 15.5] = -0.563$ (`dt_scale = 0.50`, vs. `-0.913` at `1.00`).
  2. **Exact Expanding-Halo Duhamel Transfer & True Static-Halo Control (`data/expanding_halo_transfer.json`, `data/cosmo_pm_gw_summary.csv`):** Direct quadrature of the oscillatory Duhamel integral reproduces static-halo $b_{\mathrm{lin}}=0.3338$ ($n_{\mathrm{UV}}^{\mathrm{static}}=+1.265$) and expanding-halo transfer slope `-1.644` (core) / `-1.736` (form factor), flipping $n_{\mathrm{UV}}$ to `-0.379` / `-0.471` (`-0.533` asymptotic). Replacing legacy frozen-velocity `mode=3` with the true non-expanding static-halo control `mode=1` ($M_{\mathrm{grav}}=M_0$, $M_{\mathrm{rad}}=M_0\tau^{1/3}$) across all **45 completed 3D PM runs** yields $\Omega_{\mathrm{dyn}}/\Omega_{\mathrm{stat},M_0} < 1$ at every wavenumber, falling at flagship $N=128^3$ (`sig=0.00`, 2 seeds) from `0.360 ± 0.012` ($4\,k_{\mathrm{NL}}$) to **`0.138 ± 0.012`** ($15\,k_{\mathrm{NL}}$; `m0/m2 = 1.170e-3`).
  3. **Direct 3D Special-Relativistic Rad-Hydro + 3D TT GW Shock Damping & Exact Early/Late Superposition (`data/radhydro_3d_tt_shock_damping.csv`):** Unsplit 3D HLL+MC special-relativistic radiation hydrodynamics coupled to the 3D spectral TT tensor wave equation (`N=24^3, 32^3`) directly measures calibrated shock damping at $\delta_{\mathrm{PBH}}=40$ of **`0.0798`** ($12.5\times$ at $k=10\,k_{\mathrm{eva}}, N=32^3$; `0.0943` at $N=24^3$) and **`0.2269`** ($4.4\times$ at $k=40\,k_{\mathrm{eva}}$) with $3.64\%\text{–}3.67\%$ vortical KE, alongside slight moderate-contrast enhancement (`1.154x`, `1.240x` at $\delta_{\mathrm{PBH}}=1, 5, k=10\,k_{\mathrm{eva}}$; `1.094x` at $\delta_{\mathrm{PBH}}=5, k=40\,k_{\mathrm{eva}}$). Exact early+late+cross linear tensor superposition propagated to $\eta_{\mathrm{fin}}$ holds to $\le 8.8\times 10^{-9}$ across all 45 runs (`early/tot` rises from `1.59e-5–2.65e-4` at $\sigma_M=0$ to `21.1%–32.3%` at $\sigma_M=0.05, 0.20$ with destructive `cross/tot = -57.9% to -105.1%`).
  4. **Exact 2-Body Kepler & 63 Direct 3D $N$-Body Cluster Runs (`Module 1A`):** Retained from the initial submission (`alpha: 1.000 -> 1.825`, `R_half(M=0.5)/R_0: 1.004 -> 1.878`, `W_late(k R_0=2) = 0.2693` at $\mathcal{A}_0=0.015$).
- **Explicit Non-Claims (What Remains OPEN):**
  - **Uncoupled Newtonian-Gauge 3D PM + 3D Special-Relativistic Rad-Hydro (Not Coupled 3+1D BSSN GR-RHD):** 3D cosmological runs use Newtonian-gauge Poisson gravity with linearized 3D acoustic radiation; 3D shock runs evolve uncoupled special-relativistic rad-hydro + TT GW on periodic multi-mode boxes without BSSN/CCZ4 metric backreaction. Any BBN-relief figure (`~3.8×10^3–1.1×10^4×` at $15\,k_{\mathrm{NL}}, \delta_{\mathrm{PBH}}=40$) is **conditional** on multiplying these uncoupled 3D factors.
  - **1D Slab Is Not a Conservative Upper Bound on 3D GW Power:** The 1D slab suppression (`4.85e-4` to `2.72e-3`) is $\sim 80\text{–}160\times$ **stronger** (lower residual power) than 3D (`0.0798` to `0.2269`) because 1D lacks 3D geometric shock focusing and vortical shear.
  - **`N=128^3` `dt_scale=0.25` Not Run:** Only `dt_scale = 1.00` and `0.50` were run at $N=128^3$ (`14.3%–29.1%` shift in absolute $\Omega_{\mathrm{GW}}$).
  - **Sub-Grid Hard PBH Binaries Excluded:** Two-body hard binaries and mergers inside virialized cores ($k \gg k_{\mathrm{UV}}$) lie below PM softening.
- **AI-Assisted Workflow Disclosure:** Simulation code, derivations, analysis scripts, figures, and prose were developed with AI research/coding assistance and verified locally via `bash verify.sh` (`check_output.txt`).

## Reproducible Verification Command

```bash
cd PC-003782
bash verify.sh
```
(Requires `bash`, `g++` C++17 with OpenMP, and `python3` with `numpy`, `scipy`. Override Python via `PYTHON=/path/to/python3 bash verify.sh`.)
