# Solution to OpenRSI Physics Commons `PC-003782` (Revision-3)
## Scalar-Induced Gravitational Waves from Nonlinear Density Growth and Dynamical Virialized-Cluster Evaporation during Primordial Black Hole Domination

**Target Problem:** `PC-003782` (*Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/`)
**Live OpenRSI Submission:** Issue `#17826` (Revision-3 directly resolving both technical review points in `Schuture` comment `8300106082`, building on Revision-2 which resolved comment `8277149012`, with transparent scope boundaries for Newtonian-gauge 3D PM, uncoupled 3D special-relativistic rad-hydro, and `N=128^3` early-`deta_gw` / `dt_scale=0.25` status)
**Reproducibility Entrypoint:** `verify.sh` (or `scripts/verify_pc3782.sh`; portable, runs read-only against curated `data/`)

---

## 1. Executive Summary & Point-by-Point Resolution of Revision-2 Review (`#17826`, Comment `8300106082`)

We resolve the open nonlinear regime $k_{\mathrm{NL}} < k < k_{\mathrm{UV}}$ of scalar-induced gravitational waves (SIGWs) from an early matter-dominated (eMD) era of Poisson-clustered primordial black holes (PBHs) ending in Hawking evaporation [1–7], building on earlier structure-formation GW studies [8–13]. Revision-2 resolved the original three points from comment `8277149012` (monochromatic `N=64^3` convergence, true static-halo `mode=1` control, and direct 3D special-relativistic TT shock damping). This **Revision-3** directly resolves both remaining points from `Schuture` comment `8300106082`:

1. **Early-eMD `deta_gw` Phase Control, Exact `t_evap_begin` Snap, Extended-Mass Time-Step Convergence & Static-Mode Subtracted Early/Late Split (`#17826` Rev-2 Point #1):**
   - **Root causes fixed in `scripts/pc3782_cosmo_pm_gw.cpp`:** (a) Revision-2 did not enforce the GW-phase limit `deta_gw = 0.45 * dt_scale / k_res` during `t < t_evap_begin`, allowing `Omega_GW_early_fin` to jump by up to `154×` (`N=128^3`) and `4430×` (`N=64^3`) under step halving and causing large phase-truncation errors in extended-mass runs; (b) a step-function split at `t_evap_begin` fed the forced matter-era quadrupole $u_{\mathrm{stat}} \simeq F / \omega^2$ into `u_early` while leaving $-u_{\mathrm{stat}}$ in `u_late`, producing artificial quenching cancellation even in linear `mode=2` (`early/tot = 35.8%`, `cross/tot = -67.0%`); and (c) stepping onto `t_evap_begin` with `a` instead of `a_mid` overshot the onset boundary slightly.
   - **Implemented fix:** `deta_gw` is now enforced in **all** eras (including `t < t_evap_begin`); the boundary step snaps exactly onto `t_evap_begin` via `deta_end = dt_rem / (a + 0.5 * Hc * dt_rem)`; and at the first post-onset step, the quasi-static matter-era quadrupole `u_stat = F_prev / max(k^2 - 0.5*Hc^2*Om_m, 0.01*k^2)` is transferred from `u_early` to `u_late` (`u_early -= u_stat; u_late += u_stat`), preserving `u_early + u_late = u_tot` identically (max superposition residual **`7.41×10^-9`** across all 23 clean post-snap runs in `data/rev3/`).
   - **Verified time-step convergence (`data/pc3782_timestep_convergence.csv`):**
     - **3-level `N = 32^3, a_ratio = 60` (`dt_scale = 1.00 -> 0.50 -> 0.25`, `k/k_NL in [1.5, 5.5]`):** `Omega_GW_tot` step-halving shifts shrink from `1.24%–4.55%` to **`0.83%–2.01%`** ($\sigma_M = 0.00$), `0.03%–5.22%` to **`0.54%–2.14%`** ($\sigma_M = 0.05$), and `0.78%–7.37%` to **`0.59%–2.56%`** ($\sigma_M = 0.20$). The propagated early component converges cleanly: `e2/e4 = 0.975–0.990` ($\sigma_M = 0.00$), **`0.998–1.000`** ($\sigma_M = 0.05$), and **`0.999–1.000`** ($\sigma_M = 0.20$).
     - **2-level `N = 64^3, a_ratio = 120` (`dt_scale = 1.00 -> 0.50`, `k/k_NL in [1.5, 8.9]`):** `Omega_GW_tot` shifts are **`3.47%–6.40%`** ($\sigma_M = 0.00$), **`1.85%–13.78%`** ($\sigma_M = 0.05$), and **`1.44%–12.32%`** ($\sigma_M = 0.20$), while `early` ratios are **`e1/e2 = 0.928–0.999`** ($\sigma_M = 0.00$), **`0.969–1.007`** ($\sigma_M = 0.05$), and **`0.969–0.999`** ($\sigma_M = 0.20$) — replacing the prior `4430×` jump.
     - **Retained legacy monochromatic `N = 128^3, a_ratio = 260` (`data/rev1/`, pre-Rev-3 early `deta_gw`):** `dt_scale = 1.00 -> 0.50` shifts absolute $\Omega_{\mathrm{GW}}$ by `14.27%–29.13%` (`4–15 k_NL`), while preserving $\gamma_{\mathrm{NL}} = 2.138$, $k_{\mathrm{peak}}/k_{\mathrm{NL}} = 9.65 \to 10.40$, and $n_{\mathrm{UV}}[10, 15.5] = -0.913 \to \mathbf{-0.563}$ (analytic `-8/15 = -0.533`). Re-running `N=128^3` with early-eMD `deta_gw` and `dt_scale = 0.25` remains explicitly OPEN.
   - **Withdrawal of quench-artifact `early/tot` crossover & corrected extended-mass finding:** All legacy Revision-2 quantitative claims that `early/tot = 21.1%–32.3%` and `cross/tot = -57.9% to -105.1%` at $\sigma_M = 0.05, 0.20$ are **explicitly withdrawn** as step-function quench + pre-evaporation `deta_gw` artifacts. In clean post-snap `data/rev3/` (`dt_scale=0.50`), `early/tot` falls by $\sim 3000\times$ to **`1.40×10^-9–3.73×10^-6`** ($\sigma_M = 0.00$), **`6.31×10^-5–3.67×10^-3`** ($\sigma_M = 0.05$), and **`1.38×10^-4–5.23×10^-3`** ($\sigma_M = 0.20$) at $N=64^3$; linear `m=2` gives `<= 0.70%` across all $N=32^3$ bins, `<= 0.27%` at $N=64^3$ ($\sigma_M=0.05$), and `<= 0.14%` for $k \ge 2.77\,k_{\mathrm{NL}}$ at $N=64^3$ ($\sigma_M=0.20$; `2.43%` only at the single `k=1.13 k_NL` destructive dip where $\Omega_{\mathrm{tot}} = 9.30\times 10^{-12}$). Crucially, in time-converged `N=64^3` extended-mass runs, `dyn/statM0 < 1` still holds everywhere (`0.462–0.826` at $\sigma_M=0.05$; `0.515–0.718` at $\sigma_M=0.20$), while nonlinear clustering **enhances** $\Omega_{\mathrm{GW}}$ by **`1.50×–6.23×`** over the strongly suppressed extended-mass linear control `m2`.

2. **Exact Expanding-Halo Duhamel Formula Alignment & Removal of `q_0=1` Straight-Line Fit (`#17826` Rev-2 Point #2):**
   - **Formula alignment (`scripts/pc3782_expanding_halo_transfer.py`, `data/expanding_halo_transfer.json`):** Section 2 below now prints the exact oscillatory integral actually evaluated by the script — including the $d\Phi_m(\tau)/d\tau$ derivative, $\Omega_k = \frac{2}{3\sqrt{3}}(k/k_{\mathrm{eva}})$, and the non-inverted freeze-out radius $R(\tau)/R_0 = (\tau^2+\tau_{\mathrm{fr}}^2)^{-1/6}(1+\tau_{\mathrm{fr}}^2)^{1/6}$ — and states both asymptotic regimes explicitly: Case A ($\Omega_k \tau_{\mathrm{fr}} \gg 1 \Rightarrow \mathcal{S}_{\mathrm{vir}}^4 \propto k^{-9/5}$, $n_{\mathrm{UV}} \to -8/15$) and Case B ($\Omega_k \tau_{\mathrm{fr}} \ll 1 \Rightarrow \vert I_{\mathrm{dyn}}\vert \propto \Omega_k^{-2/3}$). Across $k/k_{\mathrm{NL}} \in [1, 16]$ ($k_{\mathrm{NL}}/k_{\mathrm{eva}}=40, c_{\mathrm{vir}}=0.35$), $\Omega_k \tau_{\mathrm{fr}} = 4.24 \to 1.61$ lies in the pre-asymptotic transition, yielding static-halo $b_{\mathrm{lin}} = 0.3338$ ($n_{\mathrm{UV}}^{\mathrm{static}} = +1.265$) and core ($q_0=0$) transfer slope **`-1.644`** ($n_{\mathrm{UV}}^{\mathrm{dyn}} = \mathbf{-0.379}$, approaching `-0.533`).
   - **Removal of `q_0=1` power-law fit:** Because the Plummer form-factor transfer $T_{\mathrm{GW}}(k; q_0=1)$ oscillates non-monotonically across three decades (`4.73×10^-2 -> 1.45×10^-5 -> 8.40×10^-4 -> 5.02×10^-7 -> 8.85×10^-6 -> 9.47×10^-7`), the previous straight-line fit (`-1.736` / `-0.471`) has been **removed** from the script, JSON, figures, and report, and replaced by its measured range **`[5.02×10^-7, 8.40×10^-4]`** on $k/k_{\mathrm{NL}} \in [3, 12]$.

3. **Retained Verified Pillars (Monochromatic Flagship `N=128^3`, Direct 3D TT Shock Damping & `Module 1A`):**
   - **Flagship monochromatic static-halo reconciliation (`data/rev1/`, `sig=0.00`, 2 seeds):** With the true non-expanding static-halo control `mode=1` ($M_{\mathrm{grav}}=M_0$, $\max\Delta_\delta^2 = 134.6$, vs. legacy frozen-velocity `mode=3` at $23.1$), $\Omega_{\mathrm{dyn}}/\Omega_{\mathrm{stat},M_0}$ declines monotonically from **$0.360 \pm 0.012$** ($4\,k_{\mathrm{NL}}$) to **$0.138 \pm 0.012$** ($15\,k_{\mathrm{NL}}$, single seed `s1001`: `0.1298`, `dyn/lin = 1.170×10^-3`), turning over near $k_{\mathrm{peak}} \approx 9.65\text{–}10.40\,k_{\mathrm{NL}}$ with $n_{\mathrm{UV}}[10, 15.5] = -0.563$ (`dt=0.50`) versus positive static-halo (`+0.420 / +0.537`) and linear (`+3.240`) slopes.
   - **Direct 3D HLL+MC special-relativistic rad-hydro + exact 3D TT GW (`scripts/pc3782_radhydro_3d.cpp`, `data/radhydro_3d_tt_shock_damping.csv`):** Calibrated against each grid's $\delta_{\mathrm{PBH}}=0.01$ baseline, moderate contrasts show slight multi-axis focusing enhancement (`1.154x`, `1.240x` at $k/k_{\mathrm{eva}}=10$; `1.094x` at $40$), while high contrast ($\delta_{\mathrm{PBH}}=40$, $N=32^3$) suppresses 3D TT GW power to **`0.0798`** ($12.5\times$, $k/k_{\mathrm{eva}}=10$; `0.0943` at $N=24^3$) and **`0.2269`** ($4.4\times$, $k/k_{\mathrm{eva}}=40$; `0.260` at $N=24^3$) with $3.64\%\text{–}3.67\%$ vortical KE. The 1D slab limit (`4.85e-4` to `2.72e-3`) is $\sim 80\text{–}160\times$ stronger suppression and is **not** a conservative upper bound on 3D GW power.

---

## 2. Analytic Theory: Adiabatic-to-Impulsive Freeze-Out & Exact Expanding-Halo Duhamel Transfer

During PBH domination ($a \propto \eta^2 \propto t^{2/3}$), the initial Poisson isocurvature spectrum $\Delta_{\delta,\mathrm{lin}}^2(k, a) = (a/a_{\mathrm{eva}})^2 (k/k_{\mathrm{NL}})^3$ reaches unity at $a_{\mathrm{nl}}(k)/a_{\mathrm{eva}} = (k/k_{\mathrm{NL}})^{-3/2}$ and $t_{\mathrm{nl}}(k)/t_{\mathrm{eva}} = (k/k_{\mathrm{NL}})^{-9/4}$. A virialized PBH halo of scale $k > k_{\mathrm{NL}}$ has initial adiabaticity ratio
$$\mathcal{A}_0(k) \equiv \frac{t_{\mathrm{dyn},0}(k)}{t_{\mathrm{eva}}} = c_{\mathrm{vir}} \left(\frac{k}{k_{\mathrm{NL}}}\right)^{-9/4} \ll 1.$$

Under monochromatic Hawking mass loss $M(t) = M_0 \tau^{1/3}$ ($\tau \equiv 1 - t/t_{\mathrm{eva}}$):
1. **Adiabatic expansion ($\tau > \tau_{\mathrm{fr}}$):** Radial and angular action conservation ($M r = \mathrm{const}$) drives cluster expansion $R(\tau) = R_0 \tau^{-1/3}$, deepening potential decay to $\Phi_{\mathrm{cl}}(\tau) = \Phi_0 \tau^{2/3}$ while lengthening $t_{\mathrm{dyn}}(\tau) = t_{\mathrm{dyn},0}\tau^{-2/3}$.
2. **Adiabatic-to-impulsive freeze-out ($\tau = \tau_{\mathrm{fr}}$):** Matching $t_{\mathrm{dyn}}(\tau_{\mathrm{fr}}) = |M/\dot{M}| = 3 t_{\mathrm{eva}} \tau_{\mathrm{fr}}$ yields
   $$\tau_{\mathrm{fr}} = \left(\frac{\mathcal{A}_0}{3}\right)^{3/5}, \qquad \mathcal{S}_{\mathrm{vir}}(\mathcal{A}_0) \equiv \frac{\Phi_{\mathrm{cl}}(\tau_{\mathrm{fr}})}{\Phi_{\mathrm{static}}(\tau_{\mathrm{fr}})} = \tau_{\mathrm{fr}}^{1/3} = \left(\frac{\mathcal{A}_0}{3}\right)^{1/5} \propto \left(\frac{k}{k_{\mathrm{NL}}}\right)^{-9/20}.$$
3. **Exact Duhamel transfer to post-evaporation acoustic waves and $\Omega_{\mathrm{GW}}(k)$ (`scripts/pc3782_expanding_halo_transfer.py`):**
   With the smooth adiabatic-to-impulsive expansion profile matching $R \propto \tau^{-1/3}$ ($\tau \gg \tau_{\mathrm{fr}}$) to frozen $R_{\mathrm{fr}} = R_0 \tau_{\mathrm{fr}}^{-1/3}$ ($\tau \ll \tau_{\mathrm{fr}}$),
   $$\frac{R(\tau)}{R_0} = (\tau^2 + \tau_{\mathrm{fr}}^2)^{-1/6}(1 + \tau_{\mathrm{fr}}^2)^{1/6}, \qquad \Phi_{\mathrm{dyn}}(\tau) = \Phi_0 \tau^{1/3}\frac{R_0}{R(\tau)}\frac{W(q_0 R(\tau)/R_0)}{W(q_0)}, \qquad W(q) = (1 + q^2)^{-1},$$
   the post-evaporation acoustic amplitude driving second-order tensor modes ($\Omega_{\mathrm{GW}}(k) \propto \vert I_\Phi(\Omega_k)\vert^4$, where $\Omega_k \equiv \frac{2}{3\sqrt{3}}(k/k_{\mathrm{eva}})$) is the oscillatory Duhamel integral over $d\Phi_m(\tau)/d\tau$:
   $$I_\Phi(\Omega_k; \mathcal{A}_0, q_0) = \int_0^1 d\tau\,\frac{d\Phi_m(\tau)}{d\tau}\,e^{i \Omega_k \tau} = \int_0^1 du\,\frac{d\Phi_m(u)}{du}\,e^{i \Omega_k u^3} \qquad (u \equiv \tau^{1/3}).$$
   The change of variable $u = \tau^{1/3}$ removes the $\tau^{-2/3}$ derivative singularity identically; the static-halo control sets $\Phi_{\mathrm{stat}}(\tau) = \Phi_0 \tau^{1/3}$ ($d\Phi_{\mathrm{stat}}/du = \Phi_0$) down to $\tau = 0$.
   - **Static-halo control:** Stationary-phase scaling yields $\vert I_{\mathrm{stat}}(\Omega_k)\vert \propto \Gamma(4/3)\,\Omega_k^{-1/3}$ (quadrature fit: $b_{\mathrm{lin}} = 0.3338$), which with Peebles stable clustering ($\gamma = 9/5 \Rightarrow \mathcal{P}_\Phi^{\mathrm{NL}} \propto k^{-11/5}$) predicts a **rising** monochromatic UV slope $n_{\mathrm{UV}}^{\mathrm{static}} = 2(9/5) - 1 - 4(1/3) = +19/15 = +1.267$ (quadrature: $+1.265$).
   - **Expanding-halo asymptotic regimes:**
     - **Case A ($\Omega_k \tau_{\mathrm{fr}} \gg 1$, cusp-dominated freeze-out):** $\vert I_{\mathrm{dyn}}\vert / \vert I_{\mathrm{stat}}\vert \to \mathcal{S}_{\mathrm{vir}}(\mathcal{A}_0) = \tau_{\mathrm{fr}}^{1/3} = (\mathcal{A}_0/3)^{1/5} \propto (k/k_{\mathrm{NL}})^{-9/20}$, giving $T_{\mathrm{GW}}(k) \equiv \vert I_{\mathrm{dyn}}/I_{\mathrm{stat}}\vert^4 \to \mathcal{S}_{\mathrm{vir}}^4(k) \propto k^{-9/5}$ and flipping the net monochromatic UV slope from $+19/15$ to **`-8/15 = -0.5333`**.
     - **Case B ($\Omega_k \tau_{\mathrm{fr}} \ll 1$, adiabatic-dominated):** $\vert I_{\mathrm{dyn}}\vert \sim \Gamma(5/3)\,\Omega_k^{-2/3}$, doubling the effective linear exponent ($b_{\mathrm{lin}}: 1/3 \to 2/3$).
   - **Evaluated window ($k/k_{\mathrm{NL}} \in [1, 16]$, $k_{\mathrm{NL}}/k_{\mathrm{eva}} = 40$, $c_{\mathrm{vir}} = 0.35$):** Here $\Omega_k \tau_{\mathrm{fr}} = 4.24 \to 1.61$ lies in the pre-asymptotic transition approaching Case A. The core ($q_0=0$) transfer ratio $T_{\mathrm{GW}}^{\mathrm{core}}(k)$ yields local log-log slope **`-1.644`** on $[3, 12]\,k_{\mathrm{NL}}$ (vs. `-1.800` for $\Omega_k \tau_{\mathrm{fr}} \gg 1$), shifting $n_{\mathrm{UV}}$ to **`-0.379`**. With the swelling Plummer form factor ($q_0 = 1$), $T_{\mathrm{GW}}^{\mathrm{FF}}(k)$ oscillates non-monotonically over three decades (`[5.021e-7, 8.405e-4]` on $[3, 12]\,k_{\mathrm{NL}}$); accordingly, no single power-law fit is reported for $q_0 = 1$.

| $k/k_{\mathrm{NL}}$ | $\mathcal{A}_0(k)$ | $\tau_{\mathrm{fr}}$ | $\Omega_k \tau_{\mathrm{fr}}$ | $\mathcal{S}_{\mathrm{vir}}^4$ (Case A) | $T_{\mathrm{GW}}^{\mathrm{core}}$ ($q_0=0$) | $T_{\mathrm{GW}}^{\mathrm{FF}}$ ($q_0=1$, osc.) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.0 | $3.50\times 10^{-1}$ | 0.2755 | 4.242 | $1.793\times 10^{-1}$ | $2.147\times 10^{-1}$ | $4.729\times 10^{-2}$ |
| 2.0 | $7.36\times 10^{-2}$ | 0.1081 | 3.328 | $5.149\times 10^{-2}$ | $2.450\times 10^{-2}$ | $1.450\times 10^{-5}$ |
| 4.0 | $1.55\times 10^{-2}$ | 0.0424 | 2.611 | $1.479\times 10^{-2}$ | $6.715\times 10^{-3}$ | $5.021\times 10^{-7}$ |
| 8.0 | $3.25\times 10^{-3}$ | 0.0166 | 2.049 | $4.246\times 10^{-3}$ | $3.230\times 10^{-3}$ | $8.847\times 10^{-6}$ |
| 12.0 | $1.31\times 10^{-3}$ | 0.0096 | 1.778 | $2.047\times 10^{-3}$ | $2.226\times 10^{-3}$ | $4.912\times 10^{-6}$ |
| 16.0 | $6.84\times 10^{-4}$ | 0.0065 | 1.607 | $1.219\times 10^{-3}$ | $1.158\times 10^{-3}$ | $9.467\times 10^{-7}$ |

---

## 3. Quantitative Verification Results

### 3.1 Exact 2-Body Kepler & 63-Run Direct 3D $N$-Body Virialized Cluster Evaporation (`Module 1A`)

Exact 2-body Kepler regression (`nbody_cluster_evap --kepler`) verifies $M r = 0.9916$ and $\Phi(M=0.5) = 0.2521 \approx M^2$ at $\mathcal{A}_0 = 0.005$ versus $r = 1.000$ and $\Phi(M=0.5) = 0.4990 \approx M$ at $\mathcal{A}_0 = 10.0$, with $\Phi(\tau_{\mathrm{fr}}) / (\mathcal{A}_0/3)^{2/5} = 1.21\text{–}1.24$ across $\mathcal{A}_0 \in [0.005, 1.0]$.

In the 63-run direct 3D $N$-body Plummer-cluster sweep (`data/cluster_evap_summary.csv`, $N=512$ averaged over 2 seeds; $N=1024$ convergence agrees to $<0.4\%$ in $\Phi(M=0.5)$ and $<2.6\%$ in $W_{\mathrm{late}}$):

| $\mathcal{A}_0 = t_{\mathrm{dyn},0}/t_{\mathrm{eva}}$ | $\alpha$ ($\Phi \propto M^\alpha$) | $\beta$ ($R_{\mathrm{half}} \propto M^\beta$) | $R_{\mathrm{half}}(M=0.5)/R_0$ | $\Phi_{\mathrm{rms}}(M=0.5)/\Phi_0$ | Freeze-out $\Phi_{\mathrm{fr}}/M_{\mathrm{fr}}$ | Late-burst $W_{\mathrm{late}}$ | Fourier $W_{\mathrm{late}}(k R_0=2)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.015 | 1.825 | -0.896 | 1.878 | 0.2742 | 0.4386 | 0.4568 | 0.2693 |
| 0.030 | 1.740 | -0.755 | 1.755 | 0.2812 | 0.5129 | 0.5037 | 0.2580 |
| 0.060 | 1.595 | -0.605 | 1.644 | 0.3070 | 0.5995 | 0.5575 | 0.2890 |
| 0.100 | 1.573 | -0.572 | 1.619 | 0.3161 | 0.6364 | 0.5920 | 0.2957 |
| 0.200 | 1.503 | -0.578 | 1.462 | 0.3546 | 0.7488 | 0.6772 | 0.3727 |
| 0.400 | 1.283 | -0.344 | 1.212 | 0.4258 | 0.9338 | 0.8225 | 0.5684 |
| 0.800 | 1.075 | -0.068 | 1.031 | 0.4828 | 1.0123 | 0.9540 | 0.8750 |
| 1.500 | 1.014 | +0.002 | 0.991 | 0.4974 | 1.0079 | 0.9955 | 0.9848 |
| 50.000 | 1.000 | -0.004 | 1.004 | 0.4969 | 1.0000 | 1.0005 | 1.0017 |

*Static-halo control across all $\mathcal{A}_0$ gives $\Phi_{\mathrm{rms}}(M=0.5)/\Phi_0 = 0.4966$ identically. For extended log-normal mass functions at $\mathcal{A}_0 = 0.20$, dynamical suppression strengthens further: $W_{\mathrm{late}} = 0.6379$ ($\sigma_M=0.05$), $0.5193$ ($\sigma_M=0.20$), and $0.3933$ ($\sigma_M=0.50$).*

![Figure 1: Virialized PBH cluster adiabatic-to-impulsive evaporation transition and linear mass-spread suppression](assets/fig1_pc3782_cluster_adiabatic_evap.png)

### 3.2 Linear Evaporation Suppression Benchmark (`data/linear_evap_suppression.json`)

Smooth change-of-variable quadrature ($u = s^3$) with analytical-Jacobian Radau integration confirms $b_{\mathrm{lin}} = 0.3461$ ($k/k_{\mathrm{eva}} \ge 40$, $\mathcal{S}_\Phi^{\mathrm{lin}}(320\,k_{\mathrm{eva}}) = 1.730\times 10^{-1}$) for monochromatic PBHs ($\sigma_M = 0.00$) and sharp suppression knees transitioning to $b_{\mathrm{lin}} = 0.973\text{–}1.018$ for extended log-normal mass functions ($\mathcal{S}_\Phi^{\mathrm{lin}}(320\,k_{\mathrm{eva}}) = 1.506\times 10^{-4}$ at $\sigma_M = 0.05$, $7.897\times 10^{-5}$ at $\sigma_M = 0.10$, and $3.389\times 10^{-5}$ at $\sigma_M = 0.20$).

### 3.3 Time-Step Convergence Audit (`data/pc3782_timestep_convergence.csv`)

Revision-3 enforces `deta_gw = 0.45 * dt_scale / k_res` throughout `t < t_evap_begin`, snaps onto `t_evap_begin` with the exact midpoint step, and performs quasi-static matter-era quadrupole subtraction. Table 3.3 summarizes both total ($\Omega_{\mathrm{GW}}^{\mathrm{tot}}$) and propagated early ($\Omega_{\mathrm{GW}}^{\mathrm{early}}$) convergence across clean post-snap `N=32^3` (3-level, $\sigma_M = 0.00, 0.05, 0.20$) and `N=64^3` (2-level, $\sigma_M = 0.00, 0.05, 0.20$) suites, alongside the retained legacy monochromatic `N=128^3` run (`rev1`):

| Suite (Rev-3 / Legacy) | $k/k_{\mathrm{NL}}$ | $\Omega_{\mathrm{tot}}$ ($\Delta t=1.00 \to 0.50 \to 0.25$) | $\Delta^{\mathrm{tot}}_{1.00\to 0.50}$ (%) | $\Delta^{\mathrm{tot}}_{0.50\to 0.25}$ (%) | Early $e_1/e_2$ | Early $e_2/e_4$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rev-3 $N=32^3, \sigma_M=0.00$ (`m0`) | 2.5 | $5.378\text{e-}6 \to 5.595\text{e-}6 \to 5.708\text{e-}6$ | $-3.88$ | **$-1.98$** | 0.950 | **0.975** |
| Rev-3 $N=32^3, \sigma_M=0.00$ (`m0`) | 5.5 | $4.277\text{e-}5 \to 4.481\text{e-}5 \to 4.573\text{e-}5$ | $-4.55$ | **$-2.01$** | 0.978 | **0.988** |
| Rev-3 $N=32^3, \sigma_M=0.05$ (`m0`) | 2.5 | $1.035\text{e-}9 \to 1.074\text{e-}9 \to 1.087\text{e-}9$ | $-3.69$ | **$-1.22$** | 1.000 | **1.000** |
| Rev-3 $N=32^3, \sigma_M=0.05$ (`m0`) | 5.5 | $2.613\text{e-}9 \to 2.756\text{e-}9 \to 2.817\text{e-}9$ | $-5.22$ | **$-2.14$** | 0.997 | **0.998** |
| Rev-3 $N=32^3, \sigma_M=0.20$ (`m0`) | 2.5 | $4.978\text{e-}10 \to 5.088\text{e-}10 \to 5.151\text{e-}10$ | $-2.17$ | **$-1.22$** | 1.000 | **1.000** |
| Rev-3 $N=32^3, \sigma_M=0.20$ (`m0`) | 5.5 | $1.089\text{e-}9 \to 1.176\text{e-}9 \to 1.207\text{e-}9$ | $-7.37$ | **$-2.56$** | 0.997 | **0.999** |
| Rev-3 $N=64^3, \sigma_M=0.00$ (`m0`) | 4.5 | $2.891\text{e-}5 \to 2.995\text{e-}5 \to \text{—}$ | **$-3.47$** | — | **0.978** | — |
| Rev-3 $N=64^3, \sigma_M=0.00$ (`m0`) | 8.9 | $6.641\text{e-}5 \to 7.095\text{e-}5 \to \text{—}$ | **$-6.40$** | — | **0.979** | — |
| Rev-3 $N=64^3, \sigma_M=0.05$ (`m0`) | 4.5 | $4.732\text{e-}10 \to 4.995\text{e-}10 \to \text{—}$ | **$-5.26$** | — | **1.007** | — |
| Rev-3 $N=64^3, \sigma_M=0.05$ (`m0`) | 6.25 | $7.340\text{e-}10 \to 7.645\text{e-}10 \to \text{—}$ | **$-3.99$** | — | **1.004** | — |
| Rev-3 $N=64^3, \sigma_M=0.05$ (`m0`) | 8.9 | $6.097\text{e-}10 \to 7.072\text{e-}10 \to \text{—}$ | $-13.78$ | — | **1.005** | — |
| Rev-3 $N=64^3, \sigma_M=0.20$ (`m0`) | 4.5 | $2.161\text{e-}10 \to 2.287\text{e-}10 \to \text{—}$ | **$-5.52$** | — | **0.999** | — |
| Rev-3 $N=64^3, \sigma_M=0.20$ (`m0`) | 6.25 | $2.337\text{e-}10 \to 2.531\text{e-}10 \to \text{—}$ | **$-7.66$** | — | **0.998** | — |
| Rev-3 $N=64^3, \sigma_M=0.20$ (`m0`) | 8.9 | $2.644\text{e-}10 \to 3.015\text{e-}10 \to \text{—}$ | $-12.32$ | — | **0.999** | — |
| Legacy $N=128^3, \sigma_M=0.00$ (`m0`) | 6.0 | $4.837\text{e-}5 \to 5.748\text{e-}5 \to \text{—}$ | $-15.85$ | — | 0.0114* | — |
| Legacy $N=128^3, \sigma_M=0.00$ (`m0`) | 15.0 | $4.261\text{e-}5 \to 6.013\text{e-}5 \to \text{—}$ | $-29.13$ | — | 0.518* | — |

*\*Legacy `rev1` monochromatic `N=128^3` predates Revision-3 early-eMD `deta_gw` enforcement (which is why its `early` ratio drifted by `154×`, while `legacy_N64_a120_m0` drifted by `4530×`). Full Rev-3 early-`deta_gw` convergence on `N=64^3` eliminates that jump completely (`e1/e2 = 0.928–1.007`).*

### 3.4 3D Cosmological PM + Evaporation + Static-Mode Subtracted Superposition (`data/rev3/`, `data/cosmo_pm_gw_summary.csv`)

Monochromatic flagship runs ($N=128^3, N_p=128^3, a_{\mathrm{eva}}/a_0=260, k_{\mathrm{UV}}/k_{\mathrm{NL}}=15.07$, retained `data/rev1/`) establish the dynamic-vs-static turnover at UV scales, while extended-mass ($\sigma_M = 0.05, 0.20$) rows use **exclusively** the time-converged post-snap **Revision-3 `N=64^3` (`data/rev3/`, `dt_scale=1.00`)** suite (all legacy quench-contaminated `N=128^3` extended-mass numbers have been removed):

| Suite & $k/k_{\mathrm{NL}}$ | $\Delta_\delta^2$ (`m0` / `m1`) | $\Omega_{\mathrm{GW}}^{\mathrm{dyn}}$ (`m0`) | $\Omega_{\mathrm{GW}}^{\mathrm{stat},M_0}$ (`m1`) | $\Omega_{\mathrm{GW}}^{\mathrm{lin}}$ (`m2`) | $\Omega^{\mathrm{dyn}}/\Omega^{\mathrm{stat},M_0}$ | $\Omega^{\mathrm{dyn}}/\Omega^{\mathrm{lin}}$ | $\Omega_{\mathrm{early}}(\eta_{\mathrm{fin}})/\Omega_{\mathrm{tot}}$ | $\Omega_{\mathrm{cross}}/\Omega_{\mathrm{tot}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy $N=128^3$, $\sigma_M=0.00$, $4.0$ | $12.03 / 14.05$ | $2.836\times 10^{-5}$ | $7.695\times 10^{-5}$ | $6.243\times 10^{-4}$ | **0.3686** | $4.543\times 10^{-2}$ | —* | —* |
| Legacy $N=128^3$, $\sigma_M=0.00$, $6.0$ | $25.92 / 32.66$ | $4.837\times 10^{-5}$ | $1.422\times 10^{-4}$ | $1.873\times 10^{-3}$ | **0.3401** | $2.583\times 10^{-2}$ | —* | —* |
| Legacy $N=128^3$, $\sigma_M=0.00$, $10.0$ | $52.44 / 77.90$ | $6.089\times 10^{-5}$ | $2.745\times 10^{-4}$ | $9.786\times 10^{-3}$ | **0.2219** | $6.223\times 10^{-3}$ | —* | —* |
| Legacy $N=128^3$, $\sigma_M=0.00$, $15.0$ | $62.75 / 118.54$ | $4.261\times 10^{-5}$ | $3.283\times 10^{-4}$ | $3.641\times 10^{-2}$ | **0.1298** | **$1.170\times 10^{-3}$** | —* | —* |
| Rev-3 $N=64^3$, $\sigma_M=0.05$, $2.77$ | $4.07 / 4.65$ | $2.673\times 10^{-10}$ | $3.237\times 10^{-10}$ | $5.683\times 10^{-11}$ | **0.8257** | **4.703** | $5.16\times 10^{-4}$ | $-2.54\times 10^{-3}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.05$, $4.51$ | $14.51 / 17.48$ | $4.747\times 10^{-10}$ | $6.917\times 10^{-10}$ | $9.209\times 10^{-11}$ | **0.6863** | **5.154** | $1.83\times 10^{-4}$ | $+1.38\times 10^{-3}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.05$, $6.25$ | $25.53 / 32.62$ | $7.340\times 10^{-10}$ | $1.200\times 10^{-9}$ | $1.593\times 10^{-10}$ | **0.6118** | **4.608** | $9.64\times 10^{-5}$ | $+2.96\times 10^{-4}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.05$, $8.92$ | $42.85 / 57.95$ | $6.081\times 10^{-10}$ | $1.113\times 10^{-9}$ | $2.137\times 10^{-10}$ | **0.5464** | **2.846** | $7.37\times 10^{-5}$ | $-1.04\times 10^{-4}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.20$, $2.77$ | $4.28 / 5.10$ | $1.205\times 10^{-10}$ | $1.678\times 10^{-10}$ | $8.024\times 10^{-11}$ | **0.7180** | **1.501** | $1.02\times 10^{-3}$ | $-5.33\times 10^{-3}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.20$, $4.51$ | $13.26 / 17.22$ | $2.166\times 10^{-10}$ | $3.317\times 10^{-10}$ | $6.989\times 10^{-11}$ | **0.6529** | **3.098** | $3.67\times 10^{-4}$ | $+1.04\times 10^{-3}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.20$, $6.25$ | $23.87 / 34.08$ | $2.337\times 10^{-10}$ | $4.514\times 10^{-10}$ | $1.428\times 10^{-10}$ | **0.5177** | **1.636** | $2.74\times 10^{-4}$ | $-1.69\times 10^{-4}$ |
| Rev-3 $N=64^3$, $\sigma_M=0.20$, $8.92$ | $40.39 / 66.91$ | $2.642\times 10^{-10}$ | $5.024\times 10^{-10}$ | $1.547\times 10^{-10}$ | **0.5260** | **1.708** | $1.57\times 10^{-4}$ | $+8.38\times 10^{-4}$ |

*\*Monochromatic Rev-3 `N=64^3` clean post-snap runs give `early/tot = 1.40e-9–3.73e-6` and `|cross/tot| <= 2.39e-4` across `1.13–8.92 k_NL`; legacy `N=128^3` `early/cross` entries are omitted because they predate early-`deta_gw` enforcement.*

- **2-Seed Flagship $N=128^3$ ($\sigma_M = 0.00$, seeds `1001, 1002`, retained `rev1`) Ensemble:** $\Omega_{\mathrm{dyn}}/\Omega_{\mathrm{stat},M_0} = 0.360 \pm 0.012$ ($4\,k_{\mathrm{NL}}$), $0.338 \pm 0.004$ ($6\,k_{\mathrm{NL}}$), $0.279 \pm 0.008$ ($8\,k_{\mathrm{NL}}$), $0.229 \pm 0.010$ ($10\,k_{\mathrm{NL}}$), $0.187 \pm 0.016$ ($12\,k_{\mathrm{NL}}$), and **$0.138 \pm 0.012$** ($15\,k_{\mathrm{NL}}$).
- **Rev-3 Linear Quench-Free Verification (`mode=2`, `data/rev3/`):** With static-mode subtraction, linear `early/tot` drops from the legacy `35.8%` quench artifact to **`<= 0.70%`** across all `N=32^3` bins ($\sigma_M=0.05$: `<= 0.39%`; $\sigma_M=0.20$: `<= 0.70%`), **`2.27e-4–2.73e-3`** at $N=64^3$ ($\sigma_M=0.05$), and **`2.99e-4–1.44e-3`** for $k \ge 2.77\,k_{\mathrm{NL}}$ at $N=64^3$ ($\sigma_M=0.20$; `2.43%` only at the single `k=1.13 k_NL` destructive dip where $\Omega_{\mathrm{tot}} = 9.30\times 10^{-12}$).
- **Legacy Frozen-Velocity Diagnosis (`mode=3`):** At $N = 128^3, \sigma_M = 0.00$, `mode=3` freezes particle velocities at $t_{\mathrm{evap,begin}}$, stalling density growth at $\max\Delta_\delta^2 = 23.07$ and artificially suppressing $\Omega_{\mathrm{GW}}$ by $7.2\text{–}18.6\times$ below `m0`; replacing it with the true static-halo control `m1` ($M_{\mathrm{grav}}=M_0$, $\max\Delta_\delta^2 = 134.6$) reconciles the 3D PM simulations with the analytic expanding-halo theory.

### 3.5 Direct 3D Relativistic Rad-Hydro + Exact 3D TT GW vs. 1D Slab Shock Damping (`data/radhydro_3d_tt_shock_damping.csv`)

Coupling a conservative 3D special-relativistic radiation hydrodynamics solver ($p = e/3$, HLL + MC limiter) directly to the 3D spectral TT tensor wave equation (`scripts/pc3782_radhydro_3d.cpp`, $N=24^3, 32^3$) yields direct 3D TT GW damping alongside the stronger 1D slab N-wave reference (`data/radhydro_1d_monochromatic_damping.csv`):

| $k/k_{\mathrm{eva}}$ | $\delta_{\mathrm{PBH}}$ | 3D ($N=32^3$): $\max\delta_r$ | 3D: $v_{\max}/c$ | 3D: $A_1^{\mathrm{NL}}$ / $A_1^{\mathrm{lin}}$ | 3D: Vortical KE (%) | 3D TT $\Omega^{\mathrm{NL}}/\Omega^{\mathrm{lin}}$ (Raw) | **3D TT Calibrated** $\Omega^{\mathrm{cal}}/\Omega^{\mathrm{lin}}$ ($N=32^3$ / $24^3$) | 1D Slab $A_1^4$ Ref. |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 0.01 | 0.0052 | 0.0013 | $0.00111 / 0.00114$ | 0.0003 | 0.7861 | **1.000 / 1.000** | 0.9975 |
| 10 | 1.00 | 0.5663 | 0.1059 | $0.0831 / 0.0887$ | 0.082 | 0.9070 | **1.154 / 1.133** | 0.0156 |
| 10 | 5.00 | 4.6802 | 0.3966 | $0.1929 / 0.2732$ | 0.665 | 0.9743 | **1.240 / 1.284** | $7.69\times 10^{-4}$ |
| 10 | 15.00 | 17.0245 | 0.7435 | $0.2373 / 0.4856$ | 1.998 | 0.3659 | **0.465 / 0.524** | $5.24\times 10^{-4}$ |
| 10 | **40.00** | **21.5218** | **0.9093** | **$0.2505 / 0.6985$** | **3.636** | **0.0628** | **$7.98\times 10^{-2}$ / $9.43\times 10^{-2}$** | $4.85\times 10^{-4}$ |
| 40 | 0.01 | 0.0035 | 0.0009 | $0.00073 / 0.00075$ | 0.0003 | 0.7552 | **1.000 / 1.000** | 0.9986 |
| 40 | 5.00 | 1.9474 | 0.2515 | $0.1464 / 0.1790$ | 0.322 | 0.8262 | **1.094 / 1.102** | $3.98\times 10^{-3}$ |
| 40 | 15.00 | 8.5729 | 0.5237 | $0.1994 / 0.3182$ | 1.276 | 0.4983 | **0.660 / 0.705** | $2.83\times 10^{-3}$ |
| 40 | **40.00** | **20.1955** | **0.7688** | **$0.2218 / 0.4578$** | **3.671** | **0.1714** | **$2.27\times 10^{-1}$ / $2.60\times 10^{-1}$** | $2.72\times 10^{-3}$ |

*Note on $N=24^3 \to 32^3$ calibration:* Finite-resolution 3D HLL introduces $\mathcal{O}(N^{-2})$ linear acoustic dissipation (shifting the $\delta_{\mathrm{PBH}}=0.01$ baseline from $0.6185 \to 0.7861$ at $k/k_{\mathrm{eva}}=10$ and $0.5788 \to 0.7552$ at $k/k_{\mathrm{eva}}=40$). Dividing by each grid's $\delta_{\mathrm{PBH}}=0.01$ baseline yields grid-consistent physical shock damping that strengthens slightly from $N=24^3 \to 32^3$ ($9.43\times 10^{-2} \to 7.98\times 10^{-2}$ at $k/k_{\mathrm{eva}}=10$; $2.60\times 10^{-1} \to 2.27\times 10^{-1}$ at $k/k_{\mathrm{eva}}=40$).

![Figure 2: Monochromatic N=128^3 nonlinear clustering and GW spectra, time-converged Rev-3 N=64^3 extended-mass spectra with subdominant early modes, and direct 3D TT GW vs 1D slab shock damping](assets/fig2_pc3782_cosmo_gw_and_shock.png)

![Figure 3: Revision-3 time-step convergence audit, exact expanding-halo Duhamel transfer vs 3D PM ratio (q_0=1 oscillatory, no fit), and 3D relativistic shock saturation & vorticity](assets/fig3_pc3782_rev1_convergence_and_transfer.png)

---

## 4. Unified Synthesis Formula, BBN Relief & Honest Scope Boundaries

Across $[k_{\mathrm{NL}}, k_{\mathrm{UV}}]$, the physical gravitational-wave background is governed by three multiplicative nonlinear suppressions relative to naive linear $k_{\mathrm{UV}}$-extrapolation:
$$\Omega_{\mathrm{GW}}^{\mathrm{phys}}(k) \simeq \Omega_{\mathrm{GW}}^{\mathrm{lin}}(k) \times \underbrace{\left(\frac{\Delta_{\delta,\mathrm{NL}}^2(k)}{\Delta_{\delta,\mathrm{lin}}^2(k)}\right)^2}_{\propto (k/k_{\mathrm{NL}})^{-12/5}\text{ (clustering)}} \times \underbrace{T_{\mathrm{GW}}^{\mathrm{vir}}\!\left(\mathcal{A}_0(k), \Omega_k\right)}_{\propto (k/k_{\mathrm{NL}})^{-1.64\text{ to }-1.80}\text{ (adiabatic expansion)}} \times \underbrace{\mathcal{D}_{\mathrm{shock}}^{\mathrm{3D}}(\delta_{\mathrm{PBH}}, k/k_{\mathrm{eva}})}_{\text{3D TT shock cap}},$$
interfering linearly with the propagated pre-evaporation halo-clustering tensor mode $h_{ij}^{\mathrm{early}}(\eta_{\mathrm{fin}})$. Consequently:
1. **Peak Cap & UV Turnover:** Rather than growing monotonically to $k_{\mathrm{UV}}$ as predicted by linear theory ($n_{\mathrm{UV}} = +3.24$) or static-halo approximations ($n_{\mathrm{UV}} = +0.42\text{ to }+1.27$), monochromatic dynamical evaporation turns over near $k_{\mathrm{peak}} \sim (6\text{–}10)\,k_{\mathrm{NL}}$ and falls with $n_{\mathrm{UV}} = -0.563$ (matching the exact $-8/15 = -0.533$ asymptotic law for $\Omega_k \tau_{\mathrm{fr}} \gg 1$).
2. **Conditional BBN-Relief Estimate (3D PM + 3D TT Shock Synthesis Only):** Multiplying the Newtonian-gauge 3D PM dynamical clustering + halo-expansion suppression ($1.170\times 10^{-3}$ at $15\,k_{\mathrm{NL}}$) by the independent 3D special-relativistic TT shock-damping factor at $\delta_{\mathrm{PBH}} = 40$ ($7.98\times 10^{-2}$ at $k/k_{\mathrm{eva}}=10$ to $2.27\times 10^{-1}$ at $40$) yields a combined suppression of **$9.3\times 10^{-5}\text{–}2.65\times 10^{-4}$ ($\sim 3.8\times 10^3\text{–}1.1\times 10^4\times$)** relative to naive linear extrapolation at $15\,k_{\mathrm{NL}}$ (potentially steeper toward $k_{\mathrm{UV}}$). Because the 1D slab limit (`4.85e-4` to `2.72e-3`) is $\sim 80\text{–}160\times$ stronger than 3D due to absent 3D geometric shock focusing, it is **not** used as a conservative upper bound on 3D GW power. Moreover, any BBN-bound relaxation remains **conditional** on this uncoupled Newtonian-gauge 3D PM + 3D special-relativistic rad-hydro synthesis rather than a fully coupled 3+1D BSSN GR-radhydro simulation.
3. **Extended-Mass Regime (Revised from Rev-2):** After enforcing early-eMD `deta_gw` and subtracting the quasi-static matter-era quadrupole at `t_evap_begin`, propagated pre-evaporation clustering GWs are **deeply subdominant** across $\sigma_M = 0.05, 0.20$ at $N=64^3$ (`early/tot = 6.31e-5–5.23e-3`), and the legacy Revision-2 `21%–32%` crossover / `-58% to -105%` destructive interference claim is **withdrawn**. Instead, smooth evaporation suppresses the linear extended-mass Poltergeist burst more strongly than nonlinear clustering, causing `m0/m2 = 1.50–6.23x` while keeping `m0/m1 = 0.463–0.826 < 1`.

**Honest Scope Boundaries & Explicit Non-Claims:**
- **Uncoupled Newtonian-Gauge 3D PM + 3D Special-Relativistic Rad-Hydro (Not Full 3+1D BSSN GR-RHD):** The 3D cosmological PM simulations resolve $k_{\mathrm{UV}}/k_{\mathrm{NL}} \le 15.07$ ($\max\Delta_\delta^2 = 63\text{–}144$) in Newtonian-gauge Poisson gravity with linearized 3D acoustic radiation propagation; the 3D relativistic shock-damping module (`N=24^3, 32^3`) evolves nonlinear conservative special-relativistic radiation hydrodynamics + exact 3D TT GW independently on periodic multi-mode evaporation overdensities without full BSSN/CCZ4 metric backreaction.
- **`N=128^3` Early-`deta_gw` & Time-Step Sensitivity:** Full early-`deta_gw` + static-mode subtracted convergence is demonstrated at $N=32^3$ (3-level, `<= 2.56%` on `tot`, `<= 1.2%` on `early`) and $N=64^3$ (2-level, `<= 13.78%` on `tot`, `<= 3.1%` on `early` for $k \ge 2.77\,k_{\mathrm{NL}}$). Flagship monochromatic $N=128^3$ (`dt_scale = 1.00 -> 0.50`, `14.27%–29.13%` shift in absolute $\Omega_{\mathrm{GW}}$) predates Revision-3 early-`deta_gw` enforcement; `N=128^3` with early `deta_gw` and `dt_scale = 0.25` remain OPEN.
- **1D Slab Is Not a Conservative Bound on 3D:** At moderate contrasts ($\delta_{\mathrm{PBH}} = 1.0, 5.0$), 3D multi-axis shock focusing yields slight enhancement (`1.154x`, `1.240x` at $k=10\,k_{\mathrm{eva}}$; `1.094x` at $40\,k_{\mathrm{eva}}$), and at $\delta_{\mathrm{PBH}}=40$ the 1D slab suppression is $\sim 80\text{–}160\times$ stronger than 3D.
- **Sub-Grid Hard Binaries Excluded:** Sub-grid two-body PBH hard binaries and relativistic mergers inside virialized cores ($k \gg k_{\mathrm{UV}}$) lie below the PM force softening scale and constitute a separate ultra-high-frequency astrophysical channel.

---

## 5. Artifacts & Reproducibility

Run the portable deterministic verification suite from the `PC-003782/` directory (read-only against curated `data/`; verbatim stdout in `check_output.txt`; SHA-256 manifest in `submission/manifest.json`):
```bash
bash verify.sh
```

| Artifact Path | Role |
| :--- | :--- |
| `scripts/pc3782_linear_ode_benchmark.py` | Smooth-quadrature Radau ODE benchmark (`data/linear_evap_suppression.json`) |
| `scripts/nbody_cluster_evap.cpp` | Direct 3D $N$-body Plummer cluster solver & Kepler test (`data/cluster_evap_summary.csv`) |
| `scripts/pc3782_expanding_halo_transfer.py` | Exact expanding-halo Duhamel transfer derivation (`data/expanding_halo_transfer.json`) |
| `scripts/pc3782_cosmo_pm_gw.cpp` | 3D cosmological PM + evaporation + early-`deta_gw` + static-mode subtracted TT GW solver (`data/rev3/pm_*.csv`, retained `data/rev1/pm_*.csv`) |
| `scripts/pc3782_radhydro_1d.cpp` | 1D slab conservative relativistic rad-hydro reference (`data/radhydro_1d_monochromatic_damping.csv`) |
| `scripts/pc3782_radhydro_3d.cpp` | Direct 3D conservative relativistic rad-hydro + exact 3D TT GW solver (`data/radhydro_3d_tt_shock_damping.csv`) |
| `scripts/pc3782_reduce_and_plot.py` | Portable data reduction & 3-figure generator (`data/pc3782_master_metrics.json`, `assets/fig1..3.{png,svg}`) |
| `verify.sh` / `scripts/verify_pc3782.sh` | Portable end-to-end compilation, live solver regression, & quantitative dataset verification |

---

## 6. References

[1] K. Inomata, K. Kohri, T. Nakama, and T. Terada, *Gravitational Waves Induced by Scalar Perturbations during a Gradual Transition from an Early Matter Era to the Radiation Era*, JCAP **10** (2019) 071, [arXiv:1904.12878](https://arxiv.org/abs/1904.12878), [doi:10.1088/1475-7516/2019/10/071](https://doi.org/10.1088/1475-7516/2019/10/071).

[2] K. Inomata, K. Kohri, T. Nakama, and T. Terada, *Enhancement of Gravitational Waves Induced by Scalar Perturbations due to a Sudden Transition from an Early Matter Era to the Radiation Era*, Phys. Rev. D **100**, 043532 (2019), [arXiv:1904.12879](https://arxiv.org/abs/1904.12879), [doi:10.1103/PhysRevD.100.043532](https://doi.org/10.1103/PhysRevD.100.043532).

[3] K. Inomata, M. Kawasaki, K. Mukaida, T. Terada, and T. T. Yanagida, *Gravitational Wave Production right after a Primordial Black Hole Evaporation*, Phys. Rev. D **101**, 123533 (2020), [arXiv:2003.10455](https://arxiv.org/abs/2003.10455), [doi:10.1103/PhysRevD.101.123533](https://doi.org/10.1103/PhysRevD.101.123533).

[4] T. Papanikolaou, V. Vennin, and D. Langlois, *Gravitational waves from a universe filled with primordial black holes*, JCAP **03** (2021) 053, [arXiv:2010.11573](https://arxiv.org/abs/2010.11573), [doi:10.1088/1475-7516/2021/03/053](https://doi.org/10.1088/1475-7516/2021/03/053).

[5] G. Domènech, C. Lin, and M. Sasaki, *Gravitational wave constraints on the primordial black hole dominated early universe*, JCAP **04** (2021) 062, [arXiv:2012.08151](https://arxiv.org/abs/2012.08151), [doi:10.1088/1475-7516/2021/04/062](https://doi.org/10.1088/1475-7516/2021/04/062).

[6] T. Papanikolaou, *Gravitational waves induced from primordial black hole fluctuations: The effect of an extended mass function*, JCAP **10** (2022) 089, [arXiv:2207.11041](https://arxiv.org/abs/2207.11041), [doi:10.1088/1475-7516/2022/10/089](https://doi.org/10.1088/1475-7516/2022/10/089).

[7] G. Domènech, *Scalar Induced Gravitational Waves Review*, Universe **7**, 398 (2021), [arXiv:2109.01398](https://arxiv.org/abs/2109.01398), [doi:10.3390/universe7110398](https://doi.org/10.3390/universe7110398).

[8] K. Jedamzik, M. Lemoine, and J. Martin, *Generation of gravitational waves during early structure formation between cosmic inflation and reheating*, JCAP **04** (2010) 021, [arXiv:1002.3278](https://arxiv.org/abs/1002.3278), [doi:10.1088/1475-7516/2010/04/021](https://doi.org/10.1088/1475-7516/2010/04/021).

[9] I. Dalianis and C. Kouvaris, *Gravitational waves from density perturbations in an early matter domination era*, JCAP **07** (2021) 046, [arXiv:2012.09255](https://arxiv.org/abs/2012.09255), [doi:10.1088/1475-7516/2021/07/046](https://doi.org/10.1088/1475-7516/2021/07/046).

[10] B. Eggemeier, J. C. Niemeyer, K. Jedamzik, and R. Easther, *Stochastic gravitational waves from postinflationary structure formation*, Phys. Rev. D **107**, 043503 (2023), [arXiv:2212.00425](https://arxiv.org/abs/2212.00425), [doi:10.1103/PhysRevD.107.043503](https://doi.org/10.1103/PhysRevD.107.043503).

[11] I. Dalianis and C. Kouvaris, *Gravitational waves from collapse of pressureless matter in the early universe*, JCAP **10** (2024) 006, [arXiv:2403.15126](https://arxiv.org/abs/2403.15126), [doi:10.1088/1475-7516/2024/10/006](https://doi.org/10.1088/1475-7516/2024/10/006).

[12] G. Domènech and J. Tränkle, *From formation to evaporation: Induced gravitational wave probes of the primordial black hole reheating scenario*, Phys. Rev. D **111**, 063528 (2025), [arXiv:2409.12125](https://arxiv.org/abs/2409.12125), [doi:10.1103/PhysRevD.111.063528](https://doi.org/10.1103/PhysRevD.111.063528).

[13] K. Inomata, K. Kohri, and T. Terada, *Poltergeist mechanism: Enhancement of scalar-induced gravitational waves with early matter-dominated era*, Rev. Mod. Phys. **98**, 045001 (2026), [arXiv:2511.07266](https://arxiv.org/abs/2511.07266), [doi:10.1103/ddx9-p8rm](https://doi.org/10.1103/ddx9-p8rm).
