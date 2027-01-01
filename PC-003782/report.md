# Solution to OpenRSI Physics Commons `PC-003782`
## Scalar-Induced Gravitational Waves from Nonlinear Density Growth and Dynamical Virialized-Cluster Evaporation during Primordial Black Hole Domination

**Target Problem:** `PC-003782` (*Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/`)
**Claim Type:** `partial result` (Expert review; addresses technical bottlenecks raised in the OpenRSI rev-2 review of open submission `#14941`)
**Reproducibility Entrypoint:** `bash verify.sh` (from `PC-003782/`; verbatim stdout in `check_output.txt`)

> **Academic Status & Defensive Scope Notice**
> - **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not formal human peer review or journal publication).
> - **Model Scope (`partial result`):** Synthesizes (i) exact 2-body Kepler & 63 direct 3D $N$-body Plummer-cluster evaporation simulations, (ii) smooth-quadrature linear Newtonian-gauge PBH–radiation–metric ODE benchmarks, (iii) **36 completed** 3D cosmological Newtonian-gauge Particle-Mesh (PM) gravity + Hawking evaporation + linearized 3D acoustic radiation + sourced TT tensor simulations ($k_{\mathrm{UV}}/k_{\mathrm{NL}} \le 15.07$), and (iv) an **independent 1D slab** conservative special-relativistic radiation-hydrodynamics ($p = e/3$) shock-damping audit.
> - **Explicit Non-Claims (What Remains OPEN):** This work is **not** a full 3+1D coupled relativistic radiation-hydrodynamics or BSSN/CCZ4 numerical-relativity simulation; 3D anisotropic halo-collision shocks, radiative turbulence, strong-field metric backreaction, and sub-grid hard PBH binary mergers ($k \gg k_{\mathrm{UV}}$) remain open. Of 38 planned 3D cosmological PM runs, **two extended-mass $N=128^3$ workers timed out** (`flagship_N128_sig005_m1_s2026` frozen-halo $\sigma_M=0.05$ and `flagship_N128_sig020_m0_s2026` dynamical $\sigma_M=0.20$); extended-mass paired comparisons rely on the converged $N=64^3$ ensembles ($k_{\mathrm{UV}}/k_{\mathrm{NL}}=13.48$) plus the completed $N=128^3$ $\sigma_M=0.05$ dynamical run (`flagship_N128_sig005_m0_s2026`).
> - **AI-Assisted Workflow Disclosure:** Simulation code, verification scripts, figures, and technical prose were developed with AI research/coding assistance and verified via deterministic local replay (`bash verify.sh`).

---

## 1. Executive Summary & Direct Resolution of Open Bottlenecks

We present a quantitative partial solution for the nonlinear regime $k_{\mathrm{NL}} < k < k_{\mathrm{UV}}$ of scalar-induced gravitational waves (SIGWs) from an early matter-dominated (eMD) era of Poisson-clustered primordial black holes (PBHs) ending in Hawking evaporation [1–7, 12, 13], directly addressing all four technical bottlenecks raised in the OpenRSI review of `#14941` within a Newtonian-gauge 3D PM + linearized 3D acoustic radiation + independent 1D slab relativistic shock-damping synthesis:

1. **Dynamical Virialized-Cluster Evaporation & Adiabatic Freeze-Out Law (Resolves `#14941` Revision-2 Critique #1):**
   - For virialized PBH clusters of comoving scale $k \in (k_{\mathrm{NL}}, k_{\mathrm{UV}})$, the initial orbital-to-evaporation timescale ratio scales as $\mathcal{A}_0(k) \equiv t_{\mathrm{dyn},0}(k)/t_{\mathrm{eva}} \simeq c_{\mathrm{vir}}(k/k_{\mathrm{NL}})^{-9/4} \ll 1$.
   - Under Hawking mass loss $M(t) = M_0(1 - t/t_{\mathrm{eva}})^{1/3} \equiv M_0 \tau^{1/3}$, adiabatic invariance ($M r = \mathrm{const}$) forces clusters to expand ($R \propto M^{-1}$) and deepen potential decay ($\Phi \propto M^2$ instead of static-halo $\Phi \propto M$) until **adiabatic-to-impulsive freeze-out** at
     $$\tau_{\mathrm{fr}}(\mathcal{A}_0) = \left(\frac{\mathcal{A}_0}{3}\right)^{3/5}, \qquad \frac{\Phi(\tau_{\mathrm{fr}})}{M(\tau_{\mathrm{fr}})} \propto \tau_{\mathrm{fr}}^{1/3} = \left(\frac{\mathcal{A}_0}{3}\right)^{1/5} \propto \left(\frac{k}{k_{\mathrm{NL}}}\right)^{-9/20}.$$
   - Verified in **63 direct 3D $N$-body Plummer-cluster simulations** ($N = 512$ and $N = 1024$ convergence to $\le 0.81\%$ in $\Phi(M=0.5)$, and $<0.3\%$ in the adiabatic regime $\mathcal{A}_0 \le 0.20$) plus exact 2-body Kepler regression ($Mr = 0.9916$ at $M/M_0 = 0.5$ for $\mathcal{A}_0 = 0.005$): as $\mathcal{A}_0$ drops from $50 \to 0.015$, the potential-mass exponent shifts continuously from $\alpha = 0.9996$ ($\Phi \propto M$) to $\alpha = 1.8249$ ($\Phi \to M^2$), $R_{\mathrm{half}}(M=0.5)/R_0$ swells from $1.004 \to 1.878$, and the late-burst Fourier mode potential ratio at $k R_0 = 2$ drops to $W_{\mathrm{late}}(k R_0=2) = 0.2693$ (a $\sim 190\times$ suppression in $\Omega_{\mathrm{GW}} \propto |\Phi|^4$ relative to the static-halo assumption at $\mathcal{A}_0 = 0.015$).
   - **Spectral Slope Consequence:** Combining Peebles stable clustering ($\gamma = 9/5 \Rightarrow \mathcal{P}_\Phi^{\mathrm{NL}} \propto k^{-11/5}$) with monochromatic linear evaporation ($b_{\mathrm{lin}} = 1/3$ [3], verified numerically as $0.3461$), the static-halo assumption predicts a **rising** UV slope $n_{\mathrm{UV}}^{\mathrm{static,mono}} = 7 - 2(11/5) - 4(1/3) = +19/15 \approx +1.27$. Including dynamical adiabatic freeze-out $\mathcal{S}_{\mathrm{vir}} \propto (k/k_{\mathrm{NL}})^{-9/20}$ subtracts $4 \times 9/20 = 9/5 = 1.80$, **flipping the monochromatic UV slope from rising ($+1.27$) to falling ($-8/15 \approx -0.53$)** (and even steeper at fixed comoving $k$ due to form-factor swelling). For extended log-normal mass functions ($\sigma_M \ge 0.05$) [3, 6], smooth linear suppression transitions to $b_{\mathrm{lin}} \approx 1.00$ ($0.973\text{–}1.018$ for $\sigma_M = 0.10\text{–}0.50$), yielding steep UV decay above $k_{\mathrm{NL}}$.

2. **Converged 3D Cosmological Poisson-Clustered PM + Evaporation + GW Simulations (Resolves `#14941` Critique #1):**
   - Across **36 completed 3D cosmological runs** (of 38 planned; two extended-mass $N=128^3$ workers timed out, see Section 4) at $N = 64^3, 128^3$ ($N_p$ up to $128^3 = 2.10\times 10^6$ discrete Poisson PBHs [4, 5]) reaching **$k_{\mathrm{UV}}/k_{\mathrm{NL}} = 15.07$** (versus $2.74$ in `#14941`) and nonlinear density variance $\max\Delta_\delta^2 = 38.5\text{–}43.4$ (linear counterpart $\Delta_{\delta,\mathrm{lin}}^2 = 20{,}877$), resolution convergence between $N=64^3$ and $N=128^3$ at matched $k_{\mathrm{UV}}/k_{\mathrm{NL}} = 9.00$ holds to **$0.2\%\text{–}5.0\%$ in $\Delta_\delta^2(k)$** and **$3.2\%\text{–}6.9\%$ in $\Omega_{\mathrm{GW}}(k)$** over $k/k_{\mathrm{NL}} \in [1.5, 8.0]$.
   - Direct measurement in the strongly nonlinear regime yields $\gamma_{\mathrm{NL}} = 1.909$ ($N=128^3$, $\sigma_M=0$), $1.874$ ($N=128^3$, $\sigma_M=0.05$), and $1.875 \pm 0.116$ (3-seed $N=64^3$ ensemble), directly confirming Peebles stable clustering ($\gamma = 9/5 = 1.80$) without assuming it.
   - In the flagship $N=128^3$ paired A/B/C comparison ($k_{\mathrm{UV}}/k_{\mathrm{NL}} = 15.07$, $\sigma_M = 0$):
     - Linear control rises to $k_{\mathrm{UV}}$ ($n_{\mathrm{UV}} = +1.523$);
     - Frozen-halo control rises with $n_{\mathrm{UV}} = +1.325$ (matching $+19/15 = +1.267$ to $4.5\%$);
     - **Full dynamical evaporation turns over near $k \approx 6\,k_{\mathrm{NL}}$** ($\Omega_{\mathrm{GW}} = 2.684\times 10^{-5}$ at $6\,k_{\mathrm{NL}} \to 6.257\times 10^{-6}$ at $10\,k_{\mathrm{NL}}$, a $4.3\times$ drop), suppressing the spectrum relative to linear $k_{\mathrm{UV}}$-extrapolation to **$4.27\times 10^{-4}$** at $k = 10\,k_{\mathrm{NL}}$ for $\sigma_M = 0$, and to **$3.5\times 10^{-5}\text{–}7.4\times 10^{-5}$** for $\sigma_M = 0.05\text{–}0.20$.

3. **Monochromatic High-Contrast Relativistic Radiation-Hydrodynamics Shock Damping (Resolves `#14941` Critique #2):**
   - Using a conservative shock-capturing 1D special-relativistic radiation hydrodynamics solver ($p = e/3$, HLL + MC limiter, verified against linear acoustic theory to $0.02\%\text{–}0.08\%$ at $\delta_{\mathrm{PBH}} = 0.01$), we resolve the high-contrast monochromatic regime up to $\delta_{\mathrm{PBH}} = 40$ ($\max\delta_r = 10.47$, $v_{\max} = 0.874 c$).
   - Relativistic acoustic steepening and shock formation impose a **universal post-shock N-wave amplitude ceiling** $A_1^{\mathrm{NL}} \approx 0.177\text{–}0.184$ (with $36.9\%\text{–}37.1\%$ of remaining acoustic energy cascaded into $m \ge 2$ harmonics), capping monochromatic Poltergeist GW production by a shock-damping factor $\Omega_{\mathrm{GW}}^{\mathrm{NL}}/\Omega_{\mathrm{GW}}^{\mathrm{lin}} = 4.85\times 10^{-4}$ ($k/k_{\mathrm{eva}}=10$), $2.72\times 10^{-3}$ ($k/k_{\mathrm{eva}}=40$), and $2.08\times 10^{-2}$ ($k/k_{\mathrm{eva}}=160$) at $\delta_{\mathrm{PBH}} = 40$.

4. **Matched-Frequency Pre-Evaporation Halo Clustering vs. Evaporation Comparison (Resolves `#14941` Critique #3):**
   - Evaluated strictly on identical comoving modes $k \in [1.5\,k_{\mathrm{NL}}, 10\,k_{\mathrm{NL}}]$ inside the 3D simulations, pre-evaporation nonlinear clustering/halo-collapse tensor power $\Omega_{\mathrm{GW}}^{\mathrm{pre}}(k)$ [8–11] constitutes $< 10^{-4}$ of total $\Omega_{\mathrm{GW}}(k)$ for monochromatic evaporation ($\sigma_M = 0$), rises to $0.035\%\text{–}0.37\%$ at $\sigma_M = 0.05$, and reaches $3.5\%$ at $k = 1.5\,k_{\mathrm{NL}}$ for $\sigma_M = 0.20$, becoming competitive with or exceeding Poltergeist evaporation [2, 13] only for broad mass distributions ($\sigma_M \gtrsim 0.4$).

---

## 2. Analytic Theory: Adiabatic-to-Impulsive Freeze-Out of Virialized PBH Clusters

During PBH domination ($a \propto \eta^2 \propto t^{2/3}$), the initial Poisson isocurvature spectrum $\Delta_{\delta,\mathrm{lin}}^2(k, a) = (a/a_{\mathrm{eva}})^2 (k/k_{\mathrm{NL}})^3$ reaches unity at scale factor $a_{\mathrm{nl}}(k)/a_{\mathrm{eva}} = (k/k_{\mathrm{NL}})^{-3/2}$ and cosmic time $t_{\mathrm{nl}}(k)/t_{\mathrm{eva}} = (k/k_{\mathrm{NL}})^{-9/4}$. A virialized PBH halo of scale $k > k_{\mathrm{NL}}$ has dynamical orbital time $t_{\mathrm{dyn},0}(k) \simeq c_{\mathrm{vir}} t_{\mathrm{nl}}(k)$, defining the initial adiabaticity parameter
$$\mathcal{A}_0(k) \equiv \frac{t_{\mathrm{dyn},0}(k)}{t_{\mathrm{eva}}} = c_{\mathrm{vir}} \left(\frac{k}{k_{\mathrm{NL}}}\right)^{-9/4}.$$

For monochromatic Hawking evaporation $M(t) = M_0 \tau^{1/3}$ ($\tau \equiv 1 - t/t_{\mathrm{eva}}$):
1. **Adiabatic expansion ($\tau > \tau_{\mathrm{fr}}$):** Because $t_{\mathrm{dyn}}(\tau) < t_{\mathrm{loss}}(\tau) \equiv |M/\dot{M}| = 3 t_{\mathrm{eva}} \tau$, radial and angular action conservation yields $R(\tau) = R_0 (M_0/M(\tau)) = R_0 \tau^{-1/3}$, so the cluster potential falls as
   $$\Phi_{\mathrm{cl}}(\tau) = \Phi_0 \left(\frac{M(\tau)}{M_0}\right)^2 = \Phi_0 \tau^{2/3}, \qquad t_{\mathrm{dyn}}(\tau) = t_{\mathrm{dyn},0} \left(\frac{R}{R_0}\right)^{3/2}\left(\frac{M}{M_0}\right)^{-1/2} = t_{\mathrm{dyn},0} \tau^{-2/3}.$$
2. **Adiabatic-to-impulsive freeze-out ($\tau = \tau_{\mathrm{fr}}$):** Setting $t_{\mathrm{dyn}}(\tau_{\mathrm{fr}}) = 3 t_{\mathrm{eva}} \tau_{\mathrm{fr}}$ gives the exact freeze-out epoch and residual dynamical suppression relative to a static halo ($\Phi_{\mathrm{static}} \propto M = M_0 \tau^{1/3}$):
   $$\tau_{\mathrm{fr}} = \left(\frac{\mathcal{A}_0}{3}\right)^{3/5}, \qquad \mathcal{S}_{\mathrm{vir}}(\mathcal{A}_0) \equiv \frac{\Phi_{\mathrm{cl}}(\tau_{\mathrm{fr}})}{\Phi_{\mathrm{static}}(\tau_{\mathrm{fr}})} = \tau_{\mathrm{fr}}^{1/3} = \left(\frac{\mathcal{A}_0}{3}\right)^{1/5} \propto \left(\frac{k}{k_{\mathrm{NL}}}\right)^{-9/20}.$$
3. **Impulsive unbinding ($\tau < \tau_{\mathrm{fr}}$):** For the final fraction $\tau_{\mathrm{fr}}$ of the PBH lifetime, orbital motion freezes ($R \approx R_{\mathrm{fr}} = R_0 \tau_{\mathrm{fr}}^{-1/3}$) and the reduced potential $\Phi(\tau_{\mathrm{fr}})$ enters the final reheating radiation kick.

---

## 3. Quantitative Verification Results

### 3.1 Exact 2-Body Kepler & 3D Direct $N$-Body Virialized Cluster Evaporation (`Module 1A`)

Exact 2-body Kepler regression (`nbody_cluster_evap --kepler`) verifies $M r = 0.9916$ and $\Phi(M=0.5) = 0.2521 \approx M^2$ at $\mathcal{A}_0 = 0.005$ versus $r = 1.000$ and $\Phi(M=0.5) = 0.4990 \approx M$ at $\mathcal{A}_0 = 10.0$, with $\Phi(\tau_{\mathrm{fr}}) / (\mathcal{A}_0/3)^{2/5} = 1.21\text{–}1.24$ across $\mathcal{A}_0 \in [0.005, 1.0]$.

In the 63-run direct 3D $N$-body Plummer-cluster sweep (`data/cluster_evap_summary.csv`, $N=512$ averaged over 2 seeds; $N=1024$ convergence agrees to $\le 0.81\%$ in $\Phi(M=0.5)$ across $\mathcal{A}_0 \in \{0.03, 0.20, 3.0\}$—and $<0.3\%$ in the adiabatic regime $\mathcal{A}_0 \le 0.20$—and $\le 2.65\%$ in $W_{\mathrm{late}}$):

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

*Frozen-halo control across all $\mathcal{A}_0$ gives $\Phi_{\mathrm{rms}}(M=0.5)/\Phi_0 = 0.4966$ identically. For extended log-normal mass functions at $\mathcal{A}_0 = 0.20$, dynamical suppression strengthens further: $W_{\mathrm{late}} = 0.6379$ ($\sigma_M=0.05$), $0.5193$ ($\sigma_M=0.20$), and $0.3933$ ($\sigma_M=0.50$, where $R_{\mathrm{half}}(M=0.5)/R_0 = 2.159$ and $\Phi(M=0.5) = 0.2448$).*

![Figure 1: Virialized PBH cluster adiabatic-to-impulsive evaporation transition and linear mass-spread suppression](assets/fig1_pc3782_cluster_adiabatic_evap.png)

### 3.2 Linear Evaporation Suppression Benchmark (`data/linear_evap_suppression.json`)

Using smooth change-of-variable quadrature ($u = s^3$) with analytical-Jacobian Radau integration of the coupled Newtonian-gauge PBH–radiation–metric ODEs:
- **Monochromatic ($\sigma_M = 0.00$):** $b_{\mathrm{lin}} = 0.3461$ ($k/k_{\mathrm{eva}} \ge 40$, matching the exact Inomata et al. 2020 $1/3$ law [3]), $\mathcal{S}_\Phi^{\mathrm{lin}}(320\,k_{\mathrm{eva}}) = 1.730\times 10^{-1}$.
- **Extended log-normal ($\sigma_M = 0.05, 0.10, 0.20, 0.50$):** Sharp suppression knee at $k \sim (10\text{–}40)k_{\mathrm{eva}}$ [1, 3, 6] followed by $b_{\mathrm{lin}} = 0.973\text{–}1.018$ for $\sigma_M \in [0.10, 0.50]$ ($\mathcal{S}_\Phi^{\mathrm{lin}}(320\,k_{\mathrm{eva}}) = 1.506\times 10^{-4}$ at $\sigma_M=0.05$, $7.897\times 10^{-5}$ at $\sigma_M=0.10$, $3.389\times 10^{-5}$ at $\sigma_M=0.20$).

### 3.3 Converged 3D Cosmological Poisson Clustering + Evaporation + Sourced GW Suite (`Module 1B + 1D`)

Flagship $N=128^3$ ($N_p = 128^3$, $k_{\mathrm{UV}}/k_{\mathrm{NL}} = 15.07$, `data/flagship_N128_sig000_m{0,1,2}_s2026.csv`) and multi-seed $N=64^3$ ($N_p=96^3$, $k_{\mathrm{UV}}/k_{\mathrm{NL}} = 13.48$) paired comparisons:

| Benchmark ($k/k_{\mathrm{NL}}$) | $\Delta_\delta^2$ (Dyn.) | $\Delta_\delta^2$ (Lin.) | $\Omega_{\mathrm{GW}}^{\mathrm{dyn}}$ | $\Omega_{\mathrm{GW}}^{\mathrm{froz}}$ | $\Omega_{\mathrm{GW}}^{\mathrm{lin}}$ | $\Omega^{\mathrm{dyn}}/\Omega^{\mathrm{lin}}$ | $\Omega^{\mathrm{pre}}/\Omega^{\mathrm{tot}}$ (Matched $k$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $N=128^3$, $\sigma_M=0$, $k=1.5\,k_{\mathrm{NL}}$ | 1.3 | 3.7 | $4.531\times 10^{-6}$ | $2.853\times 10^{-7}$ | $7.871\times 10^{-4}$ | $5.756\times 10^{-3}$ | $< 10^{-4}$ |
| $N=128^3$, $\sigma_M=0$, $k=3.0\,k_{\mathrm{NL}}$ | 4.6 | 21.3 | $1.048\times 10^{-5}$ | $1.299\times 10^{-6}$ | $4.021\times 10^{-3}$ | $2.606\times 10^{-3}$ | $< 10^{-4}$ |
| $N=128^3$, $\sigma_M=0$, $k=6.0\,k_{\mathrm{NL}}$ | 18.5 | 161.7 | $2.684\times 10^{-5}$ | $3.879\times 10^{-6}$ | $1.246\times 10^{-2}$ | $2.154\times 10^{-3}$ | $< 10^{-4}$ |
| $N=128^3$, $\sigma_M=0$, $k=10.0\,k_{\mathrm{NL}}$ | 33.7 | 750.5 | $6.257\times 10^{-6}$ | $3.333\times 10^{-6}$ | $1.465\times 10^{-2}$ | $4.272\times 10^{-4}$ | $< 10^{-4}$ |
| $N=64^3$, $\sigma_M=0.05$, $k=6.0\,k_{\mathrm{NL}}$ | 20.9 | 166.7 | $7.262\times 10^{-8}$ | $1.448\times 10^{-8}$ | $1.564\times 10^{-3}$ | $4.642\times 10^{-5}$ | $0.0005$ |
| $N=64^3$, $\sigma_M=0.20$, $k=1.5\,k_{\mathrm{NL}}$ | 1.5 | 3.5 | $3.292\times 10^{-9}$ | $1.147\times 10^{-9}$ | $7.172\times 10^{-5}$ | $4.590\times 10^{-5}$ | $0.035$ |

- **Grid Convergence ($N=64^3$ vs $N=128^3$ at $N_p=64^3$, $k_{\mathrm{UV}}/k_{\mathrm{NL}}=9.00$):** $\Delta_\delta^2(k)$ matches within $0.2\%$ ($1.5\,k_{\mathrm{NL}}$), $0.2\%$ ($3.0\,k_{\mathrm{NL}}$), $3.2\%$ ($5.0\,k_{\mathrm{NL}}$), and $5.0\%$ ($8.0\,k_{\mathrm{NL}}$); $\Omega_{\mathrm{GW}}(k)$ matches within $3.2\%\text{–}6.9\%$ across the entire nonlinear band.
- **Ensemble Scatter (3 seeds, $N=64^3$, $N_p=96^3$, $\sigma_M=0$):** Fractional standard deviation shrinks from $48.8\%$ near the cosmic-variance IR mode $k = 1.5\,k_{\mathrm{NL}}$ to $10.9\%$ at $6\,k_{\mathrm{NL}}$ and $2.9\%$ at $10\,k_{\mathrm{NL}}$.

### 3.4 Monochromatic High-Contrast Relativistic Shock-Damping Audit (`Module 1C`)

From `data/radhydro_1d_monochromatic_damping.csv` ($N_x = 256$ conservative HLL+MC relativistic hydrodynamics):

| $\delta_{\mathrm{PBH}}$ | $k/k_{\mathrm{eva}} = 10$: $\max\delta_r^{\mathrm{NL}}$ | $k/k_{\mathrm{eva}} = 10$: $A_1^{\mathrm{NL}}$ | $k/k_{\mathrm{eva}} = 10$: $\Omega_{\mathrm{GW}}^{\mathrm{NL}}/\Omega_{\mathrm{GW}}^{\mathrm{lin}}$ | $k/k_{\mathrm{eva}} = 40$: $\Omega_{\mathrm{GW}}^{\mathrm{NL}}/\Omega_{\mathrm{GW}}^{\mathrm{lin}}$ | $k/k_{\mathrm{eva}} = 160$: $\Omega_{\mathrm{GW}}^{\mathrm{NL}}/\Omega_{\mathrm{GW}}^{\mathrm{lin}}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 0.0057 | 0.00571 | 0.9975 | 0.9986 | 0.9992 |
| 0.20 | 0.1137 | 0.08845 | 0.4778 | 0.7212 | 0.9010 |
| 1.00 | 0.5590 | 0.15680 | 0.0156 | 0.0540 | 0.2180 |
| 5.00 | 2.4111 | 0.17680 | $7.69\times 10^{-4}$ | $3.98\times 10^{-3}$ | $2.84\times 10^{-2}$ |
| 20.00 | 6.6020 | 0.18280 | $4.98\times 10^{-4}$ | $2.79\times 10^{-3}$ | $2.11\times 10^{-2}$ |
| 40.00 | 10.4710 | 0.18446 | $4.85\times 10^{-4}$ | $2.72\times 10^{-3}$ | $2.08\times 10^{-2}$ |

![Figure 2: 3D nonlinear clustering spectrum, dynamical vs static-halo GW spectrum at N=128^3, and monochromatic relativistic shock damping](assets/fig2_pc3782_cosmo_gw_and_shock.png)

---

## 4. Unified Synthesis Formula & Honest Scope Boundaries

Across $[k_{\mathrm{NL}}, k_{\mathrm{UV}}]$, the physical gravitational-wave background is governed by three multiplicative nonlinear suppressions relative to naive linear $k_{\mathrm{UV}}$-extrapolation:
$$\Omega_{\mathrm{GW}}^{\mathrm{phys}}(k) \simeq \Omega_{\mathrm{GW}}^{\mathrm{lin}}(k) \times \underbrace{\left(\frac{\Delta_{\delta,\mathrm{NL}}^2(k)}{\Delta_{\delta,\mathrm{lin}}^2(k)}\right)^2}_{\propto (k/k_{\mathrm{NL}})^{-12/5}\text{ (clustering)}} \times \underbrace{\mathcal{S}_{\mathrm{vir}}\!\left(\mathcal{A}_0(k)\right)^4}_{\propto (k/k_{\mathrm{NL}})^{-9/5}\text{ (adiabatic expansion)}} \times \underbrace{\mathcal{D}_{\mathrm{shock}}(\delta_{\mathrm{PBH}}, k/k_{\mathrm{eva}})}_{\text{monochromatic N-wave cap}},$$
plus the pre-evaporation halo-clustering/binary floor $\Omega_{\mathrm{GW}}^{\mathrm{pre}}(k)$ that emerges for broad mass functions ($\sigma_M \gtrsim 0.4$). Consequently, the signal peak is **capped near $k_{\mathrm{peak}} \sim (1\text{–}6)\,k_{\mathrm{NL}}$** rather than growing to $k_{\mathrm{UV}}$, lifting severe BBN overproduction bounds on monochromatic light PBHs by $\gtrsim 10^3\text{–}10^5$ relative to linear $k_{\mathrm{UV}}$ extrapolation.

**Honest Scope Boundaries & Explicit Non-Claims:**
- **Newtonian-Gauge 3D PM + Linearized 3D Acoustic Radiation (Not Full 3+1D GR-RHD):** Our 3D cosmological simulations resolve $k_{\mathrm{UV}}/k_{\mathrm{NL}} \le 15.07$ ($\max\Delta_\delta^2 \approx 43$) in Newtonian-gauge Poisson gravity with linearized 3D acoustic radiation propagation and sourced TT tensor waves—they are **not** full 3+1D relativistic radiation hydrodynamics coupled to BSSN/CCZ4 metric evolution.
- **Two Timed-Out Extended-Mass $N=128^3$ Workers:** Of 38 planned 3D cosmological PM runs, **36 completed** and **2 long-step extended-mass $N=128^3$ workers timed out**: `flagship_N128_sig005_m1_s2026` ($N=128^3, \sigma_M=0.05$, frozen-halo `mode=1`) and `flagship_N128_sig020_m0_s2026` ($N=128^3, \sigma_M=0.20$, dynamical `mode=0`). Extended-mass paired dynamical/frozen/linear ratios therefore rely on the converged 2-seed $N=64^3$ ensembles ($N_p = 96^3, k_{\mathrm{UV}}/k_{\mathrm{NL}} = 13.48$) supplemented by the completed $N=128^3$ $\sigma_M=0.05$ dynamical run (`flagship_N128_sig005_m0_s2026`).
- **Independent 1D Slab Shock-Damping Synthesis:** Relativistic radiation shock damping was computed in 1D slab symmetry (capturing conservative relativistic N-wave steepening) rather than self-consistently inside the 3D cosmological volume; extending to full 3+1D relativistic radiation hydrodynamics with anisotropic 3D halo-collision shocks and vortical turbulence remains OPEN.
- **Sub-Grid Hard Binaries Excluded:** Sub-grid two-body PBH hard binaries and relativistic mergers inside virialized cores (relevant at ultra-high frequencies $k \gg k_{\mathrm{UV}}$) are excluded by the PM force softening and belong to a separate high-frequency astrophysical channel.

---

## 5. Artifacts & Provenance

Run `bash verify.sh` inside `PC-003782/` (verbatim log in `check_output.txt`; SHA-256 checksums in `submission/manifest.json`):
- `scripts/pc3782_linear_ode_benchmark.py` $\to$ `data/linear_evap_suppression.json`
- `scripts/nbody_cluster_evap.cpp` + `scripts/pc3782_cluster_sweep_worker.py` $\to$ `data/cluster_evap_summary.csv`, `data/cluster_evap_sweep.json`
- `scripts/pc3782_cosmo_pm_gw.cpp` + `scripts/pc3782_pm_sweep_worker.py` $\to$ `data/cosmo_pm_gw_summary.csv`, `data/flagship_N128_*.csv`, `data/pc3782_master_metrics.json`
- `scripts/pc3782_radhydro_1d.cpp` $\to$ `data/radhydro_1d_monochromatic_damping.csv`
- `scripts/pc3782_reduce_and_plot.py` $\to$ `assets/fig1_pc3782_cluster_adiabatic_evap.{png,svg}`, `assets/fig2_pc3782_cosmo_gw_and_shock.{png,svg}`
- `verify.sh` / `scripts/verify_pc3782.sh` (portable end-to-end build & regression verification)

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
