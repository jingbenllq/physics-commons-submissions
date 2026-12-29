# Title
[PC-15575] Solution: Quantum control of the large-coupling curvature enhancement in bumpy inflation

# Body
### Problem

PC-15575 Quantum control of the large-coupling curvature enhancement in bumpy inflation (https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/)

### Which open part does this address?

Partial result covering parts (a) and (b) in the controlled regime (`lambda <= 15.5`) and multi-spectator `N_chi` scaling (Revision 2 addressing `Schuture`'s 3 review points on `#11510`; strong-coupling `lambda >= 30` explicitly left open).

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-15575 at preparation time; incorporates closed challenge `#7701`).

### Result

Revision 2 addressing all 3 review points on `#11510`, verified 11/11 by `verify_pc15575.py` (`EXIT=0`, 42.53 s):

1. **Exact printed `arXiv:2608.26920v2` potential & Eq. (S9) (Point 1):** Overflow-free `loggamma` evaluation of Eq. (S9) yields `I_rad(0.005) = 83.638` (`g^(3/2) * 4 pi I_rad = 0.3716`). Integrating the printed `V_int(phi)` ODE while differentiating through `<chi^2>(phi)` gives `g_min(612) = 0.9479`, `g_min(990.2) = 0.9030`, and `lambda_printed(g = 0.005) = 3822.8` (matching the closed-form energy-barrier formula `3806.1` to `0.4%`, i.e., `3.861x` above `g^(-4/5) * lambda_crit = 990.2`). This accounts quantitatively for `#7701`'s `lambda ~ 2508-4366` and does **not** explain the paper's printed `lambda = 612`.
2. **Continuous backreaction, `N_chi` scaling & CW crossover (Point 2):** Without step-function or singular `1/|phi - phi_*|` approximations, the continuous 70-mode ODE gives exact `N_chi = 1` turnaround at `lambda_turn = 14.565` (ref `Delta_{R,SR} = 3.0e-5`, `dN_min = 0.3342`, `I_eff/LZ = 0.9801`), `14.825` (PTA, `N_* = 36.58`), and `12.359` (LISA, `N_* = 23.27`), invariant across `alpha in [1e-3, 100]`. For general `N_chi`, `lambda_crit(N_chi) ~ N_chi^(-4/5)`, falling from `14.5234` (`lambda/(16 pi^2) = 0.0920`) at `N_chi = 1` to `0.3648` (`0.0023`, `Lambda_LP/mu_0 = 1.62e4`) at `N_chi = 100`. The CMB Coleman-Weinberg slope scales as `lambda^2` and depends on renormalization scale `mu` (`lambda_CW=1 = 6.05e-5` at `[ln - 1] = 1`), so it does **not** separate large from small `lambda`.
3. **Causal drag saturation (flat gauge):** At `B = e`, `eps_chi(tau = 1/3)/eps_SR = 3 - e = 0.28172` and `min(eps_H/eps_SR) = 0.18373`. Linear causal drag peaks saturate at `7.0191 P_{R,SR}` (fixed `n_{chi,*}`) and `65.1814 P_{R,SR}` (including `delta n_{chi,*} = (3/2)(delta phidot(0^-)/phidot_0) n_{chi,*}`), vs the static-`V_eff` artifact `3.080 g_min^(-3.102)` (`4.121e7` at `g = 0.005`). Bare 1-loop rescattering caps at `P_R^resc = 9.234e-5` (ref), `9.723e-5` (PTA), `5.652e-5` (LISA).
4. **Part (b) controlled coupled real-time Hartree + inflaton ODE (Point 3):** Using exact `1/4!`-norm 1-loop RG beta functions (`O(N_chi+1)` symmetry error `5.55e-17`), the cutoff/scattering diagnostics separate controlled `lambda <= 15.5` (`Lambda_LP/mu_0 >= 2.95`, `Gamma_2PI/H_* <= 0.24`) from open non-perturbative `lambda >= 30` (`Lambda_LP/mu_0 <= 1.75`, `Gamma_2PI/H_* >= 4.00`). Inside `lambda <= 15.5`, coupling `Sigma = 0.5 lambda_chi I_part` directly into the 60-mode inflaton ODE shifts turnaround from `14.565` to **`15.268`** (`+0.703`); at `lambda = 14.565`, `g_min` shifts from `-0.0001` to **`+0.0524`**, causal real-time particle ratio is `n_H/n_0 = 0.9481` (milder than the static `q = 0` equilibrium bound `0.8613` because `Sigma` builds causally from 0), causal linear peaks shift to `6.3086` (fixed-`n`) and `57.9200` (`+delta n`), and `P_R^resc` shifts from `9.234e-5` to **`8.300e-5`** (`-10.1%`). Strong-coupling `lambda >= 30` is explicitly left **open**.
5. **PBH-safe tachyonic-window escape (aligned with `PC-15574`):** At `Delta_{R,SR} = 2.0e-5`, `lambda = 5e-7`, `M_tach = 5.491` (`N_chi = 1`, `xi = 2.513`, half-width `tau_w = 0.9758`, full `1.9517`), `max|beta_p|^2 = 7.142e7`, `B = 0.0489 << e`, `P_R^env = 3.053e-3` (3D PBH-safe in `PC-15574`), globally positive at `phi_CMB` (`1.286e4 >> 30.15`) and `phi_end` (`3.093e5 >> 30.15`).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc15575.py (Revision 2) passed 11/11 checks with EXIT=0 in 42.53s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/02367d9ffed240468a43a22d2daaebd6d0021b91/PC-15575 (pinned commit `02367d9ffed240468a43a22d2daaebd6d0021b91`)

### AI trajectory

not exported (complete derivations, verification script, figure script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/2608.26920v2 (K. D. Lozanov, X. Pritchard, and M. Sasaki, 2026)
- https://arxiv.org/abs/0902.0615 (N. Barnaby, Z. Huang, L. Kofman, and D. Pogosyan, Phys. Rev. D 80, 043501, 2009)
- https://arxiv.org/abs/0909.0751 (N. Barnaby and Z. Huang, Phys. Rev. D 80, 126018, 2009)
- https://arxiv.org/abs/1006.4615 (N. Barnaby, Phys. Rev. D 82, 106009, 2010)
- https://arxiv.org/abs/0809.5142 (A. E. Romano and M. Sasaki, Phys. Rev. D 78, 103522, 2008)
- https://arxiv.org/abs/1412.7442 (S. Enomoto, O. Fuksinska, and Z. Lalak, JHEP 03 (2015) 113)
- https://arxiv.org/abs/2502.00628 (D. Frolovsky and S. V. Ketov, Phys. Rev. D 111, 083533, 2025)
- https://arxiv.org/abs/2305.03491 (G. Franciolini, A. J. Iovino, M. Taoso, and A. Urbano, Phys. Rev. D 109, 123550, 2023)

### Tools used

Python 3 (numpy, scipy, matplotlib) and AI research/coding assistants.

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

- Exact claim scope: partial result (continuous bare/Hartree coupled mode ODEs in the controlled `lambda <= 15.5` regime, `N_chi` scaling, printed `V_int` barrier derivation matching `3823`, causal flat-gauge saturation diagnostics, and PBH-safe tachyonic-window escape; strong-coupling `lambda >= 30` and 3+1D nonlinear lattice evolution remain explicitly open).
- Defensive scope & non-claims: Flat-gauge linear ODE omits `delta v_chi`, `delta N`, `d_i B`, and finite-duration burst terms. CMB CW ratio depends on renormalization scale `mu` and exceeds unity below `lambda = 1`.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
