# Title
[PC-15575] Solution: Quantum control of the large-coupling curvature enhancement in bumpy inflation

# Body
### Problem

PC-15575 Quantum control of the large-coupling curvature enhancement in bumpy inflation (https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/)

### Which open part does this address?

Partial result addressing part (a) (continuous bare backreaction, printed `V_int` barrier, multi-spectator `N_chi` scaling, causal flat-gauge saturation) plus an isolated spectator self-interaction Hartree study and a modified tachyonic-window completion (Revision 3 addressing `Schuture`'s Revision-2 review on `#11510`). **Part (b) is explicitly left OPEN** (we withdraw describing `lambda <= 15.5` as a controlled regime because 1-loop inflaton Coleman-Weinberg / induced quartic corrections are uncontrolled across the bump and at CMB).

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-15575 at preparation time; incorporates closed challenge `#7701`).

### Result

Revision 3 addressing `Schuture`'s Revision-2 review on `#11510`, verified 11/11 by `verify_pc15575.py` (`EXIT=0`, 61.69 s):

1. **Exact printed `arXiv:2608.26920v2` potential & Eq. (S9):** Overflow-free `loggamma` evaluation of Eq. (S9) yields `I_rad(0.005) = 83.638` (`g^(3/2) * 4 pi I_rad = 0.3716`). Integrating the printed `V_int(phi)` ODE while differentiating through `<chi^2>(phi)` gives `g_min(612) = 0.9479`, `g_min(990.2) = 0.9030`, and `lambda_printed(g = 0.005) = 3822.8` (matching the closed-form energy-barrier formula `3806.1` to `0.4%`, i.e., `3.861x` above `g^(-4/5) * lambda_crit = 990.2`). This accounts quantitatively for `#7701`'s `lambda ~ 2508-4366` and does **not** explain the paper's printed `lambda = 612`.
2. **UV-converged continuous backreaction, `N_chi` scaling & CW diagnostics:** Without step-function or singular `1/|phi - phi_*|` approximations (and with exact de Sitter redshifted initial mode frequencies `a0 = exp(s0/kappa_H)` and exact `2*q*qpp` adiabatic subtraction, verified UV-cutoff independent to `|dg_min| = 3.0e-5` between `q_max = 4.2` and `6.0`), the continuous 70-mode ODE gives exact `N_chi = 1` turnaround at `lambda_turn = 14.664` (ref `Delta_{R,SR} = 3.0e-5`, `dN_min = 0.3337`, `x_min = 0.09369`, `I_eff/LZ = 0.9690`), `14.919` (PTA, `N_* = 36.58`), and `12.411` (LISA, `N_* = 23.27`), invariant across `alpha in [1e-3, 100]`. For general `N_chi`, `lambda_crit(N_chi) ~ N_chi^(-4/5)` falls from `14.5234` at `N_chi = 1` to `0.3648` (`Lambda_LP/mu_0 = 1.62e4`) at `N_chi = 100`, yet the 1-loop inflaton CW slope ratio at the velocity minimum still remains `R_CW(x_min) = 602.8 >> 1` even at `N_chi = 100` (and CMB `lambda_CW=1 = 6.05e-5` at `N_chi = 1`).
3. **Causal drag saturation (flat gauge):** At `B = e`, `eps_chi(tau = 1/3)/eps_SR = 3 - e = 0.28172` and `min(eps_H/eps_SR) = 0.18373`. Linear causal drag peaks saturate at `7.0191 P_{R,SR}` (fixed `n_{chi,*}`) and `65.1814 P_{R,SR}` (including `delta n_{chi,*} = (3/2)(delta phidot(0^-)/phidot_0) n_{chi,*}`), vs the static-`V_eff` artifact `3.080 g_min^(-3.102)` (`4.121e7` at `g = 0.005`). Bare 1-loop rescattering caps at `P_R^resc = 9.344e-5` (ref), `9.832e-5` (PTA), `5.693e-5` (LISA).
4. **Part (b) explicitly OPEN; withdrawal of "controlled regime" for `lambda <= 15.5`; isolated spectator-Hartree effect:** Using exact `1/4!`-norm 1-loop RG beta functions (`O(N_chi+1)` symmetry error `5.55e-17`), the spectator-sector Landau pole (`Lambda_LP/mu_0 >= 2.95`) and 2PI sunset rate (`Gamma_2PI/H_* <= 0.24`) remain perturbative for `lambda <= 15.5` (breaking down for `lambda >= 30`), **but these checks do not test radiative stability of the inflaton potential**. With one unit of logarithm, the 1-loop inflaton CW slope ratio `R_CW(x_min) = N_chi lambda^2 x_min^3 / (192 pi^4 Delta_{R,SR}^2)` at the velocity minimum (`x_min = 0.09369`) is already **`1.050e4`** at bare turnaround `lambda = 14.664` (`1.98e3` to `3.62e4` across `lambda in [1, 15.5]`, bump crossover `lambda_CW_bump = 0.1431`, induced inflaton quartic `lambda_phi^RG = 16.340` giving slope ratio `2 R_CW = 2.101e4`), and on `alpha = 1/6` (PTA) `dphi_CMB/dphi_min = 159.15` shifts the log by `Delta ln(m_chi^2) = 10.14` (`2.20` across `[x_min, 3 x_min]`), so no single local renormalization condition cancels the non-polynomial `(phi - phi_*)^4 ln(phi - phi_*)^2` running simultaneously across the bump and at CMB. We therefore **withdraw calling `lambda <= 15.5` a controlled regime and explicitly leave part (b) OPEN**. Our UV-converged coupled real-time Hartree + inflaton 70-mode ODE is presented **strictly as the isolated effect of the spectator self-interaction `(1/4!) lambda_chi chi^4`** with the tree inflaton potential held fixed: turnaround shifts `14.664 -> 15.390` (`+0.726`), `g_min(14.664)` shifts `0.0000 -> +0.0517`, `n_H/n_0 = 0.9479` (milder than static `q = 0` bound `0.8599`), linear peaks shift to `6.3178` / `58.0144`, and `P_R^resc` shifts `9.344e-5 -> 8.397e-5` (`-10.1%`).
5. **Retuned PBH-safe tachyonic-window escape (aligned with `PC-15574` Rev 3):** Evaluated directly from the de Sitter mode functions (keeping phases; no Barnaby `F_IR` shortcut) at `Delta_{R,SR} = 2.0e-5`, `lambda = 5e-7`, `M_tach = 5.842` (`N_chi = 1`, `xi = 2.844`, `tau_w = 1.0382`, full `2.0764`): `max|beta_p|^2 = 6.619e8`, self-consistent coupled backreaction `g_min = 0.9829`, exact 1-loop `P_R_pk = 2.9191e-4` (withdrawn Rev-2 `M_tach = 5.491` gives `6.0813e-6`), radiatively controlled both across the bump (`R_CW_bump = 3.74e-8`) and at CMB (`R_CW_CMB = 6.36e-4`; `5.09e-3` at `N_chi = 8`) with negligible spectator Hartree gap (`Sigma_H/M_tach^2 = 3.58e-11`), and globally positive at `phi_CMB` (`1.286e4 >> 34.13`) and `phi_end` (`3.093e5 >> 34.13`).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc15575.py (Revision 3) passed 11/11 checks with EXIT=0 in 61.69s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/d927e9b29fdad9ffe4e4f5aa2f2983676cafee60/PC-15575 (pinned commit `d927e9b29fdad9ffe4e4f5aa2f2983676cafee60`)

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

- Exact claim scope: partial result — UV-converged continuous bare coupled mode ODE, printed `V_int` barrier derivation (`3823`), `N_chi` scaling, causal flat-gauge saturation diagnostics, isolated spectator self-interaction Hartree ODE (tree `V(phi)` fixed), and retuned CW-controlled tachyonic-window escape (`M_tach = 5.795-5.842`, aligned with `PC-15574` Rev 3). **Part (b) is explicitly OPEN** (we withdraw describing `lambda <= 15.5` as controlled because `R_CW(x_min) = 1.05e4 >> 1` at turnaround, induced quartic slope is `2.10e4`, and `Delta ln(m_chi^2) = 10.14` to CMB; strong-coupling `lambda >= 30` and 3+1D nonlinear lattice evolution also remain open).
- Defensive scope & non-claims: Flat-gauge linear ODE omits `delta v_chi`, `delta N`, `d_i B`, and finite-duration burst terms. Spectator RG/2PI checks do not test inflaton CW radiative stability.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
