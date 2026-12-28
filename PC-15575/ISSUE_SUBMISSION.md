# Title
[PC-15575] Solution: Continuous backreaction, causal drag saturation, 4!-norm quantum breakdown, and perturbative tachyonic escape in bumpy inflation

# Body
### Problem

PC-15575 Quantum control of the large-coupling curvature enhancement in bumpy inflation (https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/)

### Which open part does this address?

Both parts (a) and (b) of PC-15575 (incorporating post-challenge specification #7701): model-independent inevitability of large coupling and quantum-control assessment of the large-lambda curvature enhancement.

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-15575 at preparation time; incorporates closed challenge #7701 clarifying the target specification).

### Result

Self-consistent resolution of both parts of PC-15575 on the canonical alpha-attractor T-model (M_Pl = 1, A_s = 2.2e-9 at N_CMB = 55), verified 15/15 by verify_pc15575.py (EXIT=0, 34.34 s):

1. **Exact continuous backreaction & arXiv:2608.26920v2 Eqs. (27)-(29) diagnosis:** Without step-function or singular 1/|phi - phi_*| variance approximations, the post-burst velocity ratio obeys g(tau) = 1 - 3 B tau e^{-3 tau} with B = lambda^{5/4}/[3 (2 pi)^{7/2} Delta_{R,SR}^{1/2}] and g_min = 1 - B/e at dN_min = 1/3. Coupled 70-mode ODE integration yields turnaround (g_min = 0) at lambda_turn = 14.565 (ref Delta_{R,SR} = 3.0e-5, dN_min = 0.3342, I_eff/LZ = 0.9801), 14.825 (PTA, N_* = 36.58), and 12.359 (LISA, N_* = 23.27). In arXiv:2608.26920v2 Eqs. (28)-(29), rewriting a(t)^{-3} via the slowed clock t - t_* ~ (phi_* - phi)/(g |phidot_{*,-}|) compresses the field-space support by g^1, giving B_comp = g B_true and inflating the required coupling by g^{-4/5} = 69.3145x at g = 5e-3 (lambda_crit = 14.285 -> 990.2).
2. **Part (a) - Large-lambda inevitability, CMB loop obstruction, and causal saturation:** Across five decades in alpha in [1e-3, 100], lambda_crit is invariant: [14.512, 14.536] (PTA) and [12.112, 12.168] (LISA). Every point violates CMB slow-roll flatness by V_CW'(phi_CMB)/|V'(phi_CMB)| in [4.597e10, 5.774e10] (PTA) and [2.317e11, 3.772e11] (LISA) at [ln(m_chi^2/mu^2) - 1] = 1. In spatially flat gauge, the spectator fluid keeps eps_chi(tau=1/3)/eps_SR = 3 - e = 0.28172 (exact) and min(eps_H/eps_SR) = 0.18373; linear causal drag perturbations saturate at 7.0191 P_{R,SR} (fixed n_{chi,*}) and 65.1814 P_{R,SR} (including delta n_{chi,*} = (3/2)(delta phidot(0^-)/phidot_0) n_{chi,*}), vs the static-V_eff artifact 3.080 g_min^{-3.102} (4.121e7 at g = 0.005). Bare 1-loop rescattering at exact turnaround caps at P_R^resc = 9.234e-5 (ref), 9.723e-5 (PTA), and 5.652e-5 (LISA), two orders of magnitude below 1e-2.
3. **Part (b) - Beyond-mean-field breakdown in consistent 1/4! normalization:** (i) Exact 1-loop RG beta functions (passing O(N_chi+1) symmetry check to 5.55e-17) give Landau pole Lambda_LP/mu_0 = 3.0742 (lambda = 14.94), 1.1827 (100), 1.0278 (612), and 1.0067 (2500); (ii) consistent 4!-norm algebraic Hartree gap (no ad hoc +1.0 regulator) suppresses particle production to e^{-pi y} = 0.8560 (14.94), 0.2558 (100), 0.02562 (612), and 0.00294 (2500), corroborated by unitary SU(1,1) real-time Hartree (n_H/n_0 = 0.9545 at 14.94, 0.8702 at 30, Wronskian error <= 6.1e-15, breaking into Sigma_max = 1.026 at 100); (iii) 4!-norm 2PI sunset rate gives Gamma_2PI/H_* = 0.207 (14.94), 3.997 (30), 666.7 (100), and 1.471e6 (612).
4. **Constructive perturbative escape (bridge to PC-15574):** A localized tachyonic window m_chi^2 = lambda(phi-phi_*)^2 - mu_chi^2 at LISA-band Delta_{R,SR} = 2.0e-5 (lambda = 5e-7, M_tach = 5.60, xi = 2.613, half-width tau_w = 0.9952, full duration 1.9904) achieves max|beta_p|^2 = 1.412e8, B = 0.0928 << e, CMB CW ratio 6.358e-4, global stability at phi_CMB (1.286e4 >> 31.36) and phi_end (3.093e5 >> 31.36), and P_R^env = 1.148e-2.

### Claim

full quantitative resolution of parts (a) and (b) via continuous mode ODEs, causal saturation diagnostics, exact 4!-norm RG/Hartree/2PI breakdown, and a perturbative tachyonic-window completion (no 3+1D nonlinear lattice simulation of the bare strongly coupled regime)

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc15575.py passed 15/15 checks with EXIT=0 in 34.34s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/273d107c415241735af671b3e03382cfaa93439c/PC-15575 (pinned commit `273d107c415241735af671b3e03382cfaa93439c`)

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

- Defensive scope & non-claims: Does not include a 3+1D nonlinear lattice simulation of the bare strongly coupled burst. The spatially flat gauge causal perturbation analysis omits spectator peculiar velocity delta v_chi, metric lapse/shift (delta N, d_i B), and finite-duration relativistic burst corrections. The tachyonic window is a modified UV-controlled completion at LISA-band Delta_{R,SR} = 2.0e-5.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
