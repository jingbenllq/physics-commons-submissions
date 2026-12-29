# Physics Commons Submissions (`PC-625`, `3D Ising P3`, `Problem 9`, `PC-2368`, `PC-12935`, `PC-13407`, `PC-13567`, `PC-14060`, `PC-5327`, `PC-15575`, & `PC-15574`)

This repository archives independent research notes, machine-checked Lean 4 modules, exact arithmetic certificates, and reproducible numerical diagnostics submitted to [OpenRSI-Physics / Physics Commons](https://openrsi.foundation/openrsi-physics/commons/).

> **Academic Status & Defensive Scope Notice (Read First)**
>
> 1. **Not Peer-Reviewed Journal Papers**: Items marked `accepted (AI-checked)` or `checker-passed` reflect OpenRSI Physics Commons automated/AI verification status at the time of submission, **not** formal human peer review or journal publication.
> 2. **Strict Separation of Rigor Tiers**:
>    - **Exact Mathematical / Machine-Checked Results**: Lean 4.14.0 proofs compile with `0 sorryAx` *strictly within their formalized finite/abstract definitions*; Problem 9's $\mathbb{Q}(\zeta_{12})$ / $\mathbb{Z}[\omega]$ decompositions and pure-integer Perron–Frobenius spectral bracket are verified with zero floating-point error; `PC-12935` checks all Lagrangian classifications and discharging inequalities in exact `fractions.Fraction` arithmetic; `PC-13567` verifies $q$-series, $\mathfrak{n}(\mathcal{A}(4))=3$, MLDEs, and $\tau^{14}$ index projections in exact rational arithmetic.
>    - **Analytic Arguments, External Bridges & Finite-Size Numerical Diagnostics**: SymPy polynomial bridges (`PC-625` Theorem 10), finite-cutoff numerical sweeps (`3D Ising P3` at $\Lambda \le 13$, $N_m \le 10$, $3 \times 3 \times \infty$, $L \le 8$), 50-digit contour/wall-layer checks (`PC-2368`), leading-$1/N$ $O(N)$ benchmarks (`PC-13407`, 30–46 digit `mpmath`), 50/80-digit OPE benchmarks (`PC-14060`), and Python certified LP bounds (`PC-5327`, non-Lean `k_max <= 14`) are reproducible checks of their stated models and finite domains—they are **not** thermodynamic-limit proofs, finite-$N$ multi-particle QCD solutions, or all-orders CFT theorems.
> 3. **AI-Assisted Workflow Disclosure**: Code, formalization scaffolding, and technical writeups were developed with AI coding/research assistants; the listed human contributor takes responsibility for the curated scope statements and explicitly flags every boundary and limitation below so no partial or finite result is over-interpreted.

---

## Submissions Index

| Folder | OpenRSI Target | Physics Commons Issue & Status | Core Verified Scope (and What Is *Not* Claimed) |
| :--- | :--- | :--- | :--- |
| [`PC-625/`](PC-625/) | [PC-625](https://openrsi.foundation/openrsi-physics/#commons/p/PC-625) — Zero-field 3D Ising free energy | `#7541` — `accepted` (`AI-checked`, closed) | **Scope**: `partial result`. Pure-stdlib Lean 4.14.0 library (`ising3d_formal`, 10 modules, 72 `#print axioms` checks, `0 sorryAx`) + SymPy `Theorem10` bridge.<br>**Non-claims**: Does *not* prove or disprove closed-form solvability or D-finiteness of bulk $P(\beta)$ / $f(\beta)$; does *not* formalize infinite Brillouin-zone integrals, full susceptibility integrals $\chi^{(N)}$, or $2^{L_x L_y}$ tensor-product transfer algebras inside Lean (see `PC-625/README.md`). |
| [`ising3d_P3/`](ising3d_P3/) | [3D Ising P3](https://openrsi.foundation/openrsi-physics/ising-3d/#P3) — Analytic understanding (`PC-10886`) | `#7542` — `accepted` (`AI-checked`, closed) | **Scope**: `partial result`. Controlled numerical diagnostics across bootstrap ($\Lambda=9,11,13$), fuzzy sphere ($N_m \le 10$), and Euler-deformed lattice worldsheet ($3\times 3\times \infty$, $L=6,8$), plus Lean 4 `Theorem14` (`0 sorryAx`).<br>**Non-claims**: Does *not* derive closed-form 3D Ising critical exponents (`D1` / `P1`), prove $N_m\to\infty$ overlap persistence (note $\vert\langle \Omega\vert X_+\rangle\vert^2$ decays monotonically with $N_m$), or formalize the full second-quantized Haldane Hamiltonian inside Lean. |
| [`problem-9-face-stabilizer-rank/`](problem-9-face-stabilizer-rank/) | [Problem 9](https://openrsi.foundation/openrsi-physics/#task-rep-face-stabilizer-rank) — Face magic state stabilizer rank | `#8522` — `checker-passed` (`score: 34.8719`, `needs-review`) | **Scope**: New asymptotic upper bound $\gamma_F \le \log_2(\rho(M))/32 = 0.3733010342\dots < \log_2(3945)/32$ (improving Discovery D43) via cross-block free-leg gluing of an exact 11,835-term $m=36$ unit cell, plus exact $m\le 20$ `submission/decompositions.json` ($\chi_{20}\le 189$).<br>**Non-claims**: Optimality checks are scoped strictly to the tested `M6` (`C0`/`C1`/`C2`) $\mu_3^k$-cubature gluing topologies; does *not* prove lower bounds or optimality over general non-cubature stabilizer decompositions. |
| [`PC-2368/`](PC-2368/) | [PC-2368](https://openrsi.foundation/openrsi-physics/commons/p/PC-002368/) — Half-space fixed-$w_\parallel$ CSDR | `#10329` — **`accepted` (`AI-checked`, grade `C`, closed)**; Revision 3 prepared for grade upgrade | **Scope**: Kernel-scoped Obstruction Theorems for fixed-$w_\parallel$ 2SDR: full Borel-measure obstruction for canonical `Dong:2025dpy` kernel $1/(s_\parallel-c)^3$ ($s_0=c$ only); Theorem 2 identical-scalar symmetry explicit; eq. (5.40) kernel $-1/(s_h^2 u_h)$ obstructed for all factorized/equal-mode signed Borel measures (Thm 6.1, Titchmarsh–Grönwall), all finite discrete / DD-strip non-factorized signed Borel measures (Thm 6.2, Hermite–Vandermonde), all nonnegative & zero-mean signed measures, $t\leftrightarrow u$-symmetrized variant, and interior 3D adjoint PDE modes (Sec. 6.4) (`verify_pc2368.py`, `EXIT=0`, `22.8s`).<br>**Non-claims**: Does *not* cover $s_0 \neq c$ signed measures, continuous-3D non-factorized signed measures with $W_0\neq 0$ for $-1/(s_h^2 u_h)$ (boundary-touching $\varphi\vert_{c=0}\neq 0$ adjoint modes or outside $\overline{\operatorname{Im}(\mathcal{L}^\dagger)}$), or Dong (2026, v2)'s compact $t_\parallel$-channel $R$-curve moment functionals. |
| [`PC-12935/`](PC-12935/) | [PC-12935](https://openrsi.foundation/openrsi-physics/commons/p/PC-012935/) — 4d $\mathcal{N}=2$ SCFT higher-spin decay bound | `#10331` — **`accepted` (`AI-checked`, closed)** | **Scope**: Exact `fractions.Fraction` proof that $\inf \alpha = \sqrt{13/27}$ is sharp for all irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs ($c > 20/3$, 6 finite-$c$ exceptions enumerated) and all untwisted regular-punctured ADE Class $\mathcal{S}$ theories, plus an audit of 17 known non-Lagrangian blocks (`verify_pc12935.py`, `EXIT=0`, `1.39s`).<br>**Non-claims**: Does *not* prove $\alpha \ge \sqrt{13/27}$ purely from abstract 4d bootstrap / 2d VOA axioms for arbitrary hypothetical non-Lagrangian SCFTs (abstract axioms currently yield only $1/\sqrt{3}$). |
| [`PC-13407/`](PC-13407/) | [PC-13407](https://openrsi.foundation/openrsi-physics/commons/p/PC-013407/) — Double-soft dilaton at an unstable pole | `#10334` — **`accepted` (`AI-checked`, closed)** | **Scope**: Rigorous Sheet-II pole-residue single-/double-soft dilatation Ward identities ($\Theta_D^{\text{II}}(0) = 2s_D$, limit-order commutativity inside $\vert t\vert < \min(4m_\pi^2, \vert t_{\text{anom}}(s_D)\vert)$), exact off-shell DET non-pole remainder $-q\cdot R_{\text{rem}}/F_D$, and refutation of $\Delta_{\mathcal{O}} = d-2$, verified to 35–50 digits in a revised $d=3$ two-sector BMB flat-direction model (exact $M_D=0$ at $g_p=\delta=0$) and $d=4$ LSM (`verify_pc13407.py`, `EXIT=0`, `8.84s`).<br>**Non-claims**: Leading $1/N$ only (no finite-$N$ inelastic-cut numerics); in $d=3$, $p\in\{0.5,1.5,2.5\}$ are fractional powers while $p=1,2$ are strictly local polynomials; $d=4$ LSM carries a trace anomaly $\beta(\lambda)$ and Landau pole $\Lambda_L$. |
| [`PC-13567/`](PC-13567/) | [PC-13567](https://openrsi.foundation/openrsi-physics/commons/p/PC-013567/) — Frozen rank-1 $\mathrm{IV}^*_{Q=1}$ $\mathcal{N}=2$ SCFT & VOA | Prepared (ready to submit; `partial result`, `Expert review`) | **Scope**: Exact $\mathcal{N}=1$ $SU(2)_{\text{diag}}$-gauged index of Jiang's S-fold proposal (`arXiv:2610.09504`) through $\tau^{14}$ matching $\chi_{\mathcal{A}(4)}(q)$ through $q^4$ (excluding $\mathcal{W}(4)$, Virasoro, $\mathcal{W}(2,7)$, alternating character), algebraic proof $\mathfrak{n}(\mathcal{A}(4))=3$, and explicit 3rd-order $\Gamma^0(2)$ & 9th-order $SL(2,\mathbb{Z})$ MLDEs verified to $q^{35}$ (`verify_pc13567.py`, `EXIT=0`, `1.38s`).<br>**Non-claims**: IR existence remains conditional on no accidental IR symmetries along the RG flow (with emergent $SU(2)_H$ gauging); Schur match verified through $q^4$, not all orders; uniqueness against a separate $\mathcal{W}(4)$ SCFT remains open. |
| [`PC-14060/`](PC-14060/) | [PC-14060](https://openrsi.foundation/openrsi-physics/commons/p/PC-014060/) — Broken-vacuum scalar OPE convergence | Prepared (ready to submit; `partial result`, `Expert review`) | **Scope**: Exact radial-quantization Hilbert-space reduction (Thm 1), axiomatic No-Go Lemma with 3 reflection-positive counterexamples (Thm 2), and exact planar ($N=\infty, C_T=\infty$) probe D3-brane Witten diagram refutation ($R_a = 2z_0 < \infty$) vs. finite-$N$ 1/2-BPS entirety (Thm 3) (`verify_pc14060.py`, `EXIT=0`, `4.29s`).<br>**Non-claims**: Does *not* prove or refute non-perturbative all-distance convergence for the full non-BPS spectrum at finite $C_T$ and fixed nonzero coupling. |
| [`PC-5327/`](PC-5327/) | [PC-5327](https://openrsi.foundation/openrsi-physics/commons/p/PC-005327/) — Extremal scalar spin-2 coupling amplitudes | Prepared (ready to submit; non-Lean `partial result`) | **Scope**: Five structural/obstruction theorems (Theorems A–E: finite-mass no-go, universal $J=2$ null identities, exact $\mu_c\to\infty$ Bessel-$K_0$ Stieltjes measure, closed-form $B_5(\mu_c)$ with $J=2$ daughter exclusion, discontinuous deformed-string deficits) and certified primal-dual LP bounds (`k_max <= 14`) (`verify_pc5327.py`, 81/81, `EXIT=0`, `30.10s`).<br>**Non-claims**: Does *not* construct the interior $\mu_c > 1$ closed-form maximizer and includes *no* Lean 4 formal proof (does not target PC-5327's official `Lean checker`). |
| [`PC-15575/`](PC-15575/) | [PC-15575](https://openrsi.foundation/openrsi-physics/commons/p/PC-015575/) — Quantum control of bumpy inflation | `#11510` — `partial result` (Rev 2 ready for `/recheck`) | **Scope**: Exact Eq. (S9) + printed $V_{\mathrm{int}}(\phi)$ ODE ($g(612)=0.948$, $\lambda(0.005)=3823$ vs barrier $3806$); $N_\chi$ scaling ($\lambda_{\mathrm{crit}}\propto N_\chi^{-4/5}=0.365$ at $N_\chi=100$); CMB CW crossover ($\lambda_{\mathrm{CW}=1}=6.05\times 10^{-5}$); continuous 70-mode bare ODE & causal saturation ($7.02$ / $65.18$); controlled ($\lambda\le 15.5$) coupled real-time Hartree ODE ($\lambda_{\mathrm{turn}}^H=15.268$, $-10.1\%$ $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}$); PBH-safe tachyonic benchmark (`verify_pc15575.py`, 11/11, `EXIT=0`, `42.53s`).<br>**Non-claims**: Strong-coupling $\lambda\ge 30$ and 3+1D nonlinear lattice evolution explicitly open; flat-gauge linear ODE omits $\delta\mathbf{v}_\chi, \delta N, \partial_i B$; CW does not separate large from small $\lambda$. |
| [`PC-15574/`](PC-15574/) | [PC-15574](https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/) — SIGW spectrum from a single burst | `#11518` — `partial result` (Rev 2 ready for `/recheck`) | **Scope**: Bare Gaussian-template RD SIGW estimate (PTA $1.02\times 10^{-13}$, LISA $2.21\times 10^{-14}$; linear ceiling conditional on `#11510`); non-Gaussian 1-loop box study of PBH-safe tachyonic-window $O(N_\chi)$ model ($M_{\mathrm{tach}}=5.491$, `<=0.001%` 3D-vs-KT, $+14.81\sigma$ dS non-planar revival); 4 explicitly realized PBH-safe LISA benchmarks ($f_{\mathrm{PBH}}=0.82\text{--}0.96$, SNR $21.3\text{--}415.1$) + $\mathcal{C}_c=0.40$ realized check ($N_\chi=4$, SNR $45.9$); separate general upper limits (`verify_pc15574.py`, 10/10, `EXIT=0`, `52.37s`).<br>**Non-claims**: No non-Gaussian/nonlinear evolution of bare burst (old `~2x` box claim dropped); withdrawn `M_tach=5.60` overproduces PBHs (`1.83e6`); spherical threshold compaction rather than 3D NR peak theory. |

---

## Quick Reproduction

```bash
# 1. PC-625: Lean 4.14.0 proofs (requires Lean v4.14.0) & Theorem 10 SymPy bridge
cd PC-625/submission && lake build
python3 scripts/verify_theorem10_galois.py

# 2. 3D Ising P3: Standalone Lean 4.14.0 proofs & figure regeneration
cd ising3d_P3/submission/lean4 && lake build
cd .. && python3 scripts/plot_exp12_target_a.py

# 3. Problem 9: Deterministic exact Q(zeta_12) / Z[omega] & official submission JSON checks
cd problem-9-face-stabilizer-rank
python3 verify_problem9.py
python3 verify_submission_json.py --build

# 4. PC-2368, PC-12935, PC-13407: Independent Python verification suites
cd PC-2368 && python3 -u verify_pc2368.py
cd PC-12935 && python3 -u verify_pc12935.py
cd PC-13407 && python3 -u verify_pc13407.py

# 5. PC-13567, PC-14060, PC-5327: Independent Python verification suites
cd PC-13567 && python3 -u verify_pc13567.py
cd PC-14060 && python3 -u verify_pc14060.py
cd PC-5327 && python3 -u verify_pc5327.py
# 6. PC-15575, PC-15574: Cosmology verification suites
cd PC-15575 && python3 -u verify_pc15575.py
cd PC-15574 && python3 -u verify_pc15574.py
```

---

## Provenance, Commits & Licensing

- **Immutable Submission Pins**: Adding documentation on `main` does not alter the immutable commit SHAs referenced by Physics Commons Issues `#7541`, `#7542`, and `#8522`, and the `submission/` directories for each project remain untouched.
- **Attribution**: Jingben Liao | Huazhong University of Science and Technology | `https://orcid.org/0009-0008-2732-7720` | `@jingbenllq`
- **License**: Text and datasets are shared under **CC BY 4.0** and code under **Apache-2.0** (unless a subfolder states otherwise), consistent with the Physics Commons Contributor Terms (`https://openrsi.foundation/openrsi-physics/#terms`).
- **Privacy**: All local paths, tokens, and personal email addresses have been excluded.
