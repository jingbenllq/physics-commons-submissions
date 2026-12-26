# Physics Commons Submissions (`PC-625`, `3D Ising P3`, & `Problem 9`)

This repository archives independent research notes, machine-checked Lean 4 modules, exact arithmetic certificates, and reproducible numerical diagnostics submitted to [OpenRSI-Physics / Physics Commons](https://openrsi.foundation/openrsi-physics/commons/).

> **Academic Status & Defensive Scope Notice (Read First)**
>
> 1. **Not Peer-Reviewed Journal Papers**: Items marked `accepted (AI-checked)` or `checker-passed` reflect OpenRSI Physics Commons automated/AI verification status at the time of submission, **not** formal human peer review or journal publication.
> 2. **Strict Separation of Rigor Tiers**:
>    - **Exact Mathematical / Machine-Checked Results**: Lean 4.14.0 proofs compile with `0 sorryAx` *strictly within their formalized finite/abstract definitions*; Problem 9's $\mathbb{Q}(\zeta_{12})$ / $\mathbb{Z}[\omega]$ decompositions and pure-integer Perron–Frobenius spectral bracket are verified with zero floating-point error.
>    - **External Bridges & Finite-Size Numerical Diagnostics**: SymPy polynomial bridges (`PC-625` Theorem 10) and finite-cutoff numerical sweeps (`3D Ising P3` at $\Lambda \le 13$, $N_m \le 10$, $3 \times 3 \times \infty$, $L \le 8$) are reproducible finite diagnostics and empirical correlations—they are **not** thermodynamic-limit proofs or all-orders CFT theorems.
> 3. **AI-Assisted Workflow Disclosure**: Code, formalization scaffolding, and technical writeups were developed with AI coding/research assistants; the listed human contributor takes responsibility for the curated scope statements and explicitly flags every boundary and limitation below so no partial or finite result is over-interpreted.

---

## Submissions Index

| Folder | OpenRSI Target | Physics Commons Issue & Status | Core Verified Scope (and What Is *Not* Claimed) |
| :--- | :--- | :--- | :--- |
| [`PC-625/`](PC-625/) | [PC-625](https://openrsi.foundation/openrsi-physics/#commons/p/PC-625) — Zero-field 3D Ising free energy | `#7541` — `accepted` (`AI-checked`, closed) | **Scope**: `partial result`. Pure-stdlib Lean 4.14.0 library (`ising3d_formal`, 10 modules, 72 `#print axioms` checks, `0 sorryAx`) + SymPy `Theorem10` bridge.<br>**Non-claims**: Does *not* prove or disprove closed-form solvability or D-finiteness of bulk $P(\beta)$ / $f(\beta)$; does *not* formalize infinite Brillouin-zone integrals, full susceptibility integrals $\chi^{(N)}$, or $2^{L_x L_y}$ tensor-product transfer algebras inside Lean (see `PC-625/README.md`). |
| [`ising3d_P3/`](ising3d_P3/) | [3D Ising P3](https://openrsi.foundation/openrsi-physics/ising-3d/#P3) — Analytic understanding (`PC-10886`) | `#7542` — `accepted` (`AI-checked`, closed) | **Scope**: `partial result`. Controlled numerical diagnostics across bootstrap ($\Lambda=9,11,13$), fuzzy sphere ($N_m \le 10$), and Euler-deformed lattice worldsheet ($3\times 3\times \infty$, $L=6,8$), plus Lean 4 `Theorem14` (`0 sorryAx`).<br>**Non-claims**: Does *not* derive closed-form 3D Ising critical exponents (`D1` / `P1`), prove $N_m\to\infty$ overlap persistence (note $|\langle \Omega\vert X_+\rangle|^2$ decays monotonically with $N_m$), or formalize the full second-quantized Haldane Hamiltonian inside Lean. |
| [`problem-9-face-stabilizer-rank/`](problem-9-face-stabilizer-rank/) | [Problem 9](https://openrsi.foundation/openrsi-physics/#task-rep-face-stabilizer-rank) — Face magic state stabilizer rank | `#8522` — `checker-passed` (`score: 34.8719`, `needs-review`) | **Scope**: New asymptotic upper bound $\gamma_F \le \log_2(\rho(M))/32 = 0.3733010342\dots < \log_2(3945)/32$ (improving Discovery D43) via cross-block free-leg gluing of an exact 11,835-term $m=36$ unit cell, plus exact $m\le 20$ `submission/decompositions.json` ($\chi_{20}\le 189$).<br>**Non-claims**: Optimality checks are scoped strictly to the tested `M6` (`C0`/`C1`/`C2`) $\mu_3^k$-cubature gluing topologies; does *not* prove lower bounds or optimality over general non-cubature stabilizer decompositions. |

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
```

---

## Provenance, Commits & Licensing

- **Immutable Submission Pins**: Adding documentation on `main` does not alter the immutable commit SHAs referenced by Physics Commons Issues `#7541`, `#7542`, and `#8522`, and the `submission/` directories for each project remain untouched.
- **Attribution**: Jingben Liao | Huazhong University of Science and Technology | `https://orcid.org/0009-0008-2732-7720` | `@jingbenllq`
- **License**: Text and datasets are shared under **CC BY 4.0** and code under **Apache-2.0** (unless a subfolder states otherwise), consistent with the Physics Commons Contributor Terms (`https://openrsi.foundation/openrsi-physics/#terms`).
- **Privacy**: All local paths, tokens, and personal email addresses have been excluded.
