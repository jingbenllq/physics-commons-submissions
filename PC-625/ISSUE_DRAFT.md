# Title
[PC-625] Solution: Unconditional 4-route Lean 4.14.0 lattice no-go obstruction library and strict dimensionless pressure bounds (partial result)

# Body
Problem: PC-625 Exact zero-field free energy of the simple-cubic Ising ferromagnet (https://openrsi.foundation/openrsi-physics/#commons/p/PC-625)

Result: We formalize an unconditional, pure-stdlib Lean 4.14.0 zero-axiom library (`ising3d_formal`, 10 modules, 72 `#print axioms` checks, 0 `sorryAx`) establishing: (1) an exact $\mathbb{Q}(\zeta_8)$ $6\times 6$ complex Pfaffian `G*` yielding a strict all-temperature lower bound on the dimensionless pressure $P(\beta) = -\beta f(\beta) = \frac{1}{N}\ln Z(\beta)$ (equivalently, an upper bound on the physical free energy per spin $f(\beta)$) closing 100% of the $v^6$ topological defect ($a_6=22$, and $a_8=135/2+48\sqrt{2}$); (2) an explicit 12-loop integer Smith Normal Form witness unconditionally ruling out Abelian ($\mathbb{C}^*, U(1)$) and odd-dimensional $GL(2k+1,\mathbb{F})$ local Kac–Ward loop determinants at loop length $\le 8$; (3) exact Dedekind mod-$p$ polynomial certificates for the $2\times 3$ ($u=2/3$, scaled by $3^{16}$, degree 8) and $3\times 3$ ($u=2/3$, scaled by $3^{21}$, degree 13) transfer-matrix characteristic polynomials (bridged bit-for-bit from the exact integer transfer matrices in `submission/scripts/verify_theorem10_galois.py`, giving $\mathrm{Gal}\cong S_8$ and $S_{13}$ under Dedekind's theorem), alongside single-site $(5,3)$ generalized Dolan–Grady identities and an unconditional non-degenerate 2-spin IRF tetrahedron obstruction identity; and (4) exact 2-form Makeenko–Migdal / cube Bianchi / Wegner self-dual line identities, arithmetic Nickel pinch exponent/gap/Mehta-positivity theorems, exhaustive 256-state cube local Euler invariants, and 2-spin / abstract magnon-hop conservation (`Theorem14`).

Which open part does this address?: Partial structural characterization and obstruction proofs toward PC-625 (specifically ruling out local Abelian/odd-GL Kac–Ward Pfaffians, radical transfer-matrix eigenvalues at minimal cylinders via our verified polynomial certificates, 2-spin IRF tetrahedron integrability, and higher-order Nickel pinch exponent cancellations, while supplying exact lattice pressure bounds and duality invariants; does not settle existence or non-existence of an all-temperature non-elementary closed form or D-finiteness for bulk $P(\beta)$ or $f(\beta)$).

Earlier submissions this builds on: None (0 accepted solutions on PC-625 at preparation time).

Claim: partial result

Checker verdict: Local `lake build` on Lean 4.14.0 (pure stdlib) passed with exit code 0 and 72 `#print axioms` checks free of `sorryAx` and custom axioms (with 1 harmless unused-variable linter warning `hq` at `Theorem14_CFTFuzzyEulerInvariants.lean:607`), and `submission/scripts/verify_theorem10_galois.py` (SymPy exact $\mathbb{Z}[x]$ arithmetic) matched all 5/5 Lean mod-$p$ polynomials bit-for-bit (see `check_output.txt`); the gated HuggingFace `OpenPhysics-Bench/physics-commons-tasks` (`tasks/PC-000625/`) checker was not run locally.

Materials: <TODO: Upload `physics_commons_PC625_bundle_repaired.tar.gz` or the `PC-625/` folder to a public GitHub repository or public gist and paste its permanent URL here>

Sources used:
- https://doi.org/10.3390/e24111665 (Viswanathan, Portillo, Raposo, & da Luz, Entropy 2022; arXiv: https://arxiv.org/html/2205.12357)
- https://doi.org/10.1007/JHEP03(2025)136 (Chang, Dommes, Erramilli, Homrich, Kravchuk, Liu, Mitchell, Poland, & Simmons-Duffin, JHEP 2025; https://arxiv.org/abs/2411.15300)
- https://doi.org/10.1103/PhysRevX.13.021009 (Zhu, Han, Huffman, Hofmann, & He, Phys. Rev. X 2023)
- https://doi.org/10.21468/SciPostPhys.9.2.019 (Iqbal & McGreevy, SciPost Phys. 2020)
- https://doi.org/10.1103/physrevresearch.2.033527 (Chen, Phys. Rev. Res. 2020)

Tools used: Lean 4.14.0 (`lake build`, pure standard library), Python + SymPy exact integer arithmetic (`verify_theorem10_galois.py`), and Co-Scientist Workbench AI research assistant.

AI trajectory: <Optional for Grade B/C partial results; required only if aiming for Grade A—export this agent session via https://openrsi.foundation/openrsi-physics/trace/pc_trace.py and link or include under trace/ if applicable, otherwise write 'not applicable' or omit>

Contributors:
<Full name> | <Affiliation ("Independent researcher" if none)> | <Profile link (optional)> | <GitHub handle (optional)> | solver

Notes:
- This submission is honestly scoped as a partial result (`Claim: partial result`): it proves exact structural no-go theorems and strict finite-lattice/dimensionless-pressure bounds, and does not claim a full positive or negative resolution of PC-625's all-temperature $f(\beta)$ or $P(\beta)$ statement.
- **Thermodynamic sign & formalization scope**: `Theorem6` proves $|Z_{G^*}| \le Z_{3D,\mathrm{HT}}$, which yields a lower bound on dimensionless pressure $P(\beta) = -\beta f(\beta) = \frac{1}{N}\ln Z(\beta)$ (i.e., an upper bound on physical free energy $f(\beta)$); Lean proves the exact $G^*$ matrix bounds, reality/cosine-symmetry of $D_{U(1)}(k;v)$, BZ Taylor coefficients ($a_2=0, a_4=3, a_6=22, a_8=135/2+48\sqrt{2}$), and abstract finite-graph Wick triangle inequality, while positivity of $D_{U(1)}(k;v)$ outside the HT expansion and the thermodynamic-limit step remain standard analytic arguments outside Lean.
- **Certificate vs. end-to-end scope**: In `Theorem10`, Lean verifies the 5 mod-$p$ Rabin irreducibility/factorization certificates and an $A_5$ 3-cycle commutator witness; the exact bridge from the periodic $2\times 3$ and $3\times 3$ simple-cubic Ising transfer matrices at $u=2/3$ to those exact mod-$p$ lists is verified bit-for-bit by `submission/scripts/verify_theorem10_galois.py`, while Dedekind's theorem and non-solvability of $S_8/S_{13}$ are standard Galois theory. Similarly, `Theorem7` formalizes the arithmetic exponent/gap/Mehta-positivity core (abstracted from full $\chi^{(N)}$ integrals), `Theorem8` formalizes single-site $2\times 2$ Pauli adjoint identities (`Mat2`) for all in-plane fields $h\in\{-4,-2,0,2,4\}$ (applied sitewise on arbitrary $L_x\times L_y$ slices), and `Theorem14` is retained unmodified to keep the unified `ising3d_formal` package and 72 `#print axioms` audit intact (`Theorem14B` proves 2-spin singlet and abstract Fock magnon-hop conservation rather than the full second-quantized Haldane Hamiltonian).
- **PC-625 challenge status**: We acknowledge open upheld Challenge `#6315` (`challenge-upheld`) on `PC-625`, which flags the distinction between D-finiteness of the per-site partition function $Z$ and its logarithm (dimensionless pressure $P = -\beta f$, tracked separately in `PC-90016` / `#5`). The exact lattice obstructions and pressure bounds reported here are independent of that wording refinement.
- All files in `submission/Ising3D/` use pure Lean 4.14.0 stdlib (no Mathlib, no floating-point, zero `sorryAx`).
- Check the Contributor Terms at https://openrsi.foundation/openrsi-physics/#terms before posting publicly, and do not include email addresses in the public issue.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
