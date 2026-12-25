/-
  Ising3D
  =======
  Top-level verification entry point importing:
    - Theorem 6:  Octic U(1) Pfaffian Lower Bound & Bloch Determinant (25 theorems)
    - Theorem 7:  All-Order Nickel Pinch Non-Cancellation
    - Theorem 8:  Universal Exact (5,3) Generalized Dolan-Grady Identity (arbitrary Lx x Ly)
    - Theorem 9:  Unconditional 12-Loop 3D Abelian & Odd-Dim GL(2k+1,F) Kac-Ward No-Go
    - Theorem 10: Exact Mod-p Galois Certificates (S_8 at 2x3, S_13 at 3x3) & A_5 Perfectness
    - Theorem 11: Exact Non-Gaussian Defects in Z[sqrt(2)], 3D Cube Selection Rule, & 2D Kac Closure
  with complete `#print axioms` audit across all theorems.
-/

import Ising3D.Cyclotomic8
import Ising3D.Theorem6_OcticU1Bound
import Ising3D.Theorem7_NickelPinch
import Ising3D.Theorem8_GenDolanGrady
import Ising3D.Theorem9_KacWardNoGo3D
import Ising3D.Theorem10_GaloisObstruction3D
import Ising3D.Theorem11_DefectCubeVirasoro
import Ising3D.Theorem12_MakeenkoMigdalDual
import Ising3D.Theorem13_G1G2TetrahedronNoGo
import Ising3D.Theorem14_CFTFuzzyEulerInvariants

-- Prior Theorems 6 & 7 (25 theorems):
#print axioms Ising3D.ZSqrt2.nonneg_sound
#print axioms Ising3D.ZSqrt2.pos_sound
#print axioms Ising3D.Z8.mul_conj_eq_normSq
#print axioms Ising3D.Theorem6.G_star_skew
#print axioms Ising3D.Theorem6.G_star_unit_circle
#print axioms Ising3D.Theorem6.G_star_planar_pf4_exact
#print axioms Ising3D.Theorem6.G_star_bent_pf4_exact
#print axioms Ising3D.Theorem6.G_star_all_15_pf4_bounded_real
#print axioms Ising3D.Theorem6.G_star_pf6_exact
#print axioms Ising3D.Theorem6.G_star_pf6_strictly_lt_one_real
#print axioms Ising3D.Theorem6.G_star_cayley_det_eq_pf6_sq
#print axioms Ising3D.Theorem6.bloch_det_minus_exact
#print axioms Ising3D.Theorem6.bloch_det_plus_exact
#print axioms Ising3D.Theorem6.bloch_det_minus_strictly_real
#print axioms Ising3D.Theorem6.bloch_det_plus_strictly_real
#print axioms Ising3D.Theorem6.X_sym_matches_bloch_det
#print axioms Ising3D.Theorem6.ht_series_exact_a2
#print axioms Ising3D.Theorem6.ht_series_exact_a4
#print axioms Ising3D.Theorem6.ht_series_exact_a6
#print axioms Ising3D.Theorem6.ht_series_exact_a8
#print axioms Ising3D.Theorem6.finite_graph_wick_triangle_ineq
#print axioms Ising3D.Theorem7.exponent_strictly_half_integer
#print axioms Ising3D.Theorem7.dominant_partition_strict_gap
#print axioms Ising3D.Theorem7.mehta_andreief_strictly_pos
#print axioms Ising3D.Theorem7.nickel_N6_concrete_certificate

-- Structural Invariant & Obstruction Theorems 8 - 11 (23 theorems):
#print axioms Ising3D.Theorem8.Mat2.gen_dg5_master_identity
#print axioms Ising3D.Theorem8.Mat2.dg3_master_identity
#print axioms Ising3D.Theorem8.ising2D_dg3_exact
#print axioms Ising3D.Theorem8.ising3D_dg3_fails_at_h4
#print axioms Ising3D.Theorem8.ising3D_gen_dg5_universal
#print axioms Ising3D.Theorem8.universal_dual_dg3_exact

#print axioms Ising3D.Theorem9.witness_all_simple_closed
#print axioms Ising3D.Theorem9.witness_coeff_sum_one
#print axioms Ising3D.Theorem9.witness_all_transitions_zero
#print axioms Ising3D.Theorem9.AbelianGroupWithNegOne.witnessCombinedProd_eq_one
#print axioms Ising3D.Theorem9.AbelianGroupWithNegOne.no_abelian_kac_ward_3d
#print axioms Ising3D.Theorem9.no_odd_gl_kac_ward_3d

#print axioms Ising3D.Theorem10.cert_3D_2x3_irreducible_mod47
#print axioms Ising3D.Theorem10.cert_3D_2x3_transposition_mod11
#print axioms Ising3D.Theorem10.cert_3D_2x3_7cycle_mod31
#print axioms Ising3D.Theorem10.cert_3D_3x3_irreducible_mod53
#print axioms Ising3D.Theorem10.cert_3D_3x3_transposition_mod31
#print axioms Ising3D.Theorem10.A5_perfect_3cycle_commutator

#print axioms Ising3D.Theorem11.non_gaussian_defect_identities
#print axioms Ising3D.Theorem11.cube_f4_selection_rule
#print axioms Ising3D.Theorem11.cube_f4_exact_histogram
#print axioms Ising3D.Theorem11.virasoro_level2_kac_factorization
#print axioms Ising3D.Theorem11.ising2D_c_half_kac_roots_and_null_vector

-- Directions A, B, C Exact Theorems 12 & 13 (15 theorems):
#print axioms Ising3D.Theorem12.cubic_mm_polynomial_exact
#print axioms Ising3D.Theorem12.cubic_mm_coeff_sum_exact
#print axioms Ising3D.Theorem12.general_gauge_higgs_mm_exact
#print axioms Ising3D.Theorem12.cube_bianchi_identity_universal
#print axioms Ising3D.Theorem12.cube_bianchi_preserved_by_link_flip
#print axioms Ising3D.Theorem12.self_dual_wegner_algebraic_identity

#print axioms Ising3D.Theorem13.star_cubic_collapse_2D
#print axioms Ising3D.Theorem13.star_cubic_t_junction_3D
#print axioms Ising3D.Theorem13.op_t_junction_3D
#print axioms Ising3D.Theorem13.t_junction_nonvanishing_witness
#print axioms Ising3D.Theorem13.star_triangle_2d_zero_obstruction
#print axioms Ising3D.Theorem13.tetrahedron_anisotropic_master_identity
#print axioms Ising3D.Theorem13.tetrahedron_anisotropic_strict_nogo
#print axioms Ising3D.Theorem13.tetrahedron_isotropic_sqrt_identity
#print axioms Ising3D.Theorem13.tetrahedron_isotropic_strict_pos

-- Target A (Phase 12) Exact CFT / Fuzzy-Sphere / Worldsheet Euler Invariants (Theorem 14, 9 theorems):
#print axioms Ising3D.Theorem14.cube_uniform_max_vertex_theorem
#print axioms Ising3D.Theorem14.cube_unique_majority_sign_theorem
#print axioms Ising3D.Theorem14.cube_balanced_tie_and_z2_duality
#print axioms Ising3D.Theorem14.lattice_4x4x4_branch_rectification_and_odd_chi_witness
#print axioms Ising3D.Theorem14.su2_singlet_projector_commutes_with_Nx_and_annihilates_polarized
#print axioms Ising3D.Theorem14.arbitrary_Nm_swave_magnon_conservation
#print axioms Ising3D.Theorem14.arbitrary_Nm_polarized_Xplus_annihilated
#print axioms Ising3D.Theorem14.diagonal_stress_tensor_ward_identity_and_free_benchmarks
#print axioms Ising3D.Theorem14.bpz_level2_null_curve_and_d3_non_closure
