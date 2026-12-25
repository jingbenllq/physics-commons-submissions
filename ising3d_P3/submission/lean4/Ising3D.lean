/-
  Ising3D (Target A / P3 Subset)
  ==============================
  Self-contained entry point verifying Theorem 14 (plus prerequisite Theorem 11
  and Cyclotomic8) with complete `#print axioms` audit.
-/
import Ising3D.Cyclotomic8
import Ising3D.Theorem11_DefectCubeVirasoro
import Ising3D.Theorem14_CFTFuzzyEulerInvariants

#print axioms Ising3D.Theorem11.non_gaussian_defect_identities
#print axioms Ising3D.Theorem11.cube_f4_selection_rule
#print axioms Ising3D.Theorem11.cube_f4_exact_histogram
#print axioms Ising3D.Theorem11.virasoro_level2_kac_factorization
#print axioms Ising3D.Theorem11.ising2D_c_half_kac_roots_and_null_vector

#print axioms Ising3D.Theorem14.cube_uniform_max_vertex_theorem
#print axioms Ising3D.Theorem14.cube_unique_majority_sign_theorem
#print axioms Ising3D.Theorem14.cube_balanced_tie_and_z2_duality
#print axioms Ising3D.Theorem14.lattice_4x4x4_branch_rectification_and_odd_chi_witness
#print axioms Ising3D.Theorem14.su2_singlet_projector_commutes_with_Nx_and_annihilates_polarized
#print axioms Ising3D.Theorem14.arbitrary_Nm_swave_magnon_conservation
#print axioms Ising3D.Theorem14.arbitrary_Nm_polarized_Xplus_annihilated
#print axioms Ising3D.Theorem14.diagonal_stress_tensor_ward_identity_and_free_benchmarks
#print axioms Ising3D.Theorem14.bpz_level2_null_curve_and_d3_non_closure
