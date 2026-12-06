// Restore the matrix after each solve so reused factorizations apply the same
// diagonal scaling to every right-hand side. A factorization that MUMPS does not complete
// stops the process with the error of PETSc. MUMPS reserves twice the working space of its
// analysis (ICNTL(14) = 100). With the default margin of 20 %, the factors of some
// operators need more than that space, and the factorization stops with error -9.
FEMSolverOptions = "-ksp_diagonal_scale -ksp_diagonal_scale_fix -pc_type lu -pc_factor_mat_solver_type mumps -ksp_knoll false -ksp_initial_guess_nonzero false -ksp_error_if_not_converged true -mat_mumps_icntl_14 100";
FEMSolverOptions = StrCat[FEMSolverOptions, " -ksp_type preonly",
  Sprintf[" -mat_mumps_icntl_11 %g -mat_mumps_icntl_10 %g -mat_mumps_cntl_2 %.17g",
    MumpsErrorAnalysis,MumpsRefinementMax,MumpsBackwardErrorTolerance]];
If(MumpsOrdering >= 0)
  FEMSolverOptions = StrCat[FEMSolverOptions,Sprintf[" -mat_mumps_icntl_7 %g",MumpsOrdering]];
EndIf
If(PetscPrealloc > 0)
  FEMSolverOptions = StrCat[FEMSolverOptions,Sprintf[" -petsc_prealloc %g",PetscPrealloc]];
EndIf
If(MumpsErrorAnalysis)
  // PETSc prints the actual estimates after every RHS, even with GetDP -v 0.
  // GetDP does not expose RINFOG values to runtime .pro expressions.
  FEMSolverOptions = StrCat[FEMSolverOptions," -ksp_view ::ascii_info_detail"];
EndIf
