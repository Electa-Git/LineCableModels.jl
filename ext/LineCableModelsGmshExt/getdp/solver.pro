If(!Exists(MumpsOrdering)) MumpsOrdering = 0; EndIf // AMD
If(!Exists(PetscPrealloc)) PetscPrealloc = 0; EndIf
If(!Exists(MumpsErrorAnalysis)) MumpsErrorAnalysis = 2; EndIf
If(!Exists(MumpsRefinementMax)) MumpsRefinementMax = 0; EndIf
If(!Exists(MumpsBackwardErrorTolerance)) MumpsBackwardErrorTolerance = 1.e-9; EndIf
If(MumpsErrorAnalysis != 0 && MumpsErrorAnalysis != 1 && MumpsErrorAnalysis != 2)
  Error("MumpsErrorAnalysis must be 0 (off), 1 (full), or 2 (backward errors)");
EndIf
If(MumpsRefinementMax < 0 || MumpsRefinementMax > 2147483647 || Floor[MumpsRefinementMax] != MumpsRefinementMax)
  Error("MumpsRefinementMax must be a nonnegative Cint-representable integer");
EndIf
If(!(MumpsBackwardErrorTolerance > 0 && MumpsBackwardErrorTolerance <= 1.7976931348623157e308))
  Error("MUMPS error tolerances must be finite and positive");
EndIf
If(MumpsOrdering != -1 && MumpsOrdering != 0 && MumpsOrdering != 2 && MumpsOrdering != 3 && MumpsOrdering != 4 && MumpsOrdering != 5 && MumpsOrdering != 6 && MumpsOrdering != 7)
  Error("MumpsOrdering must be -1, 0, 2, 3, 4, 5, 6 or 7");
EndIf
If(PetscPrealloc < 0 || PetscPrealloc > 2147483647 || Floor[PetscPrealloc] != PetscPrealloc)
  Error("PetscPrealloc must be a nonnegative Cint-representable integer");
EndIf
// Restore the matrix after each solve so reused factorizations apply the same
// diagonal scaling to every right-hand side.
FEMSolverOptions = "-ksp_diagonal_scale -ksp_diagonal_scale_fix -pc_type lu -pc_factor_mat_solver_type mumps -ksp_knoll false -ksp_initial_guess_nonzero false -ksp_error_if_not_converged false";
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
  // GetDP 3.5 does not expose RINFOG values to runtime .pro expressions.
  FEMSolverOptions = StrCat[FEMSolverOptions," -ksp_view ::ascii_info_detail"];
EndIf
