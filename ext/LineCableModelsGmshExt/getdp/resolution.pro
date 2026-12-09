// The solve of one sample gives a column of Z and of P per terminal, and its derivative in Gamma^2 when Continued.
//
// The factors of the first column serve every other column and every derivative. A finite Gamma or a continued
// solve has one system for the axial and the transverse unknowns. A prescribed Gamma = 0 has two, each complex
// symmetric (helmholtz.pro). The correction of the charge (charge.pro) and the copy of the circulation field
// (voltage.pro) follow each solve.

RawJobDirectory = StrCat[RawDirectory, "/jobs"];

Macro FEMSolveBasis
// Boundary conditions and the gauge are fixed by preprocessing. Only the terminal
// drive changes, and GenerateRHSGroup evaluates it without a constraint pass.
If(FiniteGamma || Continued)
Test[$FEMFirstSolve]{
  Generate[Sys_FEM];
  Solve[Sys_FEM];
}{
  GenerateRHSGroup[Sys_FEM, Terminals];
  SolveAgain[Sys_FEM];
}
Else
Test[$FEMFirstSolve]{
  Generate[Axial]; Solve[Axial];
  Generate[Sys_FEM]; Solve[Sys_FEM];
}{
  GenerateRHSGroup[Axial, Terminals]; SolveAgain[Axial];
  GenerateRHSGroup[Sys_FEM, ExcitationRegions]; SolveAgain[Sys_FEM];
}
EndIf
Test[$FEMFirstSolve]{
  Generate[Correct]; Solve[Correct];
}{
  GenerateRHS[Correct]; SolveAgain[Correct];
}
Return

// The outputs of the solution in hand: the quantities of each terminal, and the circulation along the line of
// each traced terminal. The system of the copy is not symmetric and takes the LU factors at every Gamma.
Macro FEMStore
If(FEMTracedTerminals)
  SetGlobalSolverOptions[FEMSolverOptions];
  Test[$FEMFirstCopy]{
    Generate[Copied]; Solve[Copied]; Evaluate[$FEMFirstCopy = 0];
  }{
    GenerateRHSGroup[Copied, ReceiverMedia]; SolveAgain[Copied];
  }
  If(!FiniteGamma && !Continued)
    SetGlobalSolverOptions[StrCat[FEMSolverOptions," -pc_type cholesky -pc_factor_mat_solver_type mumps"]];
  EndIf
  PostOperation[FEMStoreTraced];
EndIf
PostOperation[FEMStoreMetal];
Return

Macro FEMFieldSystem
If(FiniteGamma || Continued)
{ Name Sys_FEM; NameOfFormulation FEM_Helmholtz_2D; Type Complex; }
{ Name Correct; NameOfFormulation ChargeCorrection; Type Complex; OriginSystem Sys_FEM; }
Else
{ Name Axial; NameOfFormulation Magnetic; Type Complex; }
{ Name Sys_FEM; NameOfFormulation FEM_Helmholtz_2D; Type Complex; OriginSystem Axial; }
{ Name Correct; NameOfFormulation ChargeCorrection; Type Complex; OriginSystem {Axial,Sys_FEM}; }
EndIf
If(FEMTracedTerminals)
{ Name Copied; NameOfFormulation CopyField; Type Complex; OriginSystem Sys_FEM; }
EndIf
Return

Macro FEMScan
      If(FiniteGamma || Continued)
        SetGlobalSolverOptions[FEMSolverOptions];
      Else
        SetGlobalSolverOptions[StrCat[FEMSolverOptions," -pc_type cholesky -pc_factor_mat_solver_type mumps"]];
      EndIf
      If(MumpsErrorAnalysis)
        Print[{MumpsBackwardErrorTolerance}, Format "MUMPS target: backward error %.6g"];
      EndIf
      // Julia reads this row for the sample with its frequency and for the cutoff of each medium. It also reads the
      // ceiling of the earth domain and the intervals of each layer, as meshed and as its design asks.
      Print[{SampleIndex,FrequencyHz,FEMCutoff~{0},FEMCutoff~{1},FEMPmlSideLayers,FEMPmlTopLayers,FEMPmlBottomLayers,FEMEarthSizingCeilingActive,FEMPmlAskedLayers~{0},FEMPmlAskedLayers~{1},FEMPmlAskedLayers~{2}},
        Format "%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g",
        File StrCat[RawJobDirectory,Sprintf["/pml-s%04g.tsv",SampleIndex]]];
      If(!FiniteGamma && !Continued) InitSolution[Axial]; EndIf
      InitSolution[Sys_FEM]; InitSolution[Correct];
      If(FEMTracedTerminals) InitSolution[Copied]; Evaluate[$FEMFirstCopy = 1]; EndIf
      Evaluate[$FEMSampleIndex = SampleIndex];
      Evaluate[$FEMFrequencyHz = FrequencyHz];
      SetTimeStep[1];
      // GetDP time is an output-step identity, not the physical frequency. The scan index prevents failures due to
      // a time range. No term of the formulation has a time derivative, and omega[] gives the frequency.
      SetTime[SampleIndex];
      Evaluate[$FEMFirstSolve = 1];
      If(Continued)
        Evaluate[$FEMDerivative = 0];
      EndIf
      For basis In {1:NumTerminals}
        Evaluate[$FEMBasisTerminal = basis];
        Call FEMSolveBasis;
        Call FEMStore;
        PostOperation[FEMAppendRaw~{basis}];
        If(Continued)
          // FEMAppendRaw has written the column's outputs. The column's solution is the source of the
          // derivative, which then replaces it in the system. The drive of each terminal is zero while
          // GetDP generates the right-hand side.
          Evaluate[$FEMBasisTerminal = 0];
          Evaluate[$FEMDerivative = 1];
          GenerateRHSGroup[Sys_FEM, DomainMedia_Ele];
          SolveAgain[Sys_FEM];
          GenerateRHS[Correct]; SolveAgain[Correct];
          Evaluate[$FEMDerivative = 0];
          Evaluate[$FEMBasisTerminal = basis];
          Call FEMStore;
          PostOperation[FEMAppendDerivative~{basis}];
        EndIf
        PostOperation[FEMCompleteColumn~{basis}];
        Evaluate[$FEMFirstSolve = 0];
      EndFor
Return

Resolution {
  { Name LineCableModelsFEMScan;
    System { Call FEMFieldSystem; }
    Operation { Call FEMScan; }
  }
}

PostProcessing {
  // The quantities of a terminal are its axial drive, its potential and its correcting voltage.
  { Name FEMMetal; NameOfFormulation ChargeCorrection; NameOfSystem Correct;
    PostQuantity {
      { Name correction; Value { Term { [{D}]; In DomainCWithI; } } }
      { Name potential; Value { Term { [{V}]; In DomainCWithI; } } }
      { Name ReZ; Value { Term { [-Re[{U}/UnitSource]]; In DomainCWithI; } } }
      { Name ImZ; Value { Term { [-Im[{U}/UnitSource]]; In DomainCWithI; } } }
    }
  }
}

PostOperation {
  { Name FEMStoreMetal; NameOfPostProcessing FEMMetal;
    LastTimeStepOnly 1; Format Table; NoMesh 1;
    Operation { For t In {1:NumTerminals}
      Print[ReZ, OnRegion Terminal~{t}, File "", StoreInVariable $FEMDriveRe~{t}];
      Print[ImZ, OnRegion Terminal~{t}, File "", StoreInVariable $FEMDriveIm~{t}];
      Print[correction, OnRegion Terminal~{t}, File "", StoreInVariable $FEMCorrection~{t}];
      Print[potential, OnRegion Terminal~{t}, File "", StoreInVariable $FEMPotential~{t}];
    EndFor }
  }
If(FEMTracedTerminals)
  { Name FEMStoreTraced; NameOfPostProcessing FEMTraced;
    LastTimeStepOnly 1; Format Table; NoMesh 1;
    Operation { For t In {1:NumTerminals}
      If(!FEMFieldVoltage~{t-1})
        Print[circulation, OnRegion MeasurementLine~{t}, File "", StoreInVariable $FEMCirculation~{t}];
      EndIf
    EndFor }
  }
EndIf
}

// The voltage of the response terminal per unit current, from the solution in hand, in $FEMLineRe and $FEMLineIm
// (voltage.pro).
Macro FEMVoltage
  If(FEMFieldVoltage~{response_terminal-1})
    Print[voltage[MeasurementLine~{response_terminal}], OnGlobal, File "", StoreInVariable $FEMVoltage];
  Else
    Print[{$FEMVoltage = $FEMCirculation~{response_terminal}+$FEMPotential~{response_terminal}+$FEMCorrection~{response_terminal}},
      Format "%g", File ""];
  EndIf
  Print[{$FEMLineRe = Re[$FEMVoltage]/UnitSource, $FEMLineIm = Im[$FEMVoltage]/UnitSource}, Format "%g %g", File ""];
Return

// Expand output declarations only for the requested terminal columns.
For basis In {1:NumTerminals}
  ColumnStem = Sprintf["getdp-s%04.0f-b%04.0f", SampleIndex, basis];
  RawZPath = StrCat[RawJobDirectory, "/", ColumnStem, "-Z.tsv"];
  RawPPath = StrCat[RawJobDirectory, "/", ColumnStem, "-P.tsv"];
  RawDZPath = StrCat[RawJobDirectory, "/", ColumnStem, "-dZ.tsv"];
  RawDPPath = StrCat[RawJobDirectory, "/", ColumnStem, "-dP.tsv"];
  CompletePath = StrCat[RawJobDirectory, "/", ColumnStem, ".done"];
PostOperation {
  { Name FEMAppendRaw~{basis}; NameOfPostProcessing FEMFields;
    LastTimeStepOnly 1;
    Format Table;
    NoMesh 1;
    Operation {
      DeleteFile[RawZPath];
      DeleteFile[RawPPath];
      For response_terminal In {1:NumTerminals}
        Call FEMVoltage;
        Print[{$FEMP~{response_terminal}~{basis} = Complex[$FEMLineRe, $FEMLineIm]}, Format "%g", File ""];
        Print[{$FEMZ~{response_terminal}~{basis} = Complex[$FEMDriveRe~{response_terminal}, $FEMDriveIm~{response_terminal}]
            + gamma2[]*$FEMP~{response_terminal}~{basis}},
          Format "%g", File ""];
        Print[{$FEMSampleIndex, $FEMFrequencyHz, response_terminal, basis, $FEMLineRe, $FEMLineIm},
          Format "%g	%.17g	%g	%g	%.17g	%.17g", File RawPPath, AppendToExistingFile 1];
        Print[{$FEMSampleIndex, $FEMFrequencyHz, response_terminal, basis,
            Re[$FEMZ~{response_terminal}~{basis}], Im[$FEMZ~{response_terminal}~{basis}]},
          Format "%g	%.17g	%g	%g	%.17g	%.17g", File RawZPath, AppendToExistingFile 1];
      EndFor
    }
  }
}

If(Continued)
PostOperation {
  // The prints of FEMAppendRaw with the derivative in the solution: the same voltage gives dP/d(Gamma^2), and
  // dZ/d(Gamma^2) = -U0'/I + P + Gamma^2 P'.
  { Name FEMAppendDerivative~{basis}; NameOfPostProcessing FEMFields;
    LastTimeStepOnly 1;
    Format Table;
    NoMesh 1;
    Operation {
      DeleteFile[RawDZPath];
      DeleteFile[RawDPPath];
      For response_terminal In {1:NumTerminals}
        Call FEMVoltage;
        Print[{$FEMDerivativeZ = Complex[$FEMDriveRe~{response_terminal}, $FEMDriveIm~{response_terminal}]
            + $FEMP~{response_terminal}~{basis} + gamma2[]*Complex[$FEMLineRe, $FEMLineIm]},
          Format "%g", File ""];
        Print[{$FEMSampleIndex, $FEMFrequencyHz, response_terminal, basis, $FEMLineRe, $FEMLineIm},
          Format "%g	%.17g	%g	%g	%.17g	%.17g", File RawDPPath, AppendToExistingFile 1];
        Print[{$FEMSampleIndex, $FEMFrequencyHz, response_terminal, basis, Re[$FEMDerivativeZ], Im[$FEMDerivativeZ]},
          Format "%g	%.17g	%g	%g	%.17g	%.17g", File RawDZPath, AppendToExistingFile 1];
      EndFor
    }
  }
}
EndIf

PostOperation {
  { Name FEMCompleteColumn~{basis}; NameOfPostProcessing FEMFields;
    LastTimeStepOnly 1;
    Format Table;
    Operation {
      // Written last, after the raw outputs have closed.
      Print[{$FEMSampleIndex, $FEMFrequencyHz, basis, NumTerminals},
        Format "%g	%.17g	%g	%g", File CompletePath];
    }
  }
}
EndFor
