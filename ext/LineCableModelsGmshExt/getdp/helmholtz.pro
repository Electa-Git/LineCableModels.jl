Jacobian { { Name Plain; Case { { Region All; Jacobian Vol; } } } }



// Maxwell formulation for exp(j omega t - Gamma z), with prescribed Gamma.
// A_z=a, A_t=Gamma*bt, phi=Gamma*v is exact for nonzero Gamma when all
// Gamma^2 terms are retained. At exactly zero, the normalized limit remains
// regular without division by Gamma. Gamma^2 means the complex square.
// In finite metal, ur stores w = u - Gamma^2 V, so Ez = -j omega a - w.
// Cancel the identical metal u/V basis contributions before assembly. keeping
// them separate loses the small driven current through large-term cancellation.
// The physical drive u = w + Gamma^2 V is restored in K. At Gamma=0, w=u.
//
// One imposed axial current supplies both the magnetic equation and the
// normalized transverse leakage. There is no independent electric drive.
// The transverse domain treats metal contours as equipotential electrodes.
// The magnetic block retains the specified finite metal conductivity.
//
// Gauge-invariant voltage/Gamma = integral((grad v+j omega bt).dl).
// Independent, horizontally shifted sampling lines run upward from the same
// reference to the receiver's own metal. Stored fields exclude metal interiors.
// No endpoint potentials or extra stretch factor enter the measurement.
// Raw P has units ohm m (inverse admittance). analytical Pe = j omega P.
// The longitudinal drive K=-(U+Gamma^2 V)/I (U aliases w) and series coefficient obey
// Z=K+Gamma^2*P.
//
// Continued=1 takes the layers from the transverse wavenumbers of the model data. The system is then
// A = A0 + Gamma^2 A1 on its mesh. Each column x has the derivative x' = dx/d(Gamma^2), which solves
// A x' = -A1 x on the column's factors. K[x] is the drive above, and V[x] and P[x] belong to a solution x.
// dK/d(Gamma^2) = K[x'] - V[x]/I.
// dP/d(Gamma^2) = P[x'].
// dZ/d(Gamma^2) = dK/d(Gamma^2) + P[x] + Gamma^2 P[x'].
// K is linear in the solution, and Gamma^2 multiplies V alone in it.
//
// Reference: G. Ciuprina and R. V. Sabriego, "Electric circuit element boundary
// conditions for electromagneto-quasistatic and full wave models in A, phi
// potentials and their finite element implementation", J. Math. Ind. 14, 27
// (2024), https://doi.org/10.1186/s13362-024-00165-6, Sec. 4 and Appendix B.
// The paper gives the full-vector A/phi equations, terminal conditions and
// gauge framework. This 2D longitudinal substitution and the vertical voltage
// paths are our reduction, not the paper's 3D ECE model or its Darwin model.
// See the LineCableModelsFEM Julia docstring for equations, units and limits.

FiniteGamma = GammaRe != 0. || GammaIm != 0.;
Include BasisListPath;
RawJobDirectory = StrCat[RawDirectory, "/jobs"];

Group {
  Air = Region[{AIR_EM}];
  Earth = Region[{EARTH_EM}];
  AirPml = Region[{AIR_PML}];
  EarthPml = Region[{EARTH_PML}];
  Terminals = Region[{}];
  TerminalContours = Region[{}];
  MeasurementLines = Region[{}];

  For t In {1:NumTerminals}
    Terminal~{t} = Region[{(TERMINAL + t - 1)}];
    TerminalContour~{t} = Region[{(TERMINAL_CONTOUR + t - 1)}];
    MeasurementLine~{t} = Region[{(MEASUREMENT_LINE + t - 1)}];
    MeasurementLines += Region[{MeasurementLine~{t}}];
    Terminals += Region[{Terminal~{t}}];
    TerminalContours += Region[{TerminalContour~{t}}];
  EndFor
  Sur_Dirichlet_Mag = Region[{OUTBND_EM}];
  Sur_Dirichlet_Ele = Region[{OUTBND_EM}];
  // Complete the gauge tree on every conductor and outer boundary with prescribed bt circulation.
  // Omitting the electrode contours would constrain physical loop degrees of
  // freedom also to the potential gauge.
  GaugeBoundary = Region[{Sur_Dirichlet_Mag, TerminalContours}];
}

Jacobian { { Name VoltageLine; Case { { Region All; Jacobian Sur; } } } }

Include "materials.pro";
Group {
  // Conductors act as equipotential electrodes. Electric fields use the media outside metal.
  DomainMedia_Ele = Region[{Air, AirPml, Earth, EarthPml, PassiveMaterialRegions}];
}

Group {
  VoltageSamplingNodes = Region[{VOLTAGE_SAMPLING_NODES}];
  // One-ring band around the elements crossed by the floating lines.
  VoltageSamplingElements = ElementsOf[DomainMedia_Ele, OnOneSideOf VoltageSamplingNodes];
}

Function {
  nu[#{Air, AirPml}] = 1. / AirMu;
  se[#{Air, AirPml}] = Complex[AirYRe(FrequencyIndex - 1), AirYIm(FrequencyIndex - 1)];

  nu[#{Earth, EarthPml}] = 1. / EarthMu(FrequencyIndex - 1);
  se[#{Earth, EarthPml}] = Complex[EarthYRe(FrequencyIndex - 1), EarthYIm(FrequencyIndex - 1)];

  omega[] = 2. * Pi * $FEMFrequencyHz;
  gamma[] = Complex[GammaRe,GammaIm];
  gamma2[] = gamma[] * gamma[];
}

Include "pml.pro";

Function {
  For t In {1:NumTerminals}
    FEMTerminalDrive[Terminal~{t}] = Complex[UnitSource * ($FEMBasisTerminal == t), 0.];
  EndFor
}

Constraint {
  { Name FEMMagneticVectorPotential;
    Case {
      { Region Sur_Dirichlet_Mag; Value 0.; }
    }
  }
  { Name FEMTransverseBoundary; Type Assign;
    Case { { Region Sur_Dirichlet_Mag; Value 0.; }
           { Region TerminalContours; Value 0.; } }
  }
  { Name FEMTransverseGauge; Type Assign;
    Case {
      { Region DomainMedia_Ele; SubRegion GaugeBoundary; Value 0.; }
    }
  }
  { Name FEMScalarPotential; Type Assign;
    Case {
      // Both air-side and earth-side outer boundaries use vanishing scalar potential.
      { Region Sur_Dirichlet_Ele; Value 0.; }
    }
  }
}

// The air, the earth and their layers take second-order functions, the cables first-order ones. The second-order
// functions of the edges on the cables' outlines are left out: the fields stay continuous across them.
FunctionSpace {
  { Name Hcurl_a_FEM_2D; Type Form1P;
    BasisFunction {
      { Name se; NameOfCoef ae; Function BF_PerpendicularEdge;
        Support Domain_Mag; Entity NodesOf[All]; }
      { Name se2; NameOfCoef ae2; Function BF_PerpendicularEdge_2E;
        Support DomainMedia_Ele; Entity EdgesOf[DomainMedia_Ele, Not {ConductorMaterialRegions, PassiveMaterialRegions}]; }
    }
    Constraint {
      { NameOfCoef ae; EntityType NodesOf;
        NameOfConstraint FEMMagneticVectorPotential; }
      { NameOfCoef ae2; EntityType EdgesOf;
        NameOfConstraint FEMMagneticVectorPotential; }
    }
  }

  { Name Hregion_u_FEM_2D; Type Form1P;
    BasisFunction {
      { Name sr; NameOfCoef ur; Function BF_GroupOfPerpendicularEdges;
        Support ConductorMaterialRegions;
        Entity GroupsOfNodesOf[Terminals]; }
    }
    GlobalQuantity {
      { Name U; Type AliasOf; NameOfCoef ur; }
    }
  }
  { Name Hcurl_bt_FEM_2D; Type Form1;
    BasisFunction {
      { Name se; NameOfCoef be; Function BF_Edge;
        Support DomainMedia_Ele; Entity EdgesOf[All]; }
      // The second order's gradient functions stay out, as the tree gauge keeps the first order's: v carries them.
      { Name sfa; NameOfCoef bfa; Function BF_Edge_3F_a;
        Support DomainMedia_Ele; Entity FacetsOf[DomainMedia_Ele, Not PassiveMaterialRegions]; }
      { Name sfb; NameOfCoef bfb; Function BF_Edge_3F_b;
        Support DomainMedia_Ele; Entity FacetsOf[DomainMedia_Ele, Not PassiveMaterialRegions]; }
    }
    Constraint {
      { NameOfCoef be; EntityType EdgesOf;
        NameOfConstraint FEMTransverseBoundary; }
      { NameOfCoef be; EntityType EdgesOfTreeIn; EntitySubType StartingOn;
        NameOfConstraint FEMTransverseGauge; }
    }
  }
  { Name Hgrad_v_FEM_2D; Type Form0;
    BasisFunction {
      { Name sn; NameOfCoef vn; Function BF_Node;
        Support Domain_Mag; Entity NodesOf[All, Not Terminals]; }
      { Name sn2; NameOfCoef vn2; Function BF_Node_2E;
        Support DomainMedia_Ele; Entity EdgesOf[DomainMedia_Ele, Not {ConductorMaterialRegions, PassiveMaterialRegions}]; }
      { Name sf; NameOfCoef vf; Function BF_GroupOfNodes;
        Support Domain_Mag; Entity GroupsOfNodesOf[Terminals]; }
    }
    GlobalQuantity {
      { Name V; Type AliasOf; NameOfCoef vf; }

    }
    Constraint {

      { NameOfCoef vn; EntityType NodesOf;
        NameOfConstraint FEMScalarPotential; }
      { NameOfCoef vn2; EntityType EdgesOf;
        NameOfConstraint FEMScalarPotential; }
    }
  }
}

Formulation {
  { Name FEM_Helmholtz_2D; Type FemEquation;
    Quantity {
      { Name a; Type Local; NameOfSpace Hcurl_a_FEM_2D; }
      { Name ur; Type Local; NameOfSpace Hregion_u_FEM_2D; }
      { Name U; Type Global; NameOfSpace Hregion_u_FEM_2D [U]; }
      { Name bt; Type Local; NameOfSpace Hcurl_bt_FEM_2D; }
      { Name v; Type Local; NameOfSpace Hgrad_v_FEM_2D; }
      { Name V; Type Global; NameOfSpace Hgrad_v_FEM_2D [V]; }

    }
    Equation {
      Galerkin {
        [nuPml[] * Dof{d a}, {d a}];
        In Domain_Mag; Jacobian Vol; Integration I1;
      }
      // exp(+j omega t): j omega se = j omega Re(se) - omega Im(se).
      // ur is supported only in metal.
      // Consolidate the identical trial and test pairs before harmonic assembly.
      Galerkin { [Complex[0,omega[]] * seZ[] * Dof{a}, {a}];
        In Domain_Mag; Jacobian Vol; Integration I1; }
      Galerkin { [seZ[] * Dof{ur}, {a}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * seZ[] * Dof{a}, {ur}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }
      Galerkin { [seZ[] * Dof{ur}, {ur}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }

      GlobalTerm { [FEMTerminalDrive[], {U}]; In DomainCWithI; }
      If(FiniteGamma)
        // B_t = curl_t(a zhat) - Gamma^2 zhat x bt.
        Galerkin { [-gamma2[] * nuPml[] * (Vector[0,0,1] /\ Dof{bt}), {d a}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
        // In media E_z = -j omega a + Gamma^2 v. In finite metal the
        // Gamma^2 V contribution is already absorbed into the unknown ur.
        Galerkin { [-gamma2[] * seZ[] * Dof{v} * Vector[0,0,1], {a}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
      // Normalized transverse Ampere uses `A_t = Gamma * bt` and `phi = Gamma * v`.
      // `C*(nu C bt) + (j omega se-Gamma^2 nu) bt + se grad(v) - nu grad(a) = 0`
      // in isotropic physical media. PML needs the explicit tensor rotations.
      // The tree gauge removes gradient degrees of freedom from bt. The
      // continuity rows below supply that part of Ampere in the nodal space.
      Galerkin { [nuPml[] * Dof{d bt}, {d bt}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * sePml[] * Dof{bt}, {bt}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [sePml[] * Dof{d v}, {bt}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      // d a = (d_y a, -d_x a, 0). rotating restores grad_t(a).
      Galerkin { [-(Vector[0,0,1] /\ (nuPml[] * Dof{d a})), {bt}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      If(FiniteGamma)
        Galerkin { [gamma2[] * (Vector[0,0,1] /\ (nuPml[] * (Vector[0,0,1] /\ Dof{bt}))), {bt}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
      // Normalized continuity. The source is the axial current, not a second drive.
      Galerkin { [sePml[] * Dof{d v}, {d v}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * sePml[] * Dof{bt}, {d v}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * seZ[] * (Dof{a} * Vector[0,0,1]), {v}];
        In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      If(FiniteGamma)
        Galerkin { [-gamma2[] * seZ[] * Dof{v}, {v}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
      If(Continued)
        // The derivative has the right-hand side -A1 x. Its terms are the four Gamma^2 terms above with
        // gamma2[] -> 1 and Dof{q} -> the column's solution {q}. GetDP moves a term without Dof to the
        // right-hand side with a minus. $FEMDerivative is 1 only while GetDP generates that right-hand side.
        Galerkin { [-$FEMDerivative * nuPml[] * (Vector[0,0,1] /\ {bt}), {d a}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
        Galerkin { [-$FEMDerivative * seZ[] * {v} * Vector[0,0,1], {a}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
        Galerkin { [$FEMDerivative * (Vector[0,0,1] /\ (nuPml[] * (Vector[0,0,1] /\ {bt}))), {bt}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
        Galerkin { [-$FEMDerivative * seZ[] * {v}, {v}];
          In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
      GlobalTerm { [-FEMTerminalDrive[], {V}]; In Terminals; }
    }
  }
}

Macro FEMSolveBasis
Evaluate[$FEMConstraintStart = GetWallClockTime[]];
// Boundary conditions and the gauge are fixed by preprocessing. Only the terminal
// drive changes, and GenerateRHSGroup evaluates it without a constraint pass.
Evaluate[$FEMAssemblyStart = GetWallClockTime[]];
Test[$FEMFirstSolve]{
  Generate[Sys_FEM];
  Evaluate[$FEMSolveStart = GetWallClockTime[]];
  Solve[Sys_FEM];
}{
  GenerateRHSGroup[Sys_FEM, Terminals];
  Evaluate[$FEMSolveStart = GetWallClockTime[]];
  SolveAgain[Sys_FEM];
}
Evaluate[$FEMOutputStart = GetWallClockTime[]];
Return

Macro FEMFieldSystem
{ Name Sys_FEM; NameOfFormulation FEM_Helmholtz_2D; Type Complex; Frequency 1.; }
Return

Macro FEMScan
      SetGlobalSolverOptions[FEMSolverOptions];
      If(MumpsErrorAnalysis)
        Print[{MumpsBackwardErrorTolerance,FEMMumpsForwardErrorBudget},
          Format "MUMPS targets: backward error %.6g; scaled-solution forward estimate %.6g (full analysis only; not terminal accuracy)"];
      EndIf
      CreateDir[RawDirectory];
      CreateDir[RawJobDirectory];
      // Native observations accompany every frequency's retained columns.
      Print[{FrequencyIndex,FrequencyHz,FEMPmlTarget,FEMPmlFloorActive~{0},FEMPmlFloorActive~{1},FEMCutoff~{0},FEMCutoff~{1},FEMPmlSideNetAttenuation~{0},FEMPmlSideNetAttenuation~{1},FEMPmlTopNetAttenuation,FEMPmlBottomNetAttenuation,FEMPmlFloorUsed,FEMPmlSideLayers,FEMPmlTopLayers,FEMPmlBottomLayers,PmlSideEta,PmlTopEta,PmlBottomEta,FEMEarthSizingCeilingActive,FEMEarthLayerThickness,FEMEarthLayerClippedOrOmitted,FEMCapActive(0),FEMCapActive(1),FEMCapActive(2),FEMAirExcited,FEMPmlAskedLayers~{0},FEMPmlAskedLayers~{1},FEMPmlAskedLayers~{2}},
        Format "%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g	%.17g",
        File StrCat[RawJobDirectory,Sprintf["/pml-f%04g.tsv",FrequencyIndex]]];
      If(FEMEarthSizingCeilingActive)
        Print[{FrequencyHz},Format "FEM warning: earth too resistive for FEM domain sizing; results not qualified (f=%.17g Hz)"];
      EndIf
      If(FEMCutoff~{0} || FEMCutoff~{1})
        Print[{FrequencyHz},Format "FEM warning: exact transverse cutoff; the transverse problem is singular (f=%.17g Hz)"];
      EndIf
      If(FEMPmlFloorUsed)
        Print[{FrequencyHz},Format "PML sizing floor active (informational; f=%.17g Hz)"];
      EndIf
      InitSolution[Sys_FEM];
      Evaluate[$FEMFrequencyIndex = FrequencyIndex];
      Evaluate[$FEMFrequencyHz = FrequencyHz];
      SetFrequency[Sys_FEM, FrequencyHz];
      SetTimeStep[1];
      // GetDP time is an output-step identity, not the physical frequency.
      // The scan index prevents failures due to a time range. SetFrequency owns physics.
      SetTime[FrequencyIndex];
      Evaluate[$FEMFirstSolve = 1];
      If(Continued)
        Evaluate[$FEMDerivative = 0];
      EndIf
      For basis_slot In {0:#RequestedBases()-1}
        basis = RequestedBases(basis_slot);
        Evaluate[$FEMBasisTerminal = basis];
        Call FEMSolveBasis;
        PostOperation[FEMAppendRaw~{basis}];
        Evaluate[$FEMOutputEnd = GetWallClockTime[]];
        If(Continued)
          // FEMAppendRaw has written the column's outputs. The column's solution is the source of the
          // derivative, which then replaces it in the system. The drive of each terminal is zero while
          // GetDP generates the right-hand side.
          Evaluate[$FEMBasisTerminal = 0];
          Evaluate[$FEMDerivative = 1];
          GenerateRHSGroup[Sys_FEM, DomainMedia_Ele];
          SolveAgain[Sys_FEM];
          Evaluate[$FEMDerivative = 0];
          Evaluate[$FEMBasisTerminal = basis];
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
  { Name FEMFields; NameOfFormulation FEM_Helmholtz_2D; NameOfSystem Sys_FEM;
    PostQuantity {
      { Name voltage_gradient; Value { Term {
        [{d v}+Complex[0,omega[]]*{bt}]; In DomainMedia_Ele; Jacobian Plain;
      } } }
      For field_slot In {0:#RequestedBases()-1}
        field_basis = RequestedBases(field_slot);
        { Name ReVoltageLine~{field_basis}; Value { Integral {
          [Re[CompY[ComplexVectorField[XYZ[]]{100000+field_basis}]]];
          In MeasurementLines; Jacobian VoltageLine; Integration I2;
        } } }
        { Name ImVoltageLine~{field_basis}; Value { Integral {
          [Im[CompY[ComplexVectorField[XYZ[]]{100000+field_basis}]]];
          In MeasurementLines; Jacobian VoltageLine; Integration I2;
        } } }
      EndFor
      { Name ReZ; Value {
        Term { [-Re[({U}+gamma2[]*{V}) / UnitSource]]; In DomainCWithI; }
      }}
      { Name ImZ; Value {
        Term { [-Im[({U}+gamma2[]*{V}) / UnitSource]]; In DomainCWithI; }
      }}
      { Name ReP; Value {
        Term { [Re[{V} / UnitSource]]; In Terminals; }
      }}
      { Name ImP; Value {
        Term { [Im[{V} / UnitSource]]; In Terminals; }
      }}
    }
  }
}

// Expand output declarations only for the requested terminal columns.
For basis_slot In {0:#RequestedBases()-1}
  basis = RequestedBases(basis_slot);
  ColumnStem = Sprintf["getdp-f%04.0f-b%04.0f", FrequencyIndex, basis];
  RawZPath = StrCat[RawJobDirectory, "/", ColumnStem, "-Z.tsv"];
  RawScalarPath = StrCat[RawJobDirectory, "/", ColumnStem, "-Pscalar.tsv"];
  RawPPath = StrCat[RawJobDirectory, "/", ColumnStem, "-P.tsv"];
  RawDZPath = StrCat[RawJobDirectory, "/", ColumnStem, "-dZ.tsv"];
  RawDPPath = StrCat[RawJobDirectory, "/", ColumnStem, "-dP.tsv"];
  TimingPath = StrCat[RawJobDirectory, "/", ColumnStem, "-timing.tsv"];
  CompletePath = StrCat[RawJobDirectory, "/", ColumnStem, ".done"];
PostOperation {
  { Name FEMAppendRaw~{basis}; NameOfPostProcessing FEMFields;
    LastTimeStepOnly 1;
    Format Table;
    NoMesh 1;
    Operation {
      DeleteFile[RawZPath];
      DeleteFile[RawPPath];
      DeleteFile[RawScalarPath];
      Print[voltage_gradient, OnElementsOf VoltageSamplingElements, Format Gmsh,
        StoreInField 100000+basis, File "", NoMesh 0];
      For response_terminal In {1:NumTerminals}
        // Scalar potential is a diagnostic only. It is absent from P.
        Print[ReP, OnRegion Terminal~{response_terminal}, Format Table,
          File "", StoreInVariable $FEMScalarRe];
        Print[ImP, OnRegion Terminal~{response_terminal}, Format Table,
          File "", StoreInVariable $FEMScalarIm];
        Print[{$FEMFrequencyIndex,$FEMFrequencyHz,response_terminal,
            $FEMBasisTerminal,$FEMScalarRe,$FEMScalarIm},
          Format "%g	%.17g	%g	%g	%.17g	%.17g",
          File RawScalarPath, AppendToExistingFile 1];
        If(Continued)
          Print[{$FEMScalar~{response_terminal}~{basis} = Complex[$FEMScalarRe, $FEMScalarIm]},
            Format "%g", File ""];
        EndIf
        Print[ReZ, OnRegion Terminal~{response_terminal}, Format Table,
          File "", StoreInVariable $FEMRawRe];
        Print[ImZ, OnRegion Terminal~{response_terminal}, Format Table,
          File "", StoreInVariable $FEMRawIm];
        Print[{$FEMLongitudinalDrive = Complex[$FEMRawRe, $FEMRawIm]},
          Format "%g", File ""];

        Print[ReVoltageLine~{basis}[MeasurementLine~{response_terminal}], OnGlobal,
          File "", StoreInVariable $FEMLineRe];
        Print[ImVoltageLine~{basis}[MeasurementLine~{response_terminal}], OnGlobal,
          File "", StoreInVariable $FEMLineIm];
        Print[{$FEMFrequencyIndex, $FEMFrequencyHz, response_terminal,
            $FEMBasisTerminal,
            $FEMLineRe/UnitSource,
            $FEMLineIm/UnitSource},
          Format "%g	%.17g	%g	%g	%.17g	%.17g",
          File RawPPath, AppendToExistingFile 1];
        Print[{$FEMP~{response_terminal}~{basis} = Complex[$FEMLineRe/UnitSource, $FEMLineIm/UnitSource]},
          Format "%g", File ""];
        Print[{$FEMZ~{response_terminal}~{basis} = $FEMLongitudinalDrive + gamma2[]*$FEMP~{response_terminal}~{basis}},
          Format "%g", File ""];
        Print[{$FEMFrequencyIndex, $FEMFrequencyHz, response_terminal,
            $FEMBasisTerminal, Re[$FEMZ~{response_terminal}~{basis}], Im[$FEMZ~{response_terminal}~{basis}]},
          Format "%g	%.17g	%g	%g	%.17g	%.17g",
          File RawZPath, AppendToExistingFile 1];
      EndFor
    }
  }

}

If(Continued)
PostOperation {
  // The prints of FEMAppendRaw with the derivative in the solution. Its voltage gradient replaces the column's
  // in the stored field. The same line integrals then give dP/d(Gamma^2).
  { Name FEMAppendDerivative~{basis}; NameOfPostProcessing FEMFields;
    LastTimeStepOnly 1;
    Format Table;
    NoMesh 1;
    Operation {
      DeleteFile[RawDZPath];
      DeleteFile[RawDPPath];
      Print[voltage_gradient, OnElementsOf VoltageSamplingElements, Format Gmsh,
        StoreInField 100000+basis, File "", NoMesh 0];
      For response_terminal In {1:NumTerminals}
        Print[ReZ, OnRegion Terminal~{response_terminal}, Format Table,
          File "", StoreInVariable $FEMRawRe];
        Print[ImZ, OnRegion Terminal~{response_terminal}, Format Table,
          File "", StoreInVariable $FEMRawIm];
        Print[ReVoltageLine~{basis}[MeasurementLine~{response_terminal}], OnGlobal,
          File "", StoreInVariable $FEMLineRe];
        Print[ImVoltageLine~{basis}[MeasurementLine~{response_terminal}], OnGlobal,
          File "", StoreInVariable $FEMLineIm];
        Print[{$FEMFrequencyIndex, $FEMFrequencyHz, response_terminal,
            $FEMBasisTerminal,
            $FEMLineRe/UnitSource,
            $FEMLineIm/UnitSource},
          Format "%g	%.17g	%g	%g	%.17g	%.17g",
          File RawDPPath, AppendToExistingFile 1];
        Print[{$FEMDerivativeZ = Complex[$FEMRawRe, $FEMRawIm] - $FEMScalar~{response_terminal}~{basis}
            + $FEMP~{response_terminal}~{basis}
            + gamma2[]*Complex[$FEMLineRe/UnitSource, $FEMLineIm/UnitSource]},
          Format "%g", File ""];
        Print[{$FEMFrequencyIndex, $FEMFrequencyHz, response_terminal,
            $FEMBasisTerminal, Re[$FEMDerivativeZ], Im[$FEMDerivativeZ]},
          Format "%g	%.17g	%g	%g	%.17g	%.17g",
          File RawDZPath, AppendToExistingFile 1];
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
      Print[{$FEMFrequencyIndex, $FEMBasisTerminal,
          $FEMAssemblyStart - $FEMConstraintStart,
          $FEMSolveStart - $FEMAssemblyStart,
          $FEMOutputStart - $FEMSolveStart,
          $FEMOutputEnd - $FEMOutputStart, $FEMFirstSolve},
        Format "%g	%g	%.17g	%.17g	%.17g	%.17g	%g",
        File TimingPath];
      // Written last, after the raw outputs have closed.
      Print[{3, $FEMFrequencyIndex, $FEMFrequencyHz, $FEMBasisTerminal,
          NumTerminals},
        Format "%g	%g	%.17g	%g	%g", File CompletePath];
    }
  }
}
EndFor
