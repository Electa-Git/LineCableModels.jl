// Maxwell's equations for exp(j omega t - Gamma z), with s = j omega and q = Gamma^2.
//
// The unknowns are the axial potential a, the axial drive U of each terminal and the normalized transverse field
// E = b + grad(v). The axial unknown is a0 = a - q v/s, and the drive of the metal is U0 = w + q V. The transverse
// field and both axial quantities have finite limits at q = 0, and no term divides by Gamma.
//
// The earth outside the charge patches of the cables conducts, and the edge functions of E carry its whole field
// there. In the air, in the dielectrics of the cables and in the charge patch around each cable in the earth, a
// tree gauge takes the gradients out of the edge functions, and the nodal functions of v carry them. All the metal
// of a terminal has one coefficient of v, its potential V.
//
// The current imposed on a terminal is the source of the axial equation and gives the normalized leakage current.
// The axial flux tests the whole transverse field, gradients included, so that the right-hand side does not depend
// on the tree of the gauge. The axial equation has the finite admittivity of the metal.
//
// Z = -U0/I + q P [ohm/m], where P [ohm m] is the voltage of a terminal per unit current (voltage.pro), from the
// field corrected for its residual of Gauss's law (charge.pro). At a prescribed q = 0 the axial equations have no
// transverse unknown: the axial block is factored first and the transverse block after it. At a finite q the two
// are one system.
//
// Continued = 1 holds the mesh and the transverse wavenumbers of the command line. The system is A(q) x = f, and
// the derivative x' = dx/dq of each column obeys A x' = -A' x on the factors of the column. The output derivative
// is Z' = -U0'/I + P + q P'.
//
// G. Ciuprina and R. V. Sabariego, Electric circuit element boundary conditions for electromagneto-quasistatic and
// full wave models in A, phi potentials and their finite element implementation, J. Math. Ind. 14, 27 (2024),
// Sec. 4 and Appendix B. https://doi.org/10.1186/s13362-024-00165-6
// The paper gives the equations in A and phi with their terminal conditions. The longitudinal reduction, the
// normalized field and the vertical voltage path are of this package.

FiniteGamma = GammaRe != 0. || GammaIm != 0.;

Group {
  Air = Region[{AIR_EM}];
  Earth = Region[{EARTH_EM}];
  AirPml = Region[{AIR_PML}];
  EarthPml = Region[{EARTH_PML}];
  Terminals = Region[{}];
  TerminalContours = Region[{}];
  // The measurement line of each terminal, edges of the mesh, and all of them (voltage.pro). Its curves inside the
  // cables that run against it are a region of their own.
  MeasurementLines = Region[{}];

  For t In {1:NumTerminals}
    Terminal~{t} = Region[{(TERMINAL + t - 1)}];
    TerminalContour~{t} = Region[{(TERMINAL_CONTOUR + t - 1)}];
    MeasurementAlong~{t} = Region[{(MEASUREMENT_LINE + 2*t - 2)}];
    MeasurementAgainst~{t} = Region[{(MEASUREMENT_LINE + 2*t - 1)}];
    MeasurementLine~{t} = Region[{MeasurementAlong~{t}, MeasurementAgainst~{t}}];
    MeasurementLines += Region[{MeasurementLine~{t}}];
    Terminals += Region[{Terminal~{t}}];
    TerminalContours += Region[{TerminalContour~{t}}];
  EndFor
  // The outlines of the buried cables in contact around a pocket of earth, one region per group of such cables.
  // The first cable of a group gives its number. A cable around no pocket has no such region.
  Contacts = Region[{}];
  For k In {1:NumCables}
    Contacts += Region[{(CONTACT + k - 1)}];
  EndFor
  Sur_Dirichlet_Mag = Region[{OUTBND_EM}];
  Sur_Dirichlet_Ele = Region[{OUTBND_EM}];
  // Complete the gauge tree on every conductor and outer boundary with prescribed bt circulation.
  // Omitting the electrode contours would constrain physical loop degrees of
  // freedom also to the potential gauge.
  GaugeBoundary = Region[{Sur_Dirichlet_Mag, TerminalContours, Contacts}];
}

Include "materials.pro";
Group {
  // Conductors act as equipotential electrodes. Electric fields use the media outside metal.
  DomainMedia_Ele = Region[{Air, AirPml, Earth, EarthPml, PassiveMaterialRegions}];
}

FEMBuried = 0;
For cable In {0:NumCables-1}
  If(CableY(cable)<0) FEMBuried = 1; EndIf
EndFor
Group {
  // The media where the gradients have their own functions: the air, the dielectrics of the cables and the charge
  // patches of the earth.
  ChargeMedia = Region[{DomainCC,CHARGE_EARTH}];
  // The earth whose edge functions represent the whole field.
  ConductingEarth = Region[{DIRECT_EARTH,EarthPml}];
  // The edges of the measurement lines are in the support of the fields that the voltage reads (voltage.pro).
  EvaluationMedia = Region[{Domain_Mag,Terminals,CHARGE_EARTH,DIRECT_EARTH,DOMAIN_PML,PASSIVE_CABLE,METAL,MeasurementLines}];
  ExcitationRegions = Region[{DomainMedia_Ele,Terminals}];
  // The earth whose functions are of the third order: the wave of a buried cable crosses it.
  If(FEMBuried)
    PhaseEarth = Region[{DIRECT_EARTH}];
  Else
    PhaseEarth = Region[{}];
  EndIf
  ChargeBoundary = Region[{CHARGE_BOUNDARY,TerminalContours,Contacts}];
}

Function {
  nu[#{Air, AirPml}] = 1. / FEMMediumMu(0);
  se[#{Air, AirPml}] = Complex[FEMMediumYRe(0), FEMMediumYIm(0)];

  nu[#{Earth, EarthPml}] = 1. / FEMMediumMu(1);
  se[#{Earth, EarthPml}] = Complex[FEMMediumYRe(1), FEMMediumYIm(1)];

  omega[] = FEMOmega;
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
  // The tree of the gauge in the charge media. It is complete on the boundary curves of those media and on the
  // contours of the terminals, where the circulation of b is prescribed.
  { Name ChargeTree; Type Assign; Case {
    { Region ChargeMedia; SubRegion ChargeBoundary; Value 0.; }
  } }

  { Name FEMMagneticVectorPotential;
    Case {
      { Region Sur_Dirichlet_Mag; Value 0.; }
    }
  }
  { Name FEMTransverseBoundary; Type Assign;
    Case { { Region Sur_Dirichlet_Mag; Value 0.; }
           { Region TerminalContours; Value 0.; }
           { Region Contacts; Value 0.; } }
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

FunctionSpace {
  // The axial potential, continuous across the contours of the conductors. The perpendicular edge function takes
  // the six nodes of a curved triangle and the nine of a second-order quadrangle. In the earth of a buried cable it
  // has also the functions of the third order, of the faces and of the edges: the phase of the outgoing wave
  // accumulates over the wavelengths that it crosses inside the layout.
  { Name Hcurl_a_FEM_2D; Type Form1P;
    BasisFunction {
      { Name se; NameOfCoef ae; Function BF_PerpendicularEdge;
        Support Domain_Mag; Entity NodesOf[All]; }
      { Name sf3; NameOfCoef af3; Function BF_PerpendicularEdge_3F;
        Support Earth; Entity FacetsOf[PhaseEarth]; }
      { Name se3; NameOfCoef ae3; Function BF_PerpendicularEdge_3E;
        Support Earth; Entity EdgesOf[PhaseEarth, Not {CHARGE_EARTH,Air,EarthPml,Terminals,PassiveMaterialRegions}]; }
    }
    Constraint {
      { NameOfCoef ae; EntityType NodesOf;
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
  // The space of the transverse field has the edge functions of b and the gradients of the nodal functions of v.
  { Name Hcurl_E; Type Form1;
    BasisFunction {
      // The functions of b, sec, se, sfa and sfb, are the first of the space: voltage.pro reads them by those places.
      { Name sec; NameOfCoef bc; Function BF_Edge;
        Support EvaluationMedia; Entity EdgesOf[ChargeMedia, Not ConductingEarth]; }
      { Name se; NameOfCoef be; Function BF_Edge;
        Support EvaluationMedia; Entity EdgesOf[ConductingEarth]; }
      // Interior circulation functions complete the rotational part of the element.
      { Name sfa; NameOfCoef bfa; Function BF_Edge_3F_a;
        Support EvaluationMedia; Entity FacetsOf[DomainMedia_Ele, Not PassiveMaterialRegions]; }
      { Name sfb; NameOfCoef bfb; Function BF_Edge_3F_b;
        Support EvaluationMedia; Entity FacetsOf[DomainMedia_Ele, Not PassiveMaterialRegions]; }
      If(PmlQuadrangles)
      // Tensor-product quadratic interior degree of the mapped element.
      { Name sq; NameOfCoef vq; Function BF_GradNode_2F;
        Support EvaluationMedia; Entity FacetsOf[EarthPml]; }
      EndIf
      // Where the axial potential is of the third order, the gradient has the functions of that order, of the faces
      // and of the edges: the vector field is then complete to the second order.
      { Name sf3; NameOfCoef vf3; Function BF_GradNode_3F;
        Support EvaluationMedia; Entity FacetsOf[PhaseEarth]; }
      { Name se3; NameOfCoef ve3; Function BF_GradNode_3E;
        Support EvaluationMedia; Entity EdgesOf[PhaseEarth, Not {CHARGE_EARTH,Air,EarthPml,Terminals,PassiveMaterialRegions}]; }
      { Name sn; NameOfCoef vn; Function BF_GradNode; Support EvaluationMedia; Entity NodesOf[ChargeMedia, Not {ConductingEarth,Terminals,Contacts}]; }
      // All the metal of a terminal has the coefficient vf.
      { Name sf; NameOfCoef vf; Function BF_GradGroupOfNodes; Support EvaluationMedia; Entity GroupsOfNodesOf[Terminals]; }
      // Jackets in contact close a pocket of earth that joins the earth outside at the contact points alone. The
      // current of the pocket has no path of finite width there. The outlines of the cables of one group have one
      // potential, as under a conducting film on the jackets. The pocket then has the potential of the earth
      // around the group.
      { Name sk; NameOfCoef vk; Function BF_GradGroupOfNodes;
        Support EvaluationMedia; Entity GroupsOfNodesOf[Contacts]; }
      { Name sn2; NameOfCoef vn2; Function BF_GradNode_2E;
        Support EvaluationMedia; Entity EdgesOf[ConductingEarth, Not Terminals]; }
    }
    GlobalQuantity { { Name V; Type AliasOf; NameOfCoef vf; } }
    SubSpace {
      { Name circulation; NameOfBasisFunction {sec,se,sfa,sfb}; }
    }
    Constraint {
      { NameOfCoef bc; EntityType EdgesOf; NameOfConstraint FEMTransverseBoundary; }
      { NameOfCoef bc; EntityType EdgesOfTreeIn; EntitySubType StartingOn; NameOfConstraint ChargeTree; }
      { NameOfCoef be; EntityType EdgesOf;
        NameOfConstraint FEMTransverseBoundary; }
      { NameOfCoef vn; EntityType NodesOf; NameOfConstraint FEMScalarPotential; }
      { NameOfCoef vn2; EntityType EdgesOf; NameOfConstraint FEMScalarPotential; }
    }
  }
}

// The axial equations lose their transverse trial functions identically at Γ²=0.
// Factor that triangular system in two blocks for a prescribed zero Γ. A finite
// Γ or a continued solve retains their coupling and its derivative.
If(FiniteGamma || Continued)
Formulation {
  { Name FEM_Helmholtz_2D; Type FemEquation;
    Quantity {
      { Name a; Type Local; NameOfSpace Hcurl_a_FEM_2D; }
      { Name ur; Type Local; NameOfSpace Hregion_u_FEM_2D; }
      { Name U; Type Global; NameOfSpace Hregion_u_FEM_2D [U]; }
      { Name E; Type Local; NameOfSpace Hcurl_E; }
      { Name b; Type Local; NameOfSpace Hcurl_E[circulation]; }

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
        In Domain_Mag; Jacobian Vol; Integration CubicMass; }
      Galerkin { [seZ[] * Dof{ur}, {a}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * seZ[] * Dof{a}, {ur}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }
      Galerkin { [seZ[] * Dof{ur}, {ur}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }

      GlobalTerm { [FEMTerminalDrive[], {U}]; In DomainCWithI; }
      Galerkin { [nuPml[] * Dof{d b}, {d b}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * sePml[] * Dof{E}, {E}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      If(FiniteGamma)
      Galerkin { [-gamma2[]/Complex[0,omega[]] * nuPml[] * (Vector[0,0,1] /\ Dof{E}), {d a}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [gamma2[] * (Vector[0,0,1] /\ (nuPml[] * (Vector[0,0,1] /\ Dof{E}))), {E}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
      Galerkin { [-Complex[0,omega[]] * (Vector[0,0,1] /\ (nuPml[] * Dof{d a})), {E}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      If(Continued)
      // The derivative has the right-hand side -A' x: the two terms in Gamma^2 above with gamma2[] -> 1 and Dof{E}
      // -> the column's solution {E}. GetDP moves a term without Dof to the right-hand side with a minus.
      // $FEMDerivative is 1 only while GetDP generates that right-hand side.
      Galerkin { [-$FEMDerivative * nuPml[]/Complex[0,omega[]] * (Vector[0,0,1] /\ {E}), {d a}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [$FEMDerivative * (Vector[0,0,1] /\ (nuPml[] * (Vector[0,0,1] /\ {E}))), {E}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
    }
  }
}

Else
Formulation {
  // Divide current tests by s and multiply charge tests by s. At
  // prescribed zero propagation constant this makes each diagonal
  // Galerkin block complex symmetric, including the stretched tensors.
  { Name Magnetic; Type FemEquation;
    Quantity {
      { Name a; Type Local; NameOfSpace Hcurl_a_FEM_2D; }
      { Name ur; Type Local; NameOfSpace Hregion_u_FEM_2D; }
      { Name U; Type Global; NameOfSpace Hregion_u_FEM_2D [U]; }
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
        In Domain_Mag; Jacobian Vol; Integration CubicMass; }
      Galerkin { [seZ[] * Dof{ur}, {a}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }
      Galerkin { [seZ[] * Dof{a}, {ur}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }
      Galerkin { [seZ[]/Complex[0,omega[]] * Dof{ur}, {ur}];
        In ConductorMaterialRegions; Jacobian Vol; Integration I1; }

      GlobalTerm { [FEMTerminalDrive[]/Complex[0,omega[]], {U}]; In DomainCWithI; }
    }
  }
  { Name FEM_Helmholtz_2D; Type FemEquation;
    Quantity {
      { Name a; Type Local; NameOfSpace Hcurl_a_FEM_2D; }
      { Name ur; Type Local; NameOfSpace Hregion_u_FEM_2D; }
      { Name U; Type Global; NameOfSpace Hregion_u_FEM_2D [U]; }
      { Name E; Type Local; NameOfSpace Hcurl_E; }
      { Name b; Type Local; NameOfSpace Hcurl_E[circulation]; }

    }
    Equation {
      Galerkin { [nuPml[] * Dof{d b}, {d b}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]] * sePml[] * Dof{E}, {E}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [-Complex[0,omega[]] * (Vector[0,0,1] /\ (nuPml[] * {d a})), {E}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
    }
  }
}

EndIf
