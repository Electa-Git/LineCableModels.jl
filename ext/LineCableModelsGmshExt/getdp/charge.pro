// The correction of the transverse field for its residual of Gauss's law.
//
// Outside the charge patches the edge functions represent the gradient of the potential to the first order, and
// the discrete field E of helmholtz.pro leaves a residual in the equation of the charge, s y_z a - div(y E) = 0.
// The scalar p solves the Helmholtz problem that this residual drives, with the mass y_z (s mu y - q), and the
// corrected field is E + grad(p). The exact solution has p = 0 at every Gamma. All the metal of a terminal has one
// coefficient of p, its correcting voltage D. The outlines of a group of cables in contact have one coefficient of
// p, as they have one potential in E. A coefficient at each of their nodes would restore the current of each
// node and undo that potential.

FunctionSpace {
  { Name Hgrad_defect; Type Form0;
    BasisFunction {
      { Name sn; NameOfCoef dn; Function BF_Node; Support EvaluationMedia;
        Entity NodesOf[DomainMedia_Ele, Not {Terminals, Contacts}]; }
      { Name sf; NameOfCoef df; Function BF_GroupOfNodes; Support EvaluationMedia;
        Entity GroupsOfNodesOf[Terminals]; }
      { Name sk; NameOfCoef dk; Function BF_GroupOfNodes; Support EvaluationMedia;
        Entity GroupsOfNodesOf[Contacts]; }
    }
    GlobalQuantity { { Name D; Type AliasOf; NameOfCoef df; } }
    Constraint {
      { NameOfCoef dn; EntityType NodesOf; NameOfConstraint FEMScalarPotential; }
    }
  }
}

Formulation {
  { Name ChargeCorrection; Type FemEquation;
    Quantity {
      { Name a; Type Local; NameOfSpace Hcurl_a_FEM_2D; }
      { Name ur; Type Local; NameOfSpace Hregion_u_FEM_2D; }
      { Name U; Type Global; NameOfSpace Hregion_u_FEM_2D [U]; }
      { Name E; Type Local; NameOfSpace Hcurl_E; }
      { Name b; Type Local; NameOfSpace Hcurl_E[circulation]; }
      { Name V; Type Global; NameOfSpace Hcurl_E[V]; }
      { Name p; Type Local; NameOfSpace Hgrad_defect; }
      { Name D; Type Global; NameOfSpace Hgrad_defect [D]; }
    }
    Equation {
      Galerkin { [sePml[] * Dof{d p}, {d p}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [seZ[]*(Complex[0,omega[]]*se[]/nu[]-gamma2[])*Dof{p}, {p}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [sePml[] * {E}, {d p}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      Galerkin { [Complex[0,omega[]]*seZ[]*({a}*Vector[0,0,1]), {p}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      GlobalTerm { [-FEMTerminalDrive[], {D}]; In DomainCWithI; }
      If(Continued)
      // The derivative of the mass in Gamma^2, on the right-hand side while GetDP generates the derivative.
      Galerkin { [-$FEMDerivative*seZ[]*{p}, {p}]; In DomainMedia_Ele; Jacobian Vol; Integration I1; }
      EndIf
    }
  }
}
