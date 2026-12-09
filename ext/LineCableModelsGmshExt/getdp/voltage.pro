// The voltage of a terminal is the integral of the corrected transverse field E + grad(p) along its measurement
// line. The line starts on the outer boundary of the bottom layer, at infinite depth, and ends in the metal of the
// terminal. P is that integral per unit current [ohm m].
//
// With E = b + grad(v), the integral has two forms, equal in exact arithmetic. parameters.pro gives one of them to
// each terminal.
//
// The integral of the field. GetDP evaluates E + grad(p) at the points of the line's rule, each in the element of
// the two-dimensional mesh that contains it.
//
// The potential of the metal. grad(v) and grad(p) are exact differentials, zero on the outer boundary: their
// integrals are the potential V and the correcting voltage D of the terminal. The line integrates b alone. A mass
// projection copies b to a space of its own on the surfaces that the lines cross, and the trace of that copy on
// the line, which lies in the two-dimensional mesh without sharing its nodes, gives one coefficient M per line.

Jacobian { { Name VoltageLine; Case { { Region All; Jacobian Sur; } } } }

If(FEMTracedTerminals)
FunctionSpace {
  // One coefficient per line, the integral of b along it.
  { Name Hreceiver; Type Scalar;
    BasisFunction { { Name sr; NameOfCoef mr; Function BF_Region;
      Support TracedLines; Entity TracedLines; } }
    GlobalQuantity { { Name M; Type AliasOf; NameOfCoef mr; } }
  }
  // The copy of b has the edge functions and the interior circulation functions of Hcurl_E.
  { Name HreadE; Type Form1; BasisFunction {
      { Name se; NameOfCoef be; Function BF_Edge;
        Support EvaluationMedia; Entity EdgesOf[DomainMedia_Ele]; }
      { Name sfa; NameOfCoef bfa; Function BF_Edge_3F_a;
        Support EvaluationMedia; Entity FacetsOf[DomainMedia_Ele, Not PassiveMaterialRegions]; }
      { Name sfb; NameOfCoef bfb; Function BF_Edge_3F_b;
        Support EvaluationMedia; Entity FacetsOf[DomainMedia_Ele, Not PassiveMaterialRegions]; }
  } }
}

Formulation { { Name CopyField; Type FemEquation; Quantity {
    { Name e; Type Local; NameOfSpace HreadE; }
    { Name E; Type Local; NameOfSpace Hcurl_E[circulation]; }
    { Name m; Type Local; NameOfSpace Hreceiver; }
    { Name M; Type Global; NameOfSpace Hreceiver[M]; }
  } Equation {
    Galerkin { [Dof{e},{e}]; In ReceiverMedia; Jacobian Vol; Integration I1; }
    Galerkin { [-{E},{e}]; In ReceiverMedia; Jacobian Vol; Integration I1; }
    GlobalTerm { [Dof{M},{M}]; In TracedLines; }
    // M - integral(b_y) = 0 along the line, which runs upward. The trace stands on the left-hand side.
    Galerkin { [Trace[Vector[0,-1,0]*Dof{e},ReceiverSearch],{m}];
      In TracedLines; Jacobian VoltageLine; Integration TracedLine; }
} } }
EndIf

PostProcessing {
  { Name FEMFields; NameOfFormulation ChargeCorrection; NameOfSystem Correct;
    PostQuantity {
      { Name voltage; Value { Integral {
        [CompY[{E}[XYZ[],2]+{d p}[XYZ[],2]]];
        In MeasurementLines; Jacobian VoltageLine; Integration I2;
      } } }
    }
  }
If(FEMTracedTerminals)
  { Name FEMTraced; NameOfFormulation CopyField; NameOfSystem Copied;
    PostQuantity {
      { Name circulation; Value { Term { [{M}]; In TracedLines; } } }
    }
  }
EndIf
}
