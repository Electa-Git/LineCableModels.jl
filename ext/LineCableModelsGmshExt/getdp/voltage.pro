// The voltage of a terminal is the integral of the corrected transverse field E + grad(p) from infinite depth to
// its metal. P is that integral per unit current [ohm m].
//
// The path is the measurement line of the terminal. Outside the cables the line is the vertical through the middle
// of the outline of the cable of the terminal. It starts on the outer boundary of the bottom layer, at infinite
// depth, up to the point where it enters that cable. A conductor that floats in the field of the earth is polarized
// by it, and the voltage between that conductor and a point under it changes in the first order with the abscissa
// of the point. On the vertical through the center of a round conductor the field of the polarization has no
// component along the line, and the integral is the voltage that the theory of thin wires gives the conductor.
//
// The line is a chain of edges of the mesh. Outside the cables (geometry.geo) it runs through the bottom layer, the
// earth, the charge patches and the air. It runs up to the point where it enters a cable, and from each point where
// it leaves a cable to the next point where it enters one. Inside the cables (physical.geo) it is a chain of curves
// of the cables, from each point where it enters a cable to the point where it leaves it, and from the last to the
// metal of the terminal. On the contour of a terminal b vanishes and v and p have one coefficient each, so that E +
// grad(p) has no component along it. The chain crosses a metal from any point of its contour to any other.
//
// On an edge the tangential components of b, of grad(v) and of grad(p) are those of the functions of the edge and of
// its nodes, the same in every element that shares the edge. In the coordinate u of a second-order edge, from -1 to 1,
// that of b is constant and those of the gradients are linear, but for the gradients of the third order. The integral of
// the latter along an edge is zero, and El leaves them out. Normal[] is the normal of the chord between the ends of the
// edge. A curved edge has that normal at u = 0 alone, wherever its middle node lies. The rule of one point at u = 0
// (integration.pro) integrates a linear component exactly. The integral is that of the discrete field itself.
// The circulation part b of E = b + grad(v) has the voltage of the earth and, at high frequency, of the air, so that
// no potential gives it. Under the tree gauge b on an edge of the co-tree is the circulation of E around the loop that
// the edge closes in the tree, and that loop can enclose the field of the earth. Across an insulation, the integral
// of b is then a part of the mutual voltages of the terminals. No difference of v + p between two points replaces
// the integral, inside the cables as outside.
//
// A curve of the mesh has the sense from its first point to its last. MeasurementAlong of a terminal contains the
// curves of its line in the sense of the line, MeasurementAgainst those in the other sense (helmholtz.pro), and the
// sign FEMSense turns each integrand to the sense of the line.

Jacobian { { Name VoltageLine; Case { { Region All; Jacobian Sur; } } } }

Function {
  For t In {1:NumTerminals}
    FEMSense[MeasurementAlong~{t}] = 1.;
    FEMSense[MeasurementAgainst~{t}] = -1.;
  EndFor
}

PostProcessing {
  { Name FEMFields; NameOfFormulation ChargeCorrection; NameOfSystem Correct;
    PostQuantity {
      { Name voltage; Value { Integral { [FEMSense[]*({El}+{d p})*(Vector[0,0,1] /\ Normal[])];
        In MeasurementLines; Jacobian VoltageLine; Integration I2; } } }
    }
  }
}
