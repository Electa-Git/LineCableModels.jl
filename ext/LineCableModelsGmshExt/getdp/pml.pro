// Finite Cartesian coordinate stretching for exp(+j omega t). Physical scalar
// materials remain defined by nu, mu, sigma, epsilon and se. The same side
// stretch is used in both media so the interface between air and earth stays matched.
Function {
  pmlX[] = (Fabs[X[]-Xcenter] > DomainHalfwidth) ?
    (Fabs[X[]-Xcenter]-DomainHalfwidth)/PmlSideThickness : 0.;
  pmlY[] = (Y[] > DomainHalfwidth) ?
    (Y[]-DomainHalfwidth)/PmlTopThickness :
    ((Y[] < -DomainHalfwidth) ? (-Y[]-DomainHalfwidth)/PmlBottomThickness : 0.);
  // Real stretching also damps evanescent modes. The negative imaginary
  // part damps outgoing propagating waves for the positive-time phasor.
  // Delay propagating-wave absorption until the outer PML to keep the
  // quasi-static near-interface field predominantly on a real coordinate.
  // A turned layer has one complex direction: 1 + S x^3 (cos - j sin).
  // Each medium's half of the side layer has its own stretch (parameters.pro): the shared one unless the
  // wavenumbers of air and earth are nearly opposite.
  pmlSx[] = 1. + (Y[] >= 0. ?
    PmlSideStrength~{0}*(PmlSideTurned ?
      Complex[PmlSideCos~{0}*pmlX[]^3, -PmlSideSin~{0}*pmlX[]^3] :
      Complex[pmlX[]^3, -(9./4.)*PmlSideEta*pmlX[]^8]) :
    PmlSideStrength~{1}*(PmlSideTurned ?
      Complex[PmlSideCos~{1}*pmlX[]^3, -PmlSideSin~{1}*pmlX[]^3] :
      Complex[pmlX[]^3, -(9./4.)*PmlSideEta*pmlX[]^8]));
  pmlSy[] = 1. + (Y[] >= 0. ?
    PmlTopStrength*(PmlTopTurned ?
      Complex[PmlTopCos*pmlY[]^3, -PmlTopSin*pmlY[]^3] :
      Complex[pmlY[]^3, -(9./4.)*PmlTopEta*pmlY[]^8]) :
    PmlBottomStrength*(PmlBottomTurned ?
      Complex[PmlBottomCos*pmlY[]^3, -PmlBottomSin*pmlY[]^3] :
      Complex[pmlY[]^3, -(9./4.)*PmlBottomEta*pmlY[]^8]));
  pmlD[] = pmlSx[]*pmlSy[];
  // Native registers evaluate each stretch once within each tensor expression.
  pmlT[] = TensorDiag[(pmlSy[]#1)/(pmlSx[]#0), #0/#1, #0*#1];
  pmlInvT[] = TensorDiag[(pmlSx[]#0)/(pmlSy[]#1), #1/#0, 1./(#0*#1)];
  pmlInvS[] = TensorDiag[1./pmlSx[], 1./pmlSy[], 1.];
  pmlBToPhysical[] = TensorDiag[pmlSx[]/pmlD[], pmlSy[]/pmlD[], 1./pmlD[]];
  nuPml[All] = nu[]*pmlInvT[];
  sePml[All] = se[]*pmlT[];
  seZ[All] = se[]*pmlD[];
  // The coordinate stretch is exactly identity in every physical material.
  nuPml[#{Air, Earth, ConductorMaterialRegions, PassiveMaterialRegions}] = nu[]*TensorDiag[1.,1.,1.];
  sePml[#{Air, Earth, ConductorMaterialRegions, PassiveMaterialRegions}] = se[]*TensorDiag[1.,1.,1.];
  seZ[#{Air, Earth, ConductorMaterialRegions, PassiveMaterialRegions}] = se[];
}
