// Unbounded Cartesian coordinate stretching for exp(+j omega t). Physical scalar
// materials remain defined by nu and se.
Function {
  pmlX[] = (Fabs[X[]-Xcenter] > DomainHalfwidth) ?
    (Fabs[X[]-Xcenter]-DomainHalfwidth)/PmlSideThickness : 0.;
  pmlY[] = (Y[] > DomainHalfwidth) ?
    (Y[]-DomainHalfwidth)/PmlTopThickness :
    ((Y[] < -DomainHalfwidth) ? (-Y[]-DomainHalfwidth)/PmlBottomThickness : 0.);
  // The stretch s(u) = 1 + S e^(-j phi) u^3/(1-u) of each layer, whose integral diverges at the wall
  // (parameters.pro): the layer maps the whole exterior. Each medium's half of the side layer has its own stretch,
  // the same one unless the directions of air and earth spread too far for one.
  pmlSx[] = 1. + (Y[] >= 0. ?
    PmlSideStrength~{0}*Complex[PmlSideCos~{0},-PmlSideSin~{0}] :
    PmlSideStrength~{1}*Complex[PmlSideCos~{1},-PmlSideSin~{1}])*pmlX[]^3/(1.-pmlX[]);
  pmlSy[] = 1. + (Y[] >= 0. ?
    PmlTopStrength*Complex[PmlTopCos,-PmlTopSin] :
    PmlBottomStrength*Complex[PmlBottomCos,-PmlBottomSin])*pmlY[]^3/(1.-pmlY[]);
  pmlD[] = pmlSx[]*pmlSy[];
  // Native registers evaluate each stretch once within each tensor expression.
  pmlT[] = TensorDiag[(pmlSy[]#1)/(pmlSx[]#0), #0/#1, #0*#1];
  pmlInvT[] = TensorDiag[(pmlSx[]#0)/(pmlSy[]#1), #1/#0, 1./(#0*#1)];
  nuPml[All] = nu[]*pmlInvT[];
  sePml[All] = se[]*pmlT[];
  seZ[All] = se[]*pmlD[];
  // The coordinate stretch is exactly identity in every physical material.
  nuPml[#{Air, Earth, ConductorMaterialRegions, PassiveMaterialRegions}] = nu[]*TensorDiag[1.,1.,1.];
  sePml[#{Air, Earth, ConductorMaterialRegions, PassiveMaterialRegions}] = se[]*TensorDiag[1.,1.,1.];
  seZ[#{Air, Earth, ConductorMaterialRegions, PassiveMaterialRegions}] = se[];
}
