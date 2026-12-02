// Shared real constants for exp(j omega t - Gamma z). Both native parsers
// evaluate these expressions. Julia supplies physical inputs and controls, each within its range.
// Size of the measurement lines relative to the exterior. No conductor-interior size law.
MeasurementLineSizeFactor = .25;
// The command line of a process gives its sample. FrequencyHz is the frequency [Hz]. GammaRe and GammaIm are the
// real and the imaginary part of the longitudinal wavenumber [1/m]. EarthSigma [S/m], EarthEpsR and EarthMuR are
// the conductivity, the relative permittivity and the relative permeability of the equivalent earth.
// SampleIndex labels the output files.

// KappaRe_0, KappaIm_0, KappaRe_1 and KappaIm_1 are the transverse wavenumbers of the air and of the earth [1/m].
// The native files continue a sample that gives them.
Continued = Exists(KappaRe_0);

// Geometry arithmetic and numerical sizing are native responsibilities.
FEMOmega = 2*Pi*FrequencyHz;
// The constitutive law of each material group, by its name in the formulation. Its file gives the admittivity
// of the group [S/m] at the frequency from the properties of the material. Both parsers read it.
For material In {1:NumMaterialRegions}
  Include StrCat["constitutive/", MaterialConstitutive~{material}, ".pro"];
  MaterialMu~{material} = Mu0*MaterialMuR(material-1);
EndFor
FEMLayoutRadius = 0;
For cable In {0:NumCables-1}
  FEMLayoutRadius = Max[FEMLayoutRadius,2*Sqrt[(CableX(cable)-Xcenter)^2+CableY(cable)^2]+CableRadius(cable)];
  For other In {cable+1:NumCables-1}
    FEMLayoutRadius = Max[FEMLayoutRadius,2*Sqrt[(CableX(cable)-CableX(other))^2+(CableY(cable)-CableY(other))^2]];
  EndFor
EndFor
FEMLayers() = {PmlSideLayers,PmlTopLayers,PmlBottomLayers};

FEMMediumYRe() = {AirSigma, EarthSigma};
FEMMediumYIm() = {FEMOmega*(Eps0*AirEpsR), FEMOmega*(Eps0*EarthEpsR)};
FEMMediumMu() = {Mu0*AirMuR, Mu0*EarthMuR};
// Crash guard: cap finite-PML strengths at ten times the Gamma=0 calibration.
// This sizing floor does not qualify near-cutoff conductance or change q^2.
PmlSizingFloor = 0.1;
For medium In {0:1}
  FEMBaseRe = -FEMOmega*FEMMediumMu(medium)*FEMMediumYIm(medium);
  FEMBaseIm = FEMOmega*FEMMediumMu(medium)*FEMMediumYRe(medium);
  FEMBaseAbs = Sqrt[FEMBaseRe^2+FEMBaseIm^2];
  FEMBaseB~{medium} = Sqrt[(FEMBaseAbs-FEMBaseRe)/2];
  FEMBaseA~{medium} = FEMBaseIm/(2*FEMBaseB~{medium});
  // Continued: the transverse wavenumber of the medium at the point of the solve, as the command line gives it.
  // Otherwise the wavenumber of the prescribed Gamma.
  If(Continued)
    FEMKappaA~{medium} = KappaRe~{medium};
    FEMKappaB~{medium} = KappaIm~{medium};
  Else
    FEMKappaDRe = FEMBaseRe-GammaRe^2+GammaIm^2;
    FEMKappaDIm = FEMBaseIm-2*GammaRe*GammaIm;
    FEMKappaDAbs = Sqrt[FEMKappaDRe^2+FEMKappaDIm^2];
    // Compute the larger root component directly, then obtain the smaller
    // component from 2*a*b = Im(q^2), avoiding cancellation near an axis.
    If(FEMKappaDRe >= 0)
      FEMKappaA~{medium} = Sqrt[(FEMKappaDAbs+FEMKappaDRe)/2];
      If(FEMKappaA~{medium} == 0)
        FEMKappaB~{medium} = 0;
      Else
        FEMKappaB~{medium} = FEMKappaDIm/(2*FEMKappaA~{medium});
      EndIf
    Else
      FEMKappaB~{medium} = Sqrt[(FEMKappaDAbs-FEMKappaDRe)/2];
      // This stable component evaluation initially gives Im(q) >= 0.
      FEMKappaA~{medium} = FEMKappaDIm/(2*FEMKappaB~{medium});
    EndIf
    // Faster prescribed waves use Im(q) >= 0. Otherwise use Re(q) >= 0.
    // Re(q^2) alone cannot distinguish radiation from a slow lossy wave.
    If((GammaIm < FEMBaseB~{medium} && FEMKappaB~{medium} < 0) || (GammaIm >= FEMBaseB~{medium} && FEMKappaA~{medium} < 0))
      FEMKappaA~{medium} = -FEMKappaA~{medium};
      FEMKappaB~{medium} = -FEMKappaB~{medium};
    EndIf
  EndIf
  FEMPmlNeed~{medium} = 0;
  If(FEMKappaB~{medium} > 0)
    FEMPmlNeed~{medium} = Min[1,Max[0,(FEMKappaB~{medium}-FEMKappaA~{medium})/FEMKappaB~{medium}]];
  EndIf
  FEMPmlEtaBound~{medium} = 1;
  If(FEMKappaB~{medium} < 0)
    FEMPmlEtaBound~{medium} = Min[1,2*FEMKappaA~{medium}/(9*Fabs[FEMKappaB~{medium}])];
  EndIf
  FEMBaseMagnitude~{medium} = Sqrt[FEMBaseA~{medium}^2+FEMBaseB~{medium}^2];
  FEMKappaMagnitude~{medium} = Sqrt[FEMKappaA~{medium}^2+FEMKappaB~{medium}^2];
  FEMCutoff~{medium} = FEMKappaMagnitude~{medium} == 0;
EndFor
// Resolve air waves only when cable fields can reach the interface.
FEMAirExcited = FEMKappaA~{1} == 0;
FEMAirConductor = 0;
For cable In {0:NumCables-1}
  If(CableY(cable) > 0)
    FEMAirExcited = 1;
    FEMAirConductor = 1;
  ElseIf(FEMKappaA~{1} > 0)
    If(-CableY(cable)-CableRadius(cable) < 6/FEMKappaA~{1}) FEMAirExcited = 1; EndIf
  EndIf
EndFor
// Continued: a field that does not decay in the earth excites the air.
If(Continued && FEMKappaA~{1} <= 0) FEMAirExcited = 1; EndIf
// Earth base-root length: true decay length or one wavelength, whichever is shorter.
FEMEarthBaseLength = 2*Pi/FEMBaseMagnitude~{1};
If(FEMBaseA~{1} > 0)
  FEMEarthBaseLength = Min[FEMEarthBaseLength,1/FEMBaseA~{1}];
EndIf
// Safety ceiling for near-lossless quasi-static earth. Physical coefficients remain unchanged.
FEMEarthSizingCeiling = Sqrt[2*1e5/(FEMOmega*FEMMediumMu(1))];
FEMEarthSizingCeilingActive = FEMEarthBaseLength > FEMEarthSizingCeiling;
FEMEarthSizingLength = Min[FEMEarthBaseLength,FEMEarthSizingCeiling];
FEMResolutionRadius = Max[FEMLayoutRadius,FEMEarthSizingLength];
// Imaginary stretching is used only where a participating medium needs it.
// The side uses the same eta in air and earth to keep their interface matched.
PmlSideEta = Min[Max[FEMPmlNeed~{0},FEMPmlNeed~{1}],Min[FEMPmlEtaBound~{0},FEMPmlEtaBound~{1}]];
PmlTopEta = Min[FEMPmlNeed~{0},FEMPmlEtaBound~{0}];
PmlBottomEta = Min[FEMPmlNeed~{1},FEMPmlEtaBound~{1}];
FEMPmlEtas() = {PmlSideEta,PmlTopEta,PmlBottomEta};
// Gamma=0 keeps the earth base-root sizing length. A larger transverse rate
// shortens its numerical length.  A small or cutoff root cannot enlarge it.
FEMEarthDomainLength = FEMEarthSizingLength*(FEMBaseMagnitude~{1}/Max[FEMBaseMagnitude~{1},FEMKappaMagnitude~{1}]);
DomainHalfwidth = Max[FEMLayoutRadius,DomainSizeFactor*FEMEarthDomainLength];
PmlSideThickness = PmlSideThicknessFactor*DomainHalfwidth;
PmlTopThickness = PmlTopThicknessFactor*DomainHalfwidth;
PmlBottomThickness = PmlBottomThicknessFactor*DomainHalfwidth;
For medium In {0:1}
  FEMCalibration~{medium} = (FEMBaseA~{medium}+FEMBaseB~{medium})/FEMBaseB~{medium};
  FEMPmlFloorActive~{medium} = 0;
EndFor
For direction In {0:2}
  For medium In {0:1}
    If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
      FEMPmlRate~{direction}~{medium} = (FEMKappaA~{medium}+FEMPmlEtas(direction)*FEMKappaB~{medium})/FEMCalibration~{medium};
      FEMPmlSizingRate~{direction}~{medium} = Max[FEMPmlRate~{direction}~{medium},PmlSizingFloor*FEMBaseB~{medium}];
    EndIf
  EndFor
EndFor
FEMPmlTarget = -Log[PmlReflection]/2;

// Quasi-static engineering extent cap. The specified rate floor caps added stretch.
// The original geometrical layer thickness remains part of its full length.
// A conductor in air disables the cap: its voltage integrates the air field.
FEMCapFactor = 100;
FEMCapRate = FEMPmlTarget/(FEMCapFactor*DomainHalfwidth);
FEMCapQuasistatic = !FEMAirConductor && FEMBaseMagnitude~{0}*FEMCapFactor*DomainHalfwidth <= .1;
FEMCapActive() = {0,0,0};
For direction In {0:2}
  FEMCapOldRate = 1e300;
  For medium In {0:1}
    If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
      FEMCapOldRate = Min[FEMCapOldRate,FEMPmlSizingRate~{direction}~{medium}];
    EndIf
  EndFor
  FEMCapActive(direction) = FEMCapQuasistatic && FEMCapOldRate < FEMCapRate;
  If(FEMCapActive(direction))
    FEMPmlEtas(direction) = 0;
    For medium In {0:1}
      If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
        FEMPmlRate~{direction}~{medium} = FEMKappaA~{medium}/FEMCalibration~{medium};
        FEMPmlSizingRate~{direction}~{medium} = Max[FEMCapRate,Max[FEMPmlRate~{direction}~{medium},PmlSizingFloor*FEMBaseB~{medium}]];
      EndIf
    EndFor
  EndIf
EndFor
PmlSideEta = FEMPmlEtas(0); PmlTopEta = FEMPmlEtas(1); PmlBottomEta = FEMPmlEtas(2);
For direction In {0:2}
  For medium In {0:1}
    If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
      FEMPmlFloorActive~{direction}~{medium} = FEMPmlRate~{direction}~{medium} < (1 - 1e-9)*PmlSizingFloor*FEMBaseB~{medium};
      FEMPmlFloorActive~{medium} = FEMPmlFloorActive~{medium} || FEMPmlFloorActive~{direction}~{medium};
    EndIf
  EndFor
EndFor


PmlSideStrength = 4*FEMPmlTarget/(PmlSideThickness*Min[FEMPmlSizingRate~{0}~{0},FEMPmlSizingRate~{0}~{1}]);
PmlTopStrength = 4*FEMPmlTarget/(PmlTopThickness*FEMPmlSizingRate~{1}~{0});
PmlBottomStrength = 4*FEMPmlTarget/(PmlBottomThickness*FEMPmlSizingRate~{2}~{1});
For medium In {0:1}
  FEMPmlSideAttenuation~{medium} = PmlSideThickness*PmlSideStrength*(FEMKappaA~{medium}+PmlSideEta*FEMKappaB~{medium})/4;
  // x_tilde_end = D + L*(1 + A/4 - j*eta*A/4), in outward coordinates.
  FEMPmlSideNetAttenuation~{medium} = (DomainHalfwidth+PmlSideThickness)*FEMKappaA~{medium}+FEMPmlSideAttenuation~{medium};
EndFor
FEMPmlTopAttenuation = PmlTopThickness*PmlTopStrength*(FEMKappaA~{0}+PmlTopEta*FEMKappaB~{0})/4;
FEMPmlBottomAttenuation = PmlBottomThickness*PmlBottomStrength*(FEMKappaA~{1}+PmlBottomEta*FEMKappaB~{1})/4;
FEMPmlTopNetAttenuation = (DomainHalfwidth+PmlTopThickness)*FEMKappaA~{0}+FEMPmlTopAttenuation;
FEMPmlBottomNetAttenuation = (DomainHalfwidth+PmlBottomThickness)*FEMKappaA~{1}+FEMPmlBottomAttenuation;
// The stretch of each layer along x/L in [0, 1] is 1 + S (c x^3 - j s x^n): the design above has c = 1,
// s = (9/4) eta with n = 8, and its end value is 1 + S (1 - j eta)/4. A turned layer has c = cos(phi),
// s = sin(phi) with n = 3. PmlXCos and PmlXSin give the end value 1 + S (PmlXCos - j PmlXSin)/4 of both.
PmlSideCos = 1; PmlSideSin = PmlSideEta; PmlSideTurned = 0; FEMSideDirAbs = 2;
PmlTopCos = 1; PmlTopSin = PmlTopEta; PmlTopTurned = 0;
PmlBottomCos = 1; PmlBottomSin = PmlBottomEta; PmlBottomTurned = 0;
// Continued: a layer whose net exponent at the outer wall is below the target for some medium is
// turned. Its stretch takes one complex direction, 1 + S x^3 e^(-j phi): phi = arg q of the air for the top,
// of the earth for the bottom, and the bisector of the two for the side. A wavenumber q then gains the rate
// Re(q e^(-j phi)) > 0 at every point of the layer, a growing one included. The strength makes the net
// exponent reach the target in every medium of the layer.
If(Continued)
  For medium In {0:1}
    FEMKappaUnitRe~{medium} = 1; FEMKappaUnitIm~{medium} = 0;
    If(FEMKappaMagnitude~{medium} > 0)
      FEMKappaUnitRe~{medium} = FEMKappaA~{medium}/FEMKappaMagnitude~{medium};
      FEMKappaUnitIm~{medium} = FEMKappaB~{medium}/FEMKappaMagnitude~{medium};
    EndIf
  EndFor
  FEMTurn() = {0,0,0};
  // A mode near the wavenumber of a medium decays slowly across it, where the strength of the layer designed above
  // stops at its floor, below the target. The design reaches the target exactly in its limiting medium: a layer
  // turns when it is below the target by more than one part in a million.
  FEMTurnBound = FEMPmlTarget*(1-1e-6);
  For medium In {0:1}
    If(FEMPmlSideNetAttenuation~{medium} < FEMTurnBound) FEMTurn(0) = 1; EndIf
  EndFor
  If(FEMPmlTopNetAttenuation < FEMTurnBound) FEMTurn(1) = 1; EndIf
  If(FEMPmlBottomNetAttenuation < FEMTurnBound) FEMTurn(2) = 1; EndIf
  If(FEMTurn(0))
    FEMSideDirRe = FEMKappaUnitRe~{0}+FEMKappaUnitRe~{1};
    FEMSideDirIm = FEMKappaUnitIm~{0}+FEMKappaUnitIm~{1};
    FEMSideDirAbs = Sqrt[FEMSideDirRe^2+FEMSideDirIm^2];
    // |u_air + u_earth| = 2 cos(half the angle between the wavenumbers). One stretch cannot absorb wavenumbers more
    // than about 168.5 degrees apart (cos 0.1 of half the angle): each medium's half of the side then turns along
    // its own wavenumber, below.
    PmlSideCos = 1; PmlSideSin = 0;
    If(FEMSideDirAbs >= 0.2) PmlSideCos = FEMSideDirRe/FEMSideDirAbs; PmlSideSin = FEMSideDirIm/FEMSideDirAbs; EndIf
    PmlSideTurned = 1;
  EndIf
  If(FEMTurn(1)) PmlTopCos = FEMKappaUnitRe~{0}; PmlTopSin = FEMKappaUnitIm~{0}; PmlTopTurned = 1; EndIf
  If(FEMTurn(2)) PmlBottomCos = FEMKappaUnitRe~{1}; PmlBottomSin = FEMKappaUnitIm~{1}; PmlBottomTurned = 1; EndIf
  FEMLayerCos() = {PmlSideCos,PmlTopCos,PmlBottomCos};
  FEMLayerSin() = {PmlSideSin,PmlTopSin,PmlBottomSin};
  FEMLayerThickness() = {PmlSideThickness,PmlTopThickness,PmlBottomThickness};
  FEMLayerStrength() = {PmlSideStrength,PmlTopStrength,PmlBottomStrength};
  For direction In {0:2}
    If(FEMTurn(direction))
      FEMLayerStrength(direction) = 0;
      For medium In {0:1}
        If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
          FEMLayerRate = FEMKappaA~{medium}*FEMLayerCos(direction)+FEMKappaB~{medium}*FEMLayerSin(direction);
          If(FEMLayerRate > 0)
            FEMLayerStrength(direction) = Max[FEMLayerStrength(direction),4*(FEMPmlTarget+(DomainHalfwidth+FEMLayerThickness(direction))*Max[0,-FEMKappaA~{medium}])/(FEMLayerThickness(direction)*FEMLayerRate)];
          EndIf
        EndIf
      EndFor
    EndIf
  EndFor
  PmlSideStrength = FEMLayerStrength(0); PmlTopStrength = FEMLayerStrength(1); PmlBottomStrength = FEMLayerStrength(2);
  For medium In {0:1}
    FEMPmlSideAttenuation~{medium} = PmlSideThickness*PmlSideStrength*(FEMKappaA~{medium}*PmlSideCos+FEMKappaB~{medium}*PmlSideSin)/4;
    FEMPmlSideNetAttenuation~{medium} = (DomainHalfwidth+PmlSideThickness)*FEMKappaA~{medium}+FEMPmlSideAttenuation~{medium};
  EndFor
  FEMPmlTopAttenuation = PmlTopThickness*PmlTopStrength*(FEMKappaA~{0}*PmlTopCos+FEMKappaB~{0}*PmlTopSin)/4;
  FEMPmlBottomAttenuation = PmlBottomThickness*PmlBottomStrength*(FEMKappaA~{1}*PmlBottomCos+FEMKappaB~{1}*PmlBottomSin)/4;
  FEMPmlTopNetAttenuation = (DomainHalfwidth+PmlTopThickness)*FEMKappaA~{0}+FEMPmlTopAttenuation;
  FEMPmlBottomNetAttenuation = (DomainHalfwidth+PmlBottomThickness)*FEMKappaA~{1}+FEMPmlBottomAttenuation;
EndIf
// Each medium's half of the side layer takes the shared stretch, or, where the wavenumbers of air and earth are more
// than about 168.5 degrees apart, the turn along its own wavenumber with the strength that reaches the target in it.
// The halves meet at the interface inside the layer.
For medium In {0:1}
  PmlSideCos~{medium} = PmlSideCos; PmlSideSin~{medium} = PmlSideSin; PmlSideStrength~{medium} = PmlSideStrength;
  If(FEMSideDirAbs < 0.2)
    PmlSideCos~{medium} = FEMKappaUnitRe~{medium}; PmlSideSin~{medium} = FEMKappaUnitIm~{medium};
    PmlSideStrength~{medium} = 4*(FEMPmlTarget+(DomainHalfwidth+PmlSideThickness)*Max[0,-FEMKappaA~{medium}])/(PmlSideThickness*FEMKappaMagnitude~{medium});
    FEMPmlSideAttenuation~{medium} = PmlSideThickness*PmlSideStrength~{medium}*FEMKappaMagnitude~{medium}/4;
    FEMPmlSideNetAttenuation~{medium} = (DomainHalfwidth+PmlSideThickness)*FEMKappaA~{medium}+FEMPmlSideAttenuation~{medium};
  EndIf
EndFor
If(FEMSideDirAbs < 0.2) PmlSideStrength = Max[PmlSideStrength~{0},PmlSideStrength~{1}]; EndIf
FEMPmlFloorUsed = FEMPmlFloorActive~{0} || FEMPmlFloorActive~{1};
If(Continued)
  // Printed at a verbosity of 3 or more, in the Gmsh log and the GetDP log of each frequency.
  Printf(Sprintf["Continued: f=%.6g Gamma=%.9g+j*%.9g; air wavenumber %.6g+j*%.6g, earth wavenumber %.6g+j*%.6g; turned side %g top %g bottom %g; directions (cos, sin) side %.4g %.4g top %.4g %.4g bottom %.4g %.4g; strengths %.6g %.6g %.6g; net exponents side air %.6g side earth %.6g top %.6g bottom %.6g",
    FrequencyHz,GammaRe,GammaIm,FEMKappaA~{0},FEMKappaB~{0},FEMKappaA~{1},FEMKappaB~{1},PmlSideTurned,PmlTopTurned,PmlBottomTurned,
    PmlSideCos,PmlSideSin,PmlTopCos,PmlTopSin,PmlBottomCos,PmlBottomSin,PmlSideStrength,PmlTopStrength,PmlBottomStrength,
    FEMPmlSideNetAttenuation~{0},FEMPmlSideNetAttenuation~{1},FEMPmlTopNetAttenuation,FEMPmlBottomNetAttenuation]);
EndIf

// The nodes of each layer. Along the layer's coordinate u in [0, 1], the stretched path is
// x~(u) = D + L (u + S (c u^4/4 - j w u^(n+1)/(n+1))), whose derivative is the stretch s(u) = 1 + S (c u^3 - j w u^n)
// of pml.pro. In medium m, the logarithm of the field changes along the path at the rate L |s| (|q_m| + 1/|x~|): the
// decay and phase of its wave, and its spreading from the conductors. The stretch is the coefficient of the operator
// in u, and its logarithm changes at the rate |s'/s|. The intervals take equal steps of the larger of the two rates,
// one step being a change of 2 pi over the points per wavelength, and each step is weighted by the cube root of the
// field's amplitude a_m = exp(-Re(q_m (x~ - D))): the error of a second-order element is the amplitude times the cube
// of the change across it. A medium whose field does not reach the layer counts its spreading alone.
PmlPointsPerWavelength = 10;
PmlPPWClampMin = 1; PmlPPWClampMax = 3;
For medium In {0:1}
  FEMPmlPPWFactor~{medium} = PmlPPWClampMax;
  If(FEMKappaA~{medium} > 0) FEMPmlPPWFactor~{medium} = Min[PmlPPWClampMax,Max[PmlPPWClampMin,Sqrt[.1*FEMKappaMagnitude~{medium}/FEMKappaA~{medium}]]]; EndIf
  FEMPmlPPW~{medium} = PmlPointsPerWavelength*FEMPmlPPWFactor~{medium}/MeshSizeFactor;
EndFor
// The rate is integrated over 250 samples at u = (i/250)^2, which refine toward the entry, where a strong stretch
// rises. The count of a layer is its floor Pml*Layers or the integral, whichever is larger.
FEMPmlSamples = 250;
FEMPmlStrengths() = {PmlSideStrength,PmlTopStrength,PmlBottomStrength};
FEMPmlThicknesses() = {PmlSideThickness,PmlTopThickness,PmlBottomThickness};
FEMPmlXCos() = {PmlSideCos,PmlTopCos,PmlBottomCos};
FEMPmlXSin() = {PmlSideSin,PmlTopSin,PmlBottomSin};
FEMPmlXTurned() = {PmlSideTurned,PmlTopTurned,PmlBottomTurned};
For direction In {0:2}
  FEMLayerL = FEMPmlThicknesses(direction);
  FEMLayerN = FEMPmlXTurned(direction) ? 3 : 8;
  // The integral of the rate at each sample, from the entry of the layer.
  FEMPmlPhi~{direction}() = {0};
  For sample In {0:FEMPmlSamples}
    FEMU = (sample/FEMPmlSamples)^2;
    FEMRate = 0;
    For medium In {0:1}
      If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
        FEMLayerC = FEMPmlXCos(direction); FEMLayerS = FEMPmlXSin(direction); FEMLayerK = FEMPmlStrengths(direction);
        If(direction == 0) FEMLayerC = PmlSideCos~{medium}; FEMLayerS = PmlSideSin~{medium}; FEMLayerK = PmlSideStrength~{medium}; EndIf
        FEMLayerW = FEMPmlXTurned(direction) ? FEMLayerS : (9/4)*FEMLayerS;
        FEMStretchRe = 1+FEMLayerK*FEMLayerC*FEMU^3;
        FEMStretchIm = -FEMLayerK*FEMLayerW*FEMU^FEMLayerN;
        FEMPathRe = DomainHalfwidth+FEMLayerL*(FEMU+FEMLayerK*FEMLayerC*FEMU^4/4);
        FEMPathIm = -FEMLayerL*FEMLayerK*FEMLayerW*FEMU^(FEMLayerN+1)/(FEMLayerN+1);
        FEMReach = (medium != 0 || FEMAirExcited) ? FEMKappaMagnitude~{medium} : 0;
        FEMPathAbs = Sqrt[FEMPathRe^2+FEMPathIm^2];
        // The amplitude omits the spreading, because the field is logarithmic at the scale of the conductors.
        FEMAmplitude = 1;
        If(medium != 0 || FEMAirExcited)
          FEMAmplitude = Exp[-(FEMKappaA~{medium}*(FEMPathRe-DomainHalfwidth)-FEMKappaB~{medium}*FEMPathIm)];
        EndIf
        FEMSlopeRe = 3*FEMLayerK*FEMLayerC*FEMU^2;
        FEMSlopeIm = -FEMLayerN*FEMLayerK*FEMLayerW*FEMU^(FEMLayerN-1);
        FEMStretchAbs = Sqrt[FEMStretchRe^2+FEMStretchIm^2];
        FEMRate = Max[FEMRate,Max[FEMLayerL*FEMStretchAbs*
          (FEMPmlPPW~{medium}*FEMReach+PmlPointsPerWavelength/MeshSizeFactor/FEMPathAbs),
          PmlPointsPerWavelength/MeshSizeFactor*Sqrt[FEMSlopeRe^2+FEMSlopeIm^2]/FEMStretchAbs]/(2*Pi)*
          FEMAmplitude^(1/3)];
      EndIf
    EndFor
    If(sample > 0)
      FEMPmlPhi~{direction}() += {FEMPmlPhi~{direction}(sample-1)+(FEMRate+FEMPreviousRate)*(FEMU-FEMPreviousU)/2};
    EndIf
    FEMPreviousRate = FEMRate; FEMPreviousU = FEMU;
  EndFor
  FEMPmlEffectiveLayers~{direction} = Max[FEMLayers(direction),Ceil[FEMPmlPhi~{direction}(FEMPmlSamples)]];
  FEMPmlAskedLayers~{direction} = FEMPmlEffectiveLayers~{direction};
EndFor
// Continued: a layer whose design asks for more than 300 intervals is meshed with 300. The row of the layers gives
// the count asked. Such designs belong to wavenumbers of air and earth nearly opposite, where a mesh of the full
// count does not fit in memory.
If(Continued)
  For direction In {0:2}
    FEMPmlEffectiveLayers~{direction} = Min[FEMPmlEffectiveLayers~{direction},300];
  EndFor
EndIf
// The coordinates u of the nodes of each layer, from its entry (0) to its wall (1), at equal steps of the integral.
For direction In {0:2}
  FEMLayerCount = FEMPmlEffectiveLayers~{direction};
  FEMLayerTotal = FEMPmlPhi~{direction}(FEMPmlSamples);
  FEMPmlU~{direction}() = {0};
  FEMNext = 1;
  For sample In {1:FEMPmlSamples}
    FEMLow = FEMPmlPhi~{direction}(sample-1); FEMHigh = FEMPmlPhi~{direction}(sample);
    FEMLast = Min[FEMLayerCount-1,Floor[FEMHigh*FEMLayerCount/FEMLayerTotal]];
    If(FEMLast >= FEMNext)
      For node In {FEMNext:FEMLast}
        FEMTarget = node*FEMLayerTotal/FEMLayerCount;
        FEMPmlU~{direction}() += {(((sample-1)/FEMPmlSamples)^2*(FEMHigh-FEMTarget)+(sample/FEMPmlSamples)^2*(FEMTarget-FEMLow))/(FEMHigh-FEMLow)};
      EndFor
      FEMNext = FEMLast+1;
    EndIf
  EndFor
  FEMPmlU~{direction}() += {1};
EndFor
FEMPmlSideLayers = FEMPmlEffectiveLayers~{0};
FEMPmlTopLayers = FEMPmlEffectiveLayers~{1};
FEMPmlBottomLayers = FEMPmlEffectiveLayers~{2};

// Physical mesh targets.
MeshBulk = MeshSizeFactor*FEMResolutionRadius/20;
MeshGrowth = 1.2; MeshGrowthSlope = MeshSizeFactor*(MeshGrowth-1);
MeshExteriorStart = 2*FEMResolutionRadius;
MeshRemote = Min[ExteriorMeshSizeFactor*MeshBulk,MeshBulk+MeshGrowthSlope*Max[0,DomainHalfwidth-MeshExteriorStart]];
For medium In {0:1}
  FEMWaveLimit~{medium} = 1e300;
  // Second-order functions outside the cables: about 12 elements per wavelength at factor 1.
  If(FEMKappaMagnitude~{medium} > 0) FEMWaveLimit~{medium} = MeshSizeFactor/(2*FEMKappaMagnitude~{medium}); EndIf
  FEMWaveMesh~{medium} = Min[MeshBulk,FEMWaveLimit~{medium}];
  FEMDecayRadius~{medium} = 2*FEMResolutionRadius;
  If(FEMKappaA~{medium} > 0) FEMDecayRadius~{medium} = Min[FEMDecayRadius~{medium},6/FEMKappaA~{medium}]; EndIf
EndFor
MeshWaveAir = FEMWaveMesh~{0}; MeshWaveEarth = FEMWaveMesh~{1};
MeshDecayAir = FEMDecayRadius~{0}; MeshDecayEarth = FEMDecayRadius~{1};
// A wave field covering the physical box must also constrain its native
// transfinite outer boundary counts. This bound covers the current
// projected-conductor footprint, not a new decay or wavelength prescription.
FEMWaveBoxRadius = 1e300;
For cable In {0:NumCables-1}
  FEMCableWaveFootprint~{cable} = InterfaceRefinementFactor*(Fabs[CableY(cable)]+CableRadius(cable));
  FEMWaveBoxHorizontal = Max[0,Fabs[Xcenter-CableX(cable)]+DomainHalfwidth-FEMCableWaveFootprint~{cable}];
  FEMWaveBoxRadius = Min[FEMWaveBoxRadius,Sqrt[DomainHalfwidth^2+FEMWaveBoxHorizontal^2]];
EndFor
MeshRemoteAir = ExteriorMeshSizeFactor == 1 ? MeshBulk : MeshRemote;
If(FEMAirExcited && FEMWaveBoxRadius <= MeshDecayAir)
  MeshRemoteAir = Min[MeshRemoteAir,MeshWaveAir];
EndIf
MeshRemoteEarth = MeshRemote;
If(FEMWaveBoxRadius <= MeshDecayEarth)
  MeshRemoteEarth = Min[MeshRemoteEarth,MeshWaveEarth];
EndIf
If(!FEMAirExcited) MeshWaveAir = MeshRemoteAir; EndIf
MeshRemoteMax = Max[MeshBulk,Max[MeshRemoteAir,MeshRemoteEarth]];
FEMAnnularLayers = 0; MeshFine = 1e300;
For region In {0:NumPhysicalRegions-1}
  FEMAnnularLayers += RegionAnnularPassive~{region};
  RegionSize~{region} = MeshSizeFactor*RegionTarget~{region};
  MeshFine = Min[MeshFine,RegionSize~{region}];
EndFor
MeshInterface = MeshBulk;
// CableSize is the exterior neighbourhood target. Passive interiors use RegionSize.
For cable In {0:NumCables-1}
  CableSize~{cable} = 1e300;
  For member In {0:#CableSizingRegions~{cable}()-1}
    region = CableSizingRegions~{cable}(member);
    CableSize~{cable} = Min[CableSize~{cable},RegionSize~{region}];
  EndFor
  MeshCableInterface~{cable} = Min[MeshBulk,CableSize~{cable}+MeshGrowthSlope*Max[0,Fabs[CableY(cable)]-CableRadius(cable)]];
  MeshInterface = Min[MeshInterface,MeshCableInterface~{cable}];
EndFor

// Limit the interface layer thickness to avoid buried cable exterior mesh neighbourhoods.
FEMEarthLayerThickness = MeshDecayEarth;
For cable In {0:NumCables-1}
  If(CableY(cable) < 0)
    FEMEarthLayerThickness = Min[FEMEarthLayerThickness,
      .5*(Fabs[CableY(cable)]-CableRadius(cable)-CableSize~{cable})];
  EndIf
EndFor
FEMEarthLayerActive = (MeshWaveEarth < MeshRemoteEarth) && (FEMEarthLayerThickness >= 2*MeshWaveEarth);
If(!FEMEarthLayerActive) FEMEarthLayerThickness = 0; EndIf
FEMEarthLayerClippedOrOmitted = (MeshWaveEarth < MeshRemoteEarth) && (FEMEarthLayerThickness < MeshDecayEarth);

// A finite strength is not evidence of outgoing attenuation: reject a
// non-attenuating non-cutoff case.
// Exact q=0 is allowed to solve. Its zero exponent is below target and G is
// explicitly unqualified. floor activation alone is informational.
For medium In {0:1}
  If(FEMPmlSideNetAttenuation~{medium} <= 0 && !FEMCutoff~{medium} && !(FEMCapActive(0) && FEMPmlSideNetAttenuation~{medium} == 0))
    Error(Sprintf["PML failure: medium %g net side exponent %.17g is non-positive (f=%.17g, Gamma=%.17g+j*%.17g)",medium,FEMPmlSideNetAttenuation~{medium},FrequencyHz,GammaRe,GammaIm]);
  EndIf
EndFor
If(FEMPmlTopNetAttenuation <= 0 && !FEMCutoff~{0} && !(FEMCapActive(1) && FEMPmlTopNetAttenuation == 0))
  Error(Sprintf["PML failure: air net top exponent %.17g is non-positive (f=%.17g, Gamma=%.17g+j*%.17g)",FEMPmlTopNetAttenuation,FrequencyHz,GammaRe,GammaIm]);
EndIf
If(FEMPmlBottomNetAttenuation <= 0 && !FEMCutoff~{1} && !(FEMCapActive(2) && FEMPmlBottomNetAttenuation == 0))
  Error(Sprintf["PML failure: earth net bottom exponent %.17g is non-positive (f=%.17g, Gamma=%.17g+j*%.17g)",FEMPmlBottomNetAttenuation,FrequencyHz,GammaRe,GammaIm]);
EndIf
