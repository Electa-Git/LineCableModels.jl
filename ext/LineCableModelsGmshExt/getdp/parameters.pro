// Shared real constants for exp(j omega t - Gamma z). Both native parsers
// evaluate these expressions. Julia supplies physical inputs and controls, each within its range.
// Size of the measurement lines relative to the exterior. The gradient of a second-order logarithmic potential has
// an error of (h/r)^2, and its energy of (h/r)^4. A panel of the four-point rule that a jump of the field cuts
// contributes at most half its length times the jump. The factor is the power of two below 2 sqrt(tau), with
// tau = ConductorGeometryTolerance, which matches the two errors.
MeasurementLineSizeFactor = Min[1,2^Floor[Log[2*Sqrt[ConductorGeometryTolerance]]/Log[2]]];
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
// The voltage of a terminal is the integral of the transverse field along its measurement line, from infinite depth
// to its metal. The field is E = b + grad(v), and two integrals of it are equal in exact arithmetic (voltage.pro).
// The first integrates E along the line. The second integrates b alone and adds the potential v of the metal. The
// first is the accurate one on a line that reaches its metal through the earth. There v is zero on the outline of
// the charge patch of the cable, so that across the first layer of elements inside the patch the integral of b is
// the potential that the field has at that outline, with an error of the first order in proportion to that
// potential: most of the voltage of a bare conductor in the earth, and a small part of the voltage of an insulated
// or an overhead one. The second is the accurate one on every other line. Such a line crosses the outlines of the
// wires, the sectors and the layers of a cable where the points of its mesh do not lie, and E jumps there while b
// does not. FEMFieldVoltage of a terminal is 1 for the first integral and 0 for the second. A terminal takes the
// first when one of its regions is the outermost region of a cable in the earth. VoltageReadout = 0 gives the first
// integral to every terminal, and VoltageReadout = 1 the second.
FEMTracedTerminals = 0;
For terminal In {0:NumTerminals-1}
  FEMFieldVoltage~{terminal} = VoltageReadout == 0;
EndFor
If(VoltageReadout < 0)
  For cable In {0:NumCables-1}
    region = CableSizingRegions~{cable}(0);
    If(CableY(cable) < 0 && Exists(FEMConductorTerminal~{region}))
      FEMFieldVoltage~{FEMConductorTerminal~{region}} = 1;
    EndIf
  EndFor
EndIf
For terminal In {0:NumTerminals-1}
  FEMTracedTerminals += !FEMFieldVoltage~{terminal};
EndFor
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
// Gamma=0 keeps the earth base-root sizing length. A larger transverse rate
// shortens its numerical length.  A small or cutoff root cannot enlarge it.
FEMEarthDomainLength = FEMEarthSizingLength*(FEMBaseMagnitude~{1}/Max[FEMBaseMagnitude~{1},FEMKappaMagnitude~{1}]);
DomainHalfwidth = Max[FEMLayoutRadius,DomainSizeFactor*FEMEarthDomainLength];
PmlSideThickness = PmlSideThicknessFactor*DomainHalfwidth;
PmlTopThickness = PmlTopThicknessFactor*DomainHalfwidth;
PmlBottomThickness = PmlBottomThicknessFactor*DomainHalfwidth;
// Unbounded layers. Along the coordinate u in [0, 1) of a layer of thickness L, the stretch is
// s(u) = 1 + S e^(-j phi) u^3/(1-u), and the stretched path x~(u) = D + L (u + S e^(-j phi) G(u)),
// G(u) = -ln(1-u) - u - u^2/2 - u^3/3, reaches infinity at the wall: the layer is the whole exterior. A field
// exp(-q x~) falls there as (1-u)^(q L S e^(-j phi)), to zero wherever Re(q e^(-j phi)) > 0, however small q is.
// The direction phi bisects the directions in which the fields of the layer decay: the real axis, along which a
// quasi-static field decays by its spreading, and the wavenumber q of each medium of the layer. The strength gives
// the slowest medium the power P = -ln(R)/2 at the wall.
FEMPmlTarget = -Log[PmlReflection]/2;
For medium In {0:1}
  FEMKappaAngle~{medium} = 0;
  If(!FEMCutoff~{medium}) FEMKappaAngle~{medium} = Atan2[FEMKappaB~{medium},FEMKappaA~{medium}]; EndIf
EndFor
// The layers: 0 the side (air and earth), 1 the top (air), 2 the bottom (earth).
FEMPmlThicknesses() = {PmlSideThickness,PmlTopThickness,PmlBottomThickness};
For direction In {0:2}
  FEMAngleLow = 0; FEMAngleHigh = 0;
  For medium In {0:1}
    If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
      FEMAngleLow = Min[FEMAngleLow,FEMKappaAngle~{medium}]; FEMAngleHigh = Max[FEMAngleHigh,FEMKappaAngle~{medium}];
    EndIf
  EndFor
  FEMLayerAngle~{direction} = (FEMAngleLow+FEMAngleHigh)/2;
  FEMLayerSpread~{direction} = FEMAngleHigh-FEMAngleLow;
EndFor
// The side contains both media. Where their directions spread over more than about 168.5 degrees (a cosine of 0.1
// at the bisector), each medium's half of the side takes its own bisector of the real axis and its wavenumber. The
// halves meet at the interface inside the layer.
FEMSideSplit = Cos[FEMLayerSpread~{0}/2] < .1;
For medium In {0:1}
  FEMSideAngle~{medium} = FEMLayerAngle~{0};
  If(FEMSideSplit) FEMSideAngle~{medium} = FEMKappaAngle~{medium}/2; EndIf
EndFor
For direction In {0:2}
  FEMLayerDecay~{direction} = 1e300;
  For medium In {0:1}
    If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
      FEMAngle = FEMLayerAngle~{direction};
      If(direction == 0) FEMAngle = FEMSideAngle~{medium}; EndIf
      FEMDecay~{direction}~{medium} = FEMKappaMagnitude~{medium}*Cos[FEMKappaAngle~{medium}-FEMAngle];
      If(!FEMCutoff~{medium} && !(direction == 0 && FEMSideSplit))
        FEMLayerDecay~{direction} = Min[FEMLayerDecay~{direction},FEMDecay~{direction}~{medium}];
      EndIf
    EndIf
  EndFor
EndFor
For medium In {0:1}
  PmlSideCos~{medium} = Cos[FEMSideAngle~{medium}]; PmlSideSin~{medium} = Sin[FEMSideAngle~{medium}];
  FEMSideDecay = FEMLayerDecay~{0};
  If(FEMSideSplit) FEMSideDecay = FEMDecay~{0}~{medium}; EndIf
  PmlSideStrength~{medium} = FEMPmlTarget/(PmlSideThickness*FEMSideDecay);
EndFor
PmlTopCos = Cos[FEMLayerAngle~{1}]; PmlTopSin = Sin[FEMLayerAngle~{1}];
PmlTopStrength = FEMPmlTarget/(PmlTopThickness*FEMLayerDecay~{1});
PmlBottomCos = Cos[FEMLayerAngle~{2}]; PmlBottomSin = Sin[FEMLayerAngle~{2}];
PmlBottomStrength = FEMPmlTarget/(PmlBottomThickness*FEMLayerDecay~{2});
If(Continued)
  // Printed at a verbosity of 3 or more, in the Gmsh log and the GetDP log of each frequency.
  Printf(Sprintf["Continued: f=%.6g Gamma=%.9g+j*%.9g; air wavenumber %.6g+j*%.6g, earth wavenumber %.6g+j*%.6g; unbounded layers, side split %g; angles side %.4g %.4g top %.4g bottom %.4g; strengths side %.6g %.6g top %.6g bottom %.6g",
    FrequencyHz,GammaRe,GammaIm,FEMKappaA~{0},FEMKappaB~{0},FEMKappaA~{1},FEMKappaB~{1},FEMSideSplit,
    FEMSideAngle~{0},FEMSideAngle~{1},FEMLayerAngle~{1},FEMLayerAngle~{2},PmlSideStrength~{0},PmlSideStrength~{1},PmlTopStrength,PmlBottomStrength]);
EndIf

// The nodes of each layer. Along the layer's coordinate u in [0, 1), the stretched path is
// x~(u) = D + L (u + S e^(-j phi) G(u)), whose derivative is the stretch s(u) = 1 + S e^(-j phi) u^3/(1-u) of pml.pro.
// In medium m, the logarithm of the field changes along the path at the rate L |s| (|q_m| + 1/|x~|): the decay and
// phase of its wave, and its spreading from the conductors. The stretch is the coefficient of the operator in u, and
// its logarithm changes at the rate |s'/s|. The intervals take equal steps of the larger of the two rates, one step
// being a change of 2 pi over the points per wavelength, and each step is weighted by the cube root of the field's
// amplitude a_m = exp(-Re(q_m (x~ - D))): the error of a second-order element is the amplitude times the cube of the
// change across it. A medium whose field does not reach the layer counts its spreading alone. Near the wall the
// weighted rate falls as (1-u)^(P/3-1), integrable for every P > 0.
PmlPointsPerWavelength = 10;
PmlPPWClampMin = 1; PmlPPWClampMax = 3;
For medium In {0:1}
  FEMPmlPPWFactor~{medium} = PmlPPWClampMax;
  If(FEMKappaA~{medium} > 0) FEMPmlPPWFactor~{medium} = Min[PmlPPWClampMax,Max[PmlPPWClampMin,Sqrt[.1*FEMKappaMagnitude~{medium}/FEMKappaA~{medium}]]]; EndIf
  // A second-order quadrangle spans two intervals of the wave's interpolation. The variation of the stretch keeps
  // the density of the quadrature.
  FEMPmlPPW~{medium} = PmlPointsPerWavelength/(1+PmlQuadrangles)*FEMPmlPPWFactor~{medium}/MeshSizeFactor;
EndFor
// The rate is integrated over 250 samples at u = (1 - cos(pi i/250))/2, which refine toward the entry, where a
// strong stretch rises, and toward the wall, where it diverges. The last sample stands 1e-12 inside the wall. The
// count of a layer is its floor Pml*Layers or the integral, whichever is larger.
FEMPmlSamples = 250;
FEMPmlSampleU() = {};
For sample In {0:FEMPmlSamples}
  FEMPmlSampleU() += {Min[(1-Cos[Pi*sample/FEMPmlSamples])/2,1-1e-12]};
EndFor
For direction In {0:2}
  FEMLayerL = FEMPmlThicknesses(direction);
  // The integral of the rate at each sample, from the entry of the layer.
  FEMPmlPhi~{direction}() = {0};
  For sample In {0:FEMPmlSamples}
    FEMU = FEMPmlSampleU(sample);
    // G(u) by its series where -ln(1-u) - u - u^2/2 - u^3/3 cancels.
    FEMG = 0;
    If(FEMU < .25)
      For power In {4:14}
        FEMG += FEMU^power/power;
      EndFor
    Else
      FEMG = -Log[1-FEMU]-FEMU-FEMU^2/2-FEMU^3/3;
    EndIf
    FEMShape = FEMU^3/(1-FEMU);
    FEMShapeSlope = FEMU^2*(3-2*FEMU)/(1-FEMU)^2;
    FEMRate = 0;
    For medium In {0:1}
      If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
        If(direction == 0) FEMLayerC = PmlSideCos~{medium}; FEMLayerS = PmlSideSin~{medium}; FEMLayerK = PmlSideStrength~{medium}; EndIf
        If(direction == 1) FEMLayerC = PmlTopCos; FEMLayerS = PmlTopSin; FEMLayerK = PmlTopStrength; EndIf
        If(direction == 2) FEMLayerC = PmlBottomCos; FEMLayerS = PmlBottomSin; FEMLayerK = PmlBottomStrength; EndIf
        FEMStretchRe = 1+FEMLayerK*FEMLayerC*FEMShape;
        FEMStretchIm = -FEMLayerK*FEMLayerS*FEMShape;
        FEMPathRe = DomainHalfwidth+FEMLayerL*(FEMU+FEMLayerK*FEMLayerC*FEMG);
        FEMPathIm = -FEMLayerL*FEMLayerK*FEMLayerS*FEMG;
        FEMReach = 0;
        If(medium != 0 || FEMAirExcited) FEMReach = FEMKappaMagnitude~{medium}; EndIf
        FEMPathAbs = Sqrt[FEMPathRe^2+FEMPathIm^2];
        // The amplitude omits the spreading, because the field is logarithmic at the scale of the conductors. It weighs
        // every medium, one whose field does not reach the layer included: the stretch diverges at the wall, and only
        // the decay (1-u)^P of the medium's wave there keeps the integral of its rate finite.
        FEMAmplitude = Exp[-(FEMKappaA~{medium}*(FEMPathRe-DomainHalfwidth)-FEMKappaB~{medium}*FEMPathIm)];
        FEMSlopeRe = FEMLayerK*FEMLayerC*FEMShapeSlope;
        FEMSlopeIm = -FEMLayerK*FEMLayerS*FEMShapeSlope;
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
        FEMPmlU~{direction}() += {(FEMPmlSampleU(sample-1)*(FEMHigh-FEMTarget)+FEMPmlSampleU(sample)*(FEMTarget-FEMLow))/(FEMHigh-FEMLow)};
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
// An edge of a second-order element has two intervals between nodes.
MeshBulk = MeshSizeFactor*FEMResolutionRadius/10;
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

// Every medium of a layer must decay along the layer's direction, a cutoff medium excepted.
For direction In {0:2}
  For medium In {0:1}
    If(direction == 0 || (direction == 1 && medium == 0) || (direction == 2 && medium == 1))
      If(FEMDecay~{direction}~{medium} <= 0 && !FEMCutoff~{medium})
        Error(Sprintf["PML failure: layer %g, medium %g does not decay along the layer (rate %.17g; f=%.17g, Gamma=%.17g+j*%.17g)",direction,medium,FEMDecay~{direction}~{medium},FrequencyHz,GammaRe,GammaIm]);
      EndIf
    EndIf
  EndFor
EndFor
