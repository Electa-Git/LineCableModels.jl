// The mesh of a sample. One background field, the minimum of the fields of the laws below, gives the size of every
// element. Gmsh takes no size from the points, from the curvature or from the mesh of the curves around a face (Gmsh
// manual 1.2.2, tutorial t10).
Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0; Mesh.MeshSizeExtendFromBoundary = 0;
// Bound size-field integration work along curves, including the measurement lines.
Mesh.LcIntegrationPrecision = 1e-6;
Mesh.MshFileVersion = 4.1; Mesh.Binary = 1; Mesh.SaveAll = 1;
Mesh.ElementOrder = 2;
// Isoparametric midside nodes follow the CAD circles.
Mesh.SecondOrderLinear = 0;
Mesh.HighOrderOptimize = 1; Mesh.HighOrderPrimSurfMesh = 1;
// Optimize the curved map for a positive scaled Jacobian. The two
// thresholds leave a square root of double precision as the margin
// to singularity and its reciprocal as the bound on expansion.
Mesh.HighOrderThresholdMin = Sqrt(2^-52);
Mesh.HighOrderThresholdMax = 1/Sqrt(2^-52);
// For a logarithmic potential the P2 energy error scales as (h/r)^4.
// A quadrant contains an integer number of intervals.
FEMCurvedIntervals = 4*Ceil((Pi/2)/ConductorGeometryTolerance^(1./4.));
// The chords of N segments per turn on the outer arc of radius R of a layer of thickness t leave out of the layer
// the relative area Pi^2 R/(3 N^2 t). N = 12 2^k bounds it by ConductorGeometryTolerance: FEMLayerSegments from
// FEMLayerRadius and FEMLayerThickness.
Macro FEMLayerSegments
  FEMLayerSegments = 12*2^Max(0,Ceil(Log(Pi*Sqrt(FEMLayerRadius/(3*ConductorGeometryTolerance*FEMLayerThickness))/12)/Log(2)));
Return
// The estimate of the mesh before it exists: the triangles of each medium meshed at its remote size over the domain.
// Above MaxElements, Gmsh warns with the estimate and exits before meshing, without a mesh.
FEMElements = 16/Sqrt(3)*2*DomainHalfwidth^2*(1/MeshRemoteAir^2+1/MeshRemoteEarth^2);
If(FEMElements > MaxElements)
  Warning("Mesh refused: about %.6g elements estimated, above max_elements = %.6g",FEMElements,MaxElements);
  Exit;
EndIf
// Delaunay resolves the large conductor/earth size gradients.
Mesh.Algorithm = 5;
// A jump in permeability preserves nu*dA/dn but changes the normal
// derivative of the longitudinal potential. Keep the declared metal
// contour interval on each annulus with such a transmission interface.
FEMUniformMu = FEMMediumMu(0) == FEMMediumMu(1);
For mediumMaterial In {1:NumMaterialRegions}
  If(MaterialMu~{mediumMaterial} != FEMMediumMu(0)) FEMUniformMu = 0; EndIf
EndFor
// A copper curve on the boundary of a host uses that host's radial wave scale.
For medium In {0:1}
  If(medium == 0) FEMSideCurves() = CombinedBoundary{ Surface{FEMAirSurfaces()}; };
  Else FEMSideCurves() = CombinedBoundary{ Surface{FEMEarthSurfaces()}; }; EndIf
  For member In {0:#FEMSideCurves()-1}
    FEMSideCurve = Abs(FEMSideCurves(member)); FEMExteriorHost~{FEMSideCurve} = medium;
    If(!FEMUniformMu) FEMContourMu~{FEMSideCurve} = FEMMediumMu(medium); EndIf
  EndFor
EndFor
If(!FEMUniformMu)
  For mediumMaterial In {1:NumMaterialRegions}
    FEMMagneticSurfaces() = Physical Surface{MaterialRegionTags(mediumMaterial-1)};
    FEMMagneticBoundary() = CombinedBoundary{ Surface{FEMMagneticSurfaces()}; };
    For member In {0:#FEMMagneticBoundary()-1}
      FEMMagneticCurve = Abs(FEMMagneticBoundary(member));
      If(Exists(FEMContourMu~{FEMMagneticCurve}))
        If(FEMContourMu~{FEMMagneticCurve} != MaterialMu~{mediumMaterial})
          FEMMuJump~{FEMMagneticCurve} = 1;
        EndIf
      Else
        FEMContourMu~{FEMMagneticCurve} = MaterialMu~{mediumMaterial};
      EndIf
    EndFor
  EndFor
EndIf
// The size of a point is the smallest size of the regions that it bounds.
For region In {0:NumPhysicalRegions-1}
  For member In {0:#FEMRegionPoints~{region}()-1}
    FEMPoint = FEMRegionPoints~{region}(member);
    If(!Exists(FEMPointSize~{FEMPoint})) FEMPointSize~{FEMPoint} = RegionSize~{region};
    Else FEMPointSize~{FEMPoint} = Min(FEMPointSize~{FEMPoint},RegionSize~{region}); EndIf
  EndFor
EndFor
// The transfinite law of the curve FEMCurve: FEMCurveNodes~{FEMCurve} nodes, uniform (FEMCurveLaw~{FEMCurve} 0), in a
// progression (1) or a bump (2) of the coefficient FEMCurveCoefficient~{FEMCurve}.
Macro FEMCurveLaw
  If(FEMCurveLaw~{FEMCurve} == 2)
    Transfinite Curve {FEMCurve} = FEMCurveNodes~{FEMCurve} Using Bump FEMCurveCoefficient~{FEMCurve};
  ElseIf(FEMCurveLaw~{FEMCurve} == 1)
    Transfinite Curve {FEMCurve} = FEMCurveNodes~{FEMCurve} Using Progression FEMCurveCoefficient~{FEMCurve};
  Else
    Transfinite Curve {FEMCurve} = FEMCurveNodes~{FEMCurve};
  EndIf
Return
// The size on the path of the field of the buried cable FEMFocus to the object at the distance FEMSecond, an
// expression in x and y (below).
Macro FEMTransferSize
  FEMTransferField = newf; Field[FEMTransferField] = MathEval;
  Field[FEMTransferField].F = StrCat[Sprintf("Min(%.17g,%.17g*Exp(Min(%.17g,%.17g*Max(0,Sqrt((x-(%.17g))^2+(y-(%.17g))^2)+",
    FEMRemote,FEMWave,FEMMaxGrowth,FEMAlpha,CableX(FEMFocus),CableY(FEMFocus)),FEMSecond,
    Sprintf("-%.17g)/%g)))",FEMResolved,2*FEMOrder)];
  FEMCouplingFields() += {FEMTransferField};
Return
// The wave size FEMWave of the functions of the order FEMOrder on the faces FEMWaveSurfaces of the medium.
Macro FEMWaveSize
  // In a decaying earth the size grows geometrically with the distance from the cables.
  If(medium == 1 && FEMKappaA~{1} > 0)
    FEMWaveField = newf; Field[FEMWaveField] = MathEval;
    Field[FEMWaveField].F = StrCat[Sprintf("Min(%.17g,%.17g*Exp(Min(%.17g,%.17g/2*",FEMRemote,FEMWave,Log(FEMRemote/FEMWave),FEMKappaA~{1}),
      FEMSourceDistance,")))"];
    // The transfer envelope along a path from s to r is proportional to
    // exp(-alpha*(d_s+d_r)). The product of two P2 gradient errors is O(h^4).
    // Capping the resolved separation at -log(eps)/alpha makes the size
    // continuous where transmission reaches double precision.
    // At the allowed relative field error tau, the estimated absolute
    // interpolation error of a unit transfer is tau exp(-alpha d).
    // Stop extending the resolved path when that error is one binary64 ulp.
    FEMAlpha = FEMKappaA~{1}; FEMReach = Max(0,Log(ConductorGeometryTolerance/(2^-52)))/FEMAlpha;
    FEMMaxGrowth = Log(FEMRemote/FEMWave);
    FEMCouplingFields() = {FEMWaveField};
    // The paths end at the interface, at the distance -y in the earth, at the measurement line of each terminal in
    // the earth, the vertical at FEMRX below FEMTop, and at each other buried cable, from its centre.
    For cable In {0:NumCables-1}
      If(CableY(cable)<0)
        FEMFocus = cable; FEMCR = CableRadius(cable);
        FEMSecond = "(-y)";
        FEMResolved = Min(-CableY(cable),FEMCR+FEMReach/(2-FEMAirConductor));
        Call FEMTransferSize;
        For target In {0:NumTerminals-1}
          FEMRX = FEMTargetX~{target}(#FEMTargetX~{target}()-1);
          FEMTop = Min(0,FEMTargetY~{target}(#FEMTargetY~{target}()-1));
          FEMSeparation = Sqrt((CableX(cable)-FEMRX)^2+Max(0,CableY(cable)-FEMTop)^2);
          FEMResolved = Min(FEMSeparation,FEMCR+FEMReach);
          FEMSecond = Sprintf("Sqrt((x-(%.17g))^2+Max(0,y-(%.17g))^2)",FEMRX,FEMTop); Call FEMTransferSize;
        EndFor
        For other In {cable+1:NumCables-1}
          If(CableY(other)<0)
            FEMSeparation = Sqrt((CableX(cable)-CableX(other))^2+(CableY(cable)-CableY(other))^2);
            FEMResolved = Min(FEMSeparation,FEMCR+CableRadius(other)+FEMReach);
            FEMSecond = Sprintf("Sqrt((x-(%.17g))^2+(y-(%.17g))^2)",CableX(other),CableY(other)); Call FEMTransferSize;
          EndIf
        EndFor
      EndIf
    EndFor
    FEMWaveField = newf; Field[FEMWaveField] = Min;
    Field[FEMWaveField].FieldsList = {FEMCouplingFields()};
  Else
    FEMDistance = newf; Field[FEMDistance] = MathEval; Field[FEMDistance].F = StrCat[FEMSourceDistance];
    FEMWaveField = newf; Field[FEMWaveField] = Threshold;
    Field[FEMWaveField].InField = FEMDistance; Field[FEMWaveField].SizeMin = FEMWave;
    Field[FEMWaveField].SizeMax = FEMRemote; Field[FEMWaveField].DistMin = FEMDecay;
    Field[FEMWaveField].DistMax = 2*FEMDecay;
  EndIf
  FEMField = newf; Field[FEMField] = Restrict; Field[FEMField].InField = FEMWaveField;
  Field[FEMField].IncludeBoundary = 1; Field[FEMField].SurfacesList = {FEMWaveSurfaces()}; FEMBackground() += {FEMField};
Return
// The size grows from FEMSize on the curves FEMSizeCurves by MeshGrowthSlope per unit of distance up to
// MeshRemoteMax, the growth of the faces around a size. The distance samples each curve at FEMSampling points.
Macro FEMGrowth
  FEMDistance = newf; Field[FEMDistance] = Distance;
  Field[FEMDistance].CurvesList = {FEMSizeCurves()}; Field[FEMDistance].Sampling = FEMSampling;
  FEMField = newf; Field[FEMField] = Threshold; Field[FEMField].InField = FEMDistance;
  Field[FEMField].SizeMin = FEMSize; Field[FEMField].SizeMax = MeshRemoteMax; Field[FEMField].DistMin = 0;
  Field[FEMField].DistMax = Max(FEMSize,(MeshRemoteMax-FEMSize)/MeshGrowthSlope);
Return
FEMBackground() = {};
// A passive region has its size on its faces and on the curves embedded in them. Gmsh meshes the curves before the
// faces, from the size fields alone. At the distance d from the curves of a region of size h,
// a curve has at most h + MeshGrowthSlope d, the growth of the faces around that region.
FEMSizes() = {};
For region In {0:NumPhysicalRegions-1}
  FEMSizes() += {RegionSize~{region}};
EndFor
FEMSizes() = Unique(FEMSizes()); FEMAllCurves() = Curve{:}; FEMAllSurfaces() = Surface{:};
For size In {0:#FEMSizes()-1}
  FEMSizeCurves() = {}; FEMSizeSurfaces() = {};
  For region In {0:NumPhysicalRegions-1}
    If(RegionSize~{region} == FEMSizes(size))
      FEMSizeCurves() += {FEMRegionCurves~{region}()};
      If(FEMPassive~{region}) FEMSizeSurfaces() += {FEMRegionSurfaces~{region}()}; EndIf
    EndIf
  EndFor
  If(#FEMSizeSurfaces())
    FEMField = newf; Field[FEMField] = Constant; Field[FEMField].VIn = FEMSizes(size);
    Field[FEMField].SurfacesList = {FEMSizeSurfaces()}; FEMBackground() += {FEMField};
  EndIf
  FEMSize = FEMSizes(size); FEMSampling = 100; Call FEMGrowth;
  FEMRestrict = newf; Field[FEMRestrict] = Restrict; Field[FEMRestrict].InField = FEMField;
  Field[FEMRestrict].CurvesList = {FEMAllCurves()}; FEMBackground() += {FEMRestrict};
EndFor
For cable In {0:NumCables-1}
  FEMSizeCurves() = {FEMCableCurves~{cable}()}; FEMSize = CableSize~{cable}; FEMSampling = 100;
  Call FEMGrowth;
  FEMBackground() += {FEMField};
EndFor
// The regions of the cables have at most the bulk size.
FEMField = newf; Field[FEMField] = Constant; Field[FEMField].VIn = MeshBulk;
Field[FEMField].SurfacesList = {FEMMaterialSurfaces()}; FEMBackground() += {FEMField};
For medium In {0:1}
  FEMMeasurementSources~{medium}() = {};
  If(medium == 0)
    FEMSurfaces() = {FEMAirSurfaces(),FEMAirPml()}; FEMRemote = MeshRemoteAir; FEMWave = MeshWaveAir; FEMDecay = MeshDecayAir;
  Else
    FEMSurfaces() = {FEMEarthSurfaces(),FEMEarthPml()}; FEMRemote = MeshRemoteEarth; FEMWave = MeshWaveEarth; FEMDecay = MeshDecayEarth;
  EndIf
  // The medium has its remote size.
  FEMField = newf; Field[FEMField] = Constant; Field[FEMField].VIn = FEMRemote;
  Field[FEMField].SurfacesList = {FEMSurfaces()}; FEMBackground() += {FEMField};
  If(FEMWave < FEMRemote)
    // The distance from the cables, FEMSourceDistance, an expression. A MathEval field cannot read another one, since
    // Gmsh evaluates each in one critical section.
    FEMDistance = newf; Field[FEMDistance] = Distance;
    Field[FEMDistance].CurvesList = {FEMCableCurves()}; Field[FEMDistance].Sampling = 200;
    FEMSourceDistance = Sprintf("F%g",FEMDistance);
    // The distance from the footprint of each cable on the interface, the segment of half-width
    // FEMCableWaveFootprint above it. The band of the earth's layer (geometry.geo) replaces it in the earth.
    If(medium == 0 || FEMBandDepth == 0)
    For cable In {0:NumCables-1}
      FEMSourceDistance = StrCat["Min(",FEMSourceDistance,
        Sprintf(",Sqrt(Max(0,Abs(x-(%.17g))-%.17g)^2+y^2))",CableX(cable),FEMCableWaveFootprint~{cable})];
    EndFor
    EndIf
    // In a decaying earth around buried cables, the direct earth has functions of the third order (helmholtz.pro) and
    // its own wave size, below. The second-order size covers the rest of the medium.
    FEMThirdOrder = medium == 1 && FEMKappaA~{1} > 0 && #FEMChargeSurfaces() > 0;
    FEMOrder = 2; FEMWaveSurfaces() = {FEMSurfaces()};
    If(FEMThirdOrder) FEMWaveSurfaces() = {FEMEarthPml(),FEMChargeSurfaces(),FEMEarthPockets()}; EndIf
    Call FEMWaveSize;
    FEMMeasurementSources~{medium}() += {FEMWaveField};
    If(FEMThirdOrder)
      // On a uniform line the leading relative wavenumber errors of conforming P2 and P3 are -(kh)^4/1440 and
      // -(kh)^6/201600. Equating these interpolation estimates gives (k h3)^6 = 140 (k h2)^4.
      FEMK = FEMKappaMagnitude~{1};
      FEMWave = Min(FEMRemote,Max(FEMWave,(140*(FEMK*FEMWave)^4)^(1./6.)/FEMK));
      FEMOrder = 3; FEMWaveSurfaces() = {FEMEarthSurface()};
      Call FEMWaveSize;
    EndIf
  EndIf
EndFor
// The skin of a conductor. Its skin depth delta and its phase rate beta follow from sqrt(z y) = 1/delta + j beta. A
// graded layer of elements along its contour, of depth e = min(n_s delta, f w) or the depth of its strips, has N
// elements that grow by the ratio g from the first size h1. h1 resolves the skin depth with n_delta elements, and is
// at most FEMCap, the width w divided among the elements across it: two intervals between the nodes of a
// second-order edge, one in strips. Gmsh extrudes the layer inward from the contour where the skin depth is below
// the width and the conductor has no strips.
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    material = FEMConductorMaterial~{region};
    FEMSigma = MaterialYRe~{material};
    FEMB = MaterialYIm~{material};
    FEMH = Sqrt(FEMSigma^2+FEMB^2); FEMMu = MaterialMu~{material};
    If(FEMB >= 0 && FEMH+FEMB > 0) FEMDecay~{region} = Abs(FEMSigma)*Sqrt(FEMOmega*FEMMu/(2*(FEMH+FEMB)));
    Else FEMDecay~{region} = Sqrt(FEMOmega*FEMMu*(FEMH-FEMB)/2); EndIf
    FEMPhase~{region} = Sqrt(FEMOmega*FEMMu*(FEMH+FEMB)/2);
    FEMDelta~{region} = 1e300; If(FEMDecay~{region} > 0) FEMDelta~{region} = 1/FEMDecay~{region}; EndIf
    FEMWidth = RegionWidth~{region};
    FEMCap~{region} = 2*MeshSizeFactor*FEMWidth/RegionDivisions~{region};
    If(FEMConductorStrips~{region}) FEMCap~{region} = MeshSizeFactor*FEMWidth/RegionDivisions~{region}; EndIf
    FEMExtent = Min(ConductorSkinDepths*FEMDelta~{region},RegionFraction~{region}*FEMWidth);
    If(FEMConductorStrips~{region}) FEMExtent = FEMStripDepth~{region}; EndIf
    FEMFirst = Min(MeshSizeFactor*2*FEMDelta~{region}/ConductorSkinDepthElements,FEMCap~{region});
    FEMLayers = 0;
    If(FEMExtent > 0)
      If(ConductorMeshGrowth == 1)
        FEMLayers = Ceil(FEMExtent/FEMFirst); FEMFirst = FEMExtent/FEMLayers;
      Else
        FEMLayers = Ceil(Log(1+(ConductorMeshGrowth-1)*FEMExtent/FEMFirst)/Log(ConductorMeshGrowth));
        FEMFirst = FEMExtent*(ConductorMeshGrowth-1)/(ConductorMeshGrowth^FEMLayers-1);
      EndIf
    EndIf
    FEMExtent~{region} = FEMExtent; FEMFirst~{region} = FEMFirst; FEMConductorLayers~{region} = FEMLayers;
    If(FEMDelta~{region} < FEMWidth && !FEMConductorStrips~{region} && FEMExtent > 0)
      FEMLayer = newf; Field[FEMLayer] = BoundaryLayer;
      Field[FEMLayer].CurvesList = {FEMRegionCurves~{region}()};
      Field[FEMLayer].Size = FEMFirst; Field[FEMLayer].Ratio = ConductorMeshGrowth;
      Field[FEMLayer].Thickness = FEMExtent*(1+1e-8); Field[FEMLayer].Quads = 0;
      FEMExcluded() = {FEMAllSurfaces()}; FEMExcluded() -= {FEMRegionSurfaces~{region}()};
      Field[FEMLayer].ExcludedSurfacesList = {FEMExcluded()}; BoundaryLayer Field = FEMLayer;
    EndIf
  EndIf
EndFor
// The bulk of a conductor. Its interior, inside the parallels where it has strips, has the size min(2h, FEMCap), and
// where w/delta <= n_s at most two intervals of a second-order edge for twelve elements per wavelength 2 pi/beta of
// the field in the metal. A region without layers whose skin depth is below its width, a pressed wire, grows instead
// from h1 on the skin of its terminal to that size by the ratio g for each element crossed. Regions of equal sizes
// share one field, and the graded regions of one terminal share the distance to its skin.
FEMSkinGroups = 0; FEMBulkGroups = 0;
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    FEMBulk = Min(2*RegionSize~{region},FEMCap~{region});
    If(FEMDecay~{region}*RegionWidth~{region} <= ConductorSkinDepths && FEMPhase~{region} > 0)
      FEMBulk = Min(FEMBulk,2*MeshSizeFactor*2*Pi/(12*FEMPhase~{region}));
    EndIf
    FEMFirst = FEMFirst~{region};
    FEMSkinGraded~{region} = FEMExtent~{region} == 0 && FEMDelta~{region} < RegionWidth~{region} && FEMFirst < FEMBulk;
    If(FEMSkinGraded~{region})
      FEMGroup = -1;
      For group In {0:FEMSkinGroups-1}
        If(FEMSkinGroupTerminal~{group} == FEMConductorTerminal~{region} && FEMSkinGroupFirst~{group} == FEMFirst && FEMSkinGroupBulk~{group} == FEMBulk) FEMGroup = group; EndIf
      EndFor
      If(FEMGroup < 0)
        FEMGroup = FEMSkinGroups; FEMSkinGroups += 1;
        FEMSkinGroupTerminal~{FEMGroup} = FEMConductorTerminal~{region};
        FEMSkinGroupFirst~{FEMGroup} = FEMFirst; FEMSkinGroupBulk~{FEMGroup} = FEMBulk;
        FEMSkinGroupSurfaces~{FEMGroup}() = {};
      EndIf
      FEMSkinGroupSurfaces~{FEMGroup}() += {FEMRegionSurfaces~{region}()};
    EndIf
    FEMGroup = -1;
    For group In {0:FEMBulkGroups-1}
      If(FEMBulkGroupSize~{group} == FEMBulk) FEMGroup = group; EndIf
    EndFor
    If(FEMGroup < 0)
      FEMGroup = FEMBulkGroups; FEMBulkGroups += 1;
      FEMBulkGroupSize~{FEMGroup} = FEMBulk; FEMBulkGroupSurfaces~{FEMGroup}() = {};
    EndIf
    FEMBulkGroupSurfaces~{FEMGroup}() += {FEMConductorBulkSurfaces~{region}()};
  EndIf
EndFor
For group In {0:FEMBulkGroups-1}
  FEMField = newf; Field[FEMField] = Constant; Field[FEMField].VIn = FEMBulkGroupSize~{group};
  Field[FEMField].SurfacesList = {FEMBulkGroupSurfaces~{group}()}; FEMBackground() += {FEMField};
EndFor
For group In {0:FEMSkinGroups-1}
  terminal = FEMSkinGroupTerminal~{group};
  FEMDistance = newf; Field[FEMDistance] = Distance;
  Field[FEMDistance].CurvesList = {FEMTerminalSkin~{terminal}()};
  Field[FEMDistance].Sampling = Max(100,Ceil(16*FEMTerminalSkinLength~{terminal}/FEMSkinGroupFirst~{group}));
  FEMGraded = newf; Field[FEMGraded] = Threshold;
  Field[FEMGraded].InField = FEMDistance; Field[FEMGraded].SizeMin = FEMSkinGroupFirst~{group};
  Field[FEMGraded].SizeMax = FEMSkinGroupBulk~{group}; Field[FEMGraded].DistMin = 0;
  Field[FEMGraded].DistMax = 1e300;
  If(ConductorMeshGrowth > 1) Field[FEMGraded].DistMax = (FEMSkinGroupBulk~{group}-FEMSkinGroupFirst~{group})/(ConductorMeshGrowth-1); EndIf
  FEMField = newf; Field[FEMField] = Restrict;
  Field[FEMField].InField = FEMGraded; Field[FEMField].IncludeBoundary = 1;
  Field[FEMField].SurfacesList = {FEMSkinGroupSurfaces~{group}()}; FEMBackground() += {FEMField};
EndFor
// The contours of a conductor. Two full turns, one at each radius, identify a circular conducting annulus. Its
// normal skin-depth grid and its tangential interpolation grid are independent, and two linear tangential intervals
// fit one P2 edge: with no jump of permeability on its outline its tangential size is 2h.
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    FEMWidth = RegionWidth~{region};
    FEMMetalTurns = 0; FEMRingArcs = 1; FEMContinuousMu = 1;
    FEMSmallRadius = 0; FEMLargeRadius = 0;
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMMetalCurve = Abs(FEMRegionCurves~{region}(arc));
      If(Exists(FEMMuJump~{FEMMetalCurve})) FEMContinuousMu = 0; EndIf
      FEMArcTurn = FEMConductorArcFractions~{region}(arc);
      If(FEMArcTurn > 0)
        FEMArcRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMArcTurn);
        If(FEMMetalTurns == 0) FEMSmallRadius = FEMArcRadius; EndIf
        FEMSmallRadius = Min(FEMSmallRadius,FEMArcRadius);
        FEMLargeRadius = Max(FEMLargeRadius,FEMArcRadius);
        FEMMetalTurns += FEMArcTurn;
      Else
        FEMRingArcs = 0;
      EndIf
    EndFor
    FEMTangential~{region} = RegionSize~{region};
    If(FEMContinuousMu && FEMRingArcs && Abs(FEMMetalTurns-2) < #FEMRegionCurves~{region}()*Sqrt(2^-52) && FEMLargeRadius-FEMSmallRadius > CADGeometryTolerance && Abs(FEMLargeRadius-FEMSmallRadius-FEMWidth) <= CADGeometryTolerance)
      FEMTangential~{region} = Mesh.ElementOrder*RegionSize~{region};
    EndIf
    FEMFirst = FEMFirst~{region}; FEMLayers = FEMConductorLayers~{region};
    FEMSide = FEMTangential~{region};
    If(FEMSkinGraded~{region}) FEMSide = Min(FEMSide,FEMFirst); EndIf
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMCurve = FEMRegionCurves~{region}(arc);
      // The size field alone spaces a curve of a graded region inside the metal of its
      // terminal. Its count is the one of the ungraded region, for the sizes around it.
      If(FEMSkinGraded~{region} && !FEMConductorSkin~{region}(arc))
      If(!Exists(FEMCurveNodes~{FEMCurve}))
        FEMCurveNodes~{FEMCurve} = Ceil(FEMConductorArcLengths~{region}(arc)/RegionSize~{region})+1;
      EndIf
      Else
      FEMLocal = Ceil(FEMConductorArcLengths~{region}(arc)/FEMSide)+1;
      If(FEMConductorArcFractions~{region}(arc) > 0)
        FEMLayerSegments = 0;
        If(!ThinLayerStrips)
          FEMLayerThickness = FEMConductorLayerThickness~{region}(arc);
          If(FEMLayerThickness > 0)
            FEMLayerRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMConductorArcFractions~{region}(arc));
            Call FEMLayerSegments;
          EndIf
        EndIf
        // The chord displaces a circular boundary by O(R/N²). In the
        // host medium the fractional field perturbation also contains
        // |kappa| times this displacement. Preserve the CAD's fractional
        // geometry error over the radial spreading and propagation terms.
        FEMRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMConductorArcFractions~{region}(arc));
        FEMWaveSegments = FEMCurvedIntervals;
        FEMHost = -1;
        If(Exists(FEMExteriorHost~{FEMCurve})) FEMHost = FEMExteriorHost~{FEMCurve}; EndIf
        If(FEMHost >= 0)
          FEMWaveSegments = FEMCurvedIntervals*Sqrt(1+FEMRadius*FEMKappaMagnitude~{FEMHost});
        EndIf
        FEMAngularIntervals = Max(FEMWaveSegments,FEMLayerSegments)*FEMConductorArcFractions~{region}(arc);
        FEMAngular = Ceil(FEMAngularIntervals)+1;
        FEMArcNodes = Max(2,Max(FEMAngular,FEMLocal));
        FEMCurveSegments~{FEMCurve} = Max(FEMCurvedIntervals,2*Pi*FEMRadius/FEMTangential~{region});
        // An edge of the contour is an arc, and the edges of the skin layers beneath it are chords. Over the
        // height t of the element between them the Jacobian of the second-order map varies by 1+2s/t, with
        // s = R (Pi/N)^2/2 the sagitta of the arc for N edges per turn. N keeps s at most t.
        FEMFieldNodes~{FEMCurve} = FEMArcNodes;
        If(FEMLayers > 0)
          FEMSkinSegments = Pi*Sqrt(FEMRadius/(2*FEMFirst));
          FEMArcNodes = Max(FEMArcNodes,Ceil(FEMSkinSegments*FEMConductorArcFractions~{region}(arc))+1);
          FEMCurveSegments~{FEMCurve} = Max(FEMCurveSegments~{FEMCurve},FEMSkinSegments);
        EndIf
      Else FEMArcNodes = FEMLocal; EndIf
      // A curve of two conductor regions takes the larger count.
      If(Exists(FEMCurveNodes~{FEMCurve})) FEMArcNodes = Max(FEMArcNodes,FEMCurveNodes~{FEMCurve}); EndIf
      FEMCurveNodes~{FEMCurve} = FEMArcNodes; FEMCurveLaw~{FEMCurve} = 0; Call FEMCurveLaw;
      EndIf
    EndFor
  EndIf
EndFor
// The corners of a conductor with strips whose skin depth is below its width. A spoke longer than the strip depth
// ends at a corner of the contour, where the field of the skin turns. The corner keeps the smallest first layer h1
// of the conductors that meet there, and outside the region the size grows from it by MeshGrowthSlope.
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
  If(FEMConductorStrips~{region} > 0 && FEMDelta~{region} < RegionWidth~{region})
    FEMVertices() = {};
    For strip In {0:FEMStrips-1}
      If(FEMStripRegion~{strip} == region)
        For member In {0:#FEMStripSpokes~{strip}()-1}
          FEMCurve = Abs(FEMStripSpokes~{strip}(member));
          FEMEnds() = Boundary{ Curve{FEMCurve}; };
          FEMP() = Point{Abs(FEMEnds(0))}; FEMQ() = Point{Abs(FEMEnds(1))};
          FEMLength = Sqrt((FEMP(0)-FEMQ(0))^2+(FEMP(1)-FEMQ(1))^2+(FEMP(2)-FEMQ(2))^2);
          If(FEMLength > FEMExtent~{region}*(1+1e-8))
            For point In {0:#FEMRegionPoints~{region}()-1}
              FEMPoint = FEMRegionPoints~{region}(point);
              If(FEMPoint == Abs(FEMEnds(0)) || FEMPoint == Abs(FEMEnds(1)))
                FEMVertices() += {FEMPoint};
              EndIf
            EndFor
          EndIf
        EndFor
      EndIf
    EndFor
    FEMVertices() = Unique(FEMVertices());
    FEMFirst = FEMFirst~{region};
    For member In {0:#FEMVertices()-1}
      FEMPoint = FEMVertices(member);
      If(Exists(FEMVertexFirst~{FEMPoint})) FEMVertexFirst~{FEMPoint} = Min(FEMVertexFirst~{FEMPoint},FEMFirst);
      Else FEMVertexFirst~{FEMPoint} = FEMFirst; EndIf
    EndFor
    If(#FEMVertices())
      FEMDistance = newf; Field[FEMDistance] = Distance;
      Field[FEMDistance].PointsList = {FEMVertices()};
      FEMExtension = newf; Field[FEMExtension] = Threshold;
      Field[FEMExtension].InField = FEMDistance; Field[FEMExtension].SizeMin = FEMFirst;
      Field[FEMExtension].SizeMax = MeshRemoteMax; Field[FEMExtension].DistMin = 0;
      Field[FEMExtension].DistMax = (MeshRemoteMax-FEMFirst)/MeshGrowthSlope;
      FEMExcluded() = {FEMAllSurfaces()}; FEMExcluded() -= {FEMRegionSurfaces~{region}()};
      FEMField = newf; Field[FEMField] = Restrict;
      Field[FEMField].InField = FEMExtension; Field[FEMField].IncludeBoundary = 0;
      Field[FEMField].SurfacesList = {FEMExcluded()}; FEMBackground() += {FEMField};
    EndIf
  EndIf
  EndIf
EndFor
// A conductor curve that ends at a corner is graded from the smallest first layer there to its uniform spacing: a
// bump for two corners, a progression for one.
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMCurve = FEMRegionCurves~{region}(arc);
      If(!Exists(FEMCurveVisited~{FEMCurve}))
        FEMCurveVisited~{FEMCurve} = 1;
        FEMLength = FEMConductorArcLengths~{region}(arc);
        FEMIntervals = FEMCurveNodes~{FEMCurve}-1; FEMSpacing = FEMLength/FEMIntervals;
        FEMEnds() = Boundary{ Curve{FEMCurve}; };
        FEMVertex() = {0,0}; FEMFirst = 1e300;
        For point In {0:1}
          If(Exists(FEMVertexFirst~{Abs(FEMEnds(point))}))
            FEMVertex(point) = 1; FEMFirst = Min(FEMFirst,FEMVertexFirst~{Abs(FEMEnds(point))});
          EndIf
        EndFor
        If((FEMVertex(0) || FEMVertex(1)) && FEMFirst < FEMSpacing)
          If(FEMVertex(0) && FEMVertex(1))
            FEMBump = FEMFirst/FEMSpacing;
            FEMGrading = 4*(1-FEMBump)/FEMIntervals;
            FEMBump *= FEMGrading/(Exp(FEMGrading)-1); FEMRoot = Sqrt(1-FEMBump);
            FEMArcNodes = Ceil(FEMIntervals*Log((1+FEMRoot)/(1-FEMRoot))/(2*FEMRoot))+1;
            FEMCurveLaw~{FEMCurve} = 2; FEMCurveCoefficient~{FEMCurve} = FEMBump;
          Else
            FEMIntervals = Max(2,FEMIntervals); FEMSpacing = FEMLength/FEMIntervals;
            FEMGrading = (FEMLength-FEMFirst)/(FEMLength-FEMSpacing);
            FEMArcNodes = Ceil(1+Log(FEMSpacing/FEMFirst)/Log(FEMGrading))+1;
            If(FEMVertex(1)) FEMGrading = 1/FEMGrading; EndIf
            FEMCurveLaw~{FEMCurve} = 1; FEMCurveCoefficient~{FEMCurve} = FEMGrading;
          EndIf
          FEMCurveNodes~{FEMCurve} = FEMArcNodes; Call FEMCurveLaw;
        EndIf
      EndIf
    EndFor
  EndIf
EndFor
If(ThinLayerStrips)
// A thin passive annulus, a patch, has max(2, Ceil(2/m_h)) radial intervals across its thickness. Each of its arcs
// has at least max(n_q, 2 Pi R/h) elements per turn, with h the size of its region, and keeps FEMAnnularGapSegments,
// the count whose chords leave out of the patch at most the part tau of its area. An arc shared by two patches takes
// the counts of both, so each count stays a real number of elements per turn until every law has raised it.
For patch In {0:FEMAnnularPatches-1}
  region = FEMAnnularRegion~{patch};
  FEMAnnularRadialNodes~{patch} = Max(2,Ceil(2/MeshSizeFactor))+1;
  FEMAnnularGapSegments~{patch}() = {};
  For member In {0:1}
    FEMRadius = FEMAnnularRadius~{patch}-member*FEMAnnularThickness~{patch};
    FEMLayerRadius = FEMRadius; FEMLayerThickness = FEMAnnularThickness~{patch}; Call FEMLayerSegments;
    FEMAnnularGapSegments~{patch}() += {Max(FEMCurvedIntervals,FEMLayerSegments)};
    FEMSegments = Max(FEMCurvedIntervals,2*Pi*FEMRadius/RegionSize~{region});
    FEMCurve = FEMAnnularArcs~{patch}(member); FEMAnnularCurve~{FEMCurve} = 1;
    If(Exists(FEMCurveSegments~{FEMCurve})) FEMSegments = Max(FEMCurveSegments~{FEMCurve},FEMSegments); EndIf
    FEMCurveSegments~{FEMCurve} = FEMSegments;
  EndFor
EndFor
// A chain cannot contain more annular layers than are present in the CAD.
// The second sweep carries the raises at internal contacts along the chains.
For sweep In {0:1}
  For pass In {0:FEMAnnularLayers-1}
    For patch In {0:FEMAnnularPatches-1}
      FEMOuter = FEMAnnularArcs~{patch}(0); FEMInner = FEMAnnularArcs~{patch}(1);
      FEMSpacing = 2*Pi*Min(FEMAnnularRadius~{patch}/FEMCurveSegments~{FEMOuter},(FEMAnnularRadius~{patch}-FEMAnnularThickness~{patch})/FEMCurveSegments~{FEMInner});
      FEMAnnularThin~{patch} = FEMAnnularThickness~{patch}/(FEMAnnularRadialNodes~{patch}-1) < FEMSpacing;
      If(FEMAnnularThin~{patch})
        FEMSegments = Max(FEMCurveSegments~{FEMOuter},FEMCurveSegments~{FEMInner});
        FEMCurveSegments~{FEMOuter} = FEMSegments; FEMCurveSegments~{FEMInner} = FEMSegments;
      Else
        // Unaligned layers retain their independent boundary chord-sag bounds.
        FEMCurveSegments~{FEMOuter} = Max(FEMCurveSegments~{FEMOuter},FEMAnnularGapSegments~{patch}(0));
        FEMCurveSegments~{FEMInner} = Max(FEMCurveSegments~{FEMInner},FEMAnnularGapSegments~{patch}(1));
      EndIf
    EndFor
  EndFor
  If(sweep == 0)
    // Where a circle touches the inside of a larger circle, the larger arc's first chord
    // leaves the contact strictly inside the smaller arc's first chord.
    For patch In {0:FEMAnnularPatches-1}
      FEMPairs = #FEMAnnularContacts~{patch}()/2;
      For pair In {0:FEMPairs-1}
        FEMLarger = FEMAnnularContacts~{patch}(2*pair); FEMSmaller = FEMAnnularContacts~{patch}(2*pair+1);
        FEMLargerFraction = FEMAnnularContactFractions~{patch}(2*pair);
        FEMSmallerFraction = FEMAnnularContactFractions~{patch}(2*pair+1);
        // The smaller arc's count: a patch arc's from its segments, else its declared count,
        // else a circle's base count, declared here.
        If(Exists(FEMAnnularCurve~{FEMSmaller}))
          FEMIntervals = FEMCurveSegments~{FEMSmaller}*FEMSmallerFraction;
          FEMSmallerIntervals = Ceil(FEMIntervals);
        Else
          If(!Exists(FEMCurveNodes~{FEMSmaller}))
            FEMIntervals = FEMCurvedIntervals*FEMSmallerFraction;
            FEMCurveNodes~{FEMSmaller} = Ceil(FEMIntervals)+1;
            FEMCurve = FEMSmaller; FEMCurveLaw~{FEMCurve} = 0; Call FEMCurveLaw;
          EndIf
          FEMSmallerIntervals = FEMCurveNodes~{FEMSmaller}-1;
        EndIf
        FEMSmallerAngle = 2*Pi*FEMSmallerFraction/FEMSmallerIntervals;
        FEMLeast = Floor(2*Pi*FEMLargerFraction/(FEMSmallerAngle-2*FEMAngularMatch))+1;
        // The larger arc takes the least count that meets the order: a patch arc through its
        // segments, any other arc through its declared count, a circle's base count first.
        If(Exists(FEMAnnularCurve~{FEMLarger}))
          FEMIntervals = FEMCurveSegments~{FEMLarger}*FEMLargerFraction;
          If(Ceil(FEMIntervals) < FEMLeast)
            FEMCurveSegments~{FEMLarger} = FEMLeast/FEMLargerFraction;
          EndIf
        Else
          If(!Exists(FEMCurveNodes~{FEMLarger}))
            FEMIntervals = FEMCurvedIntervals*FEMLargerFraction;
            FEMCurveNodes~{FEMLarger} = Ceil(FEMIntervals)+1;
          EndIf
          If(FEMCurveNodes~{FEMLarger}-1 < FEMLeast) FEMCurveNodes~{FEMLarger} = FEMLeast+1; EndIf
          FEMCurve = FEMLarger; FEMCurveLaw~{FEMCurve} = 0; Call FEMCurveLaw;
        EndIf
      EndFor
    EndFor
  EndIf
EndFor
For patch In {0:FEMAnnularPatches-1}
  For member In {0:1}
    FEMCurve = FEMAnnularArcs~{patch}(member);
    FEMIntervals = FEMCurveSegments~{FEMCurve}*FEMAnnularFraction~{patch};
    FEMCurveNodes~{FEMCurve} = Ceil(FEMIntervals)+1;
    FEMCurveLaw~{FEMCurve} = 0; Call FEMCurveLaw;
  EndFor
  If(FEMAnnularThin~{patch})
    Transfinite Curve {FEMAnnularSpokes~{patch}()} = FEMAnnularRadialNodes~{patch};
    Transfinite Surface {FEMAnnularSurface~{patch}} = {FEMAnnularCorners~{patch}()} AlternateLeft;
  EndIf
EndFor
// Every recorded contact meets the order once every count is declared.
For patch In {0:FEMAnnularPatches-1}
  FEMPairs = #FEMAnnularContacts~{patch}()/2;
  For pair In {0:FEMPairs-1}
    FEMLarger = FEMAnnularContacts~{patch}(2*pair); FEMSmaller = FEMAnnularContacts~{patch}(2*pair+1);
    FEMLargerAngle = 2*Pi*FEMAnnularContactFractions~{patch}(2*pair)/(FEMCurveNodes~{FEMLarger}-1);
    FEMSmallerAngle = 2*Pi*FEMAnnularContactFractions~{patch}(2*pair+1)/(FEMCurveNodes~{FEMSmaller}-1);
    If(FEMLargerAngle >= FEMSmallerAngle-2*FEMAngularMatch)
      Error("Curve %g touches the inside of curve %g with intervals the mesh does not order", FEMSmaller, FEMLarger);
    EndIf
  EndFor
EndFor
EndIf
// Each strip's parallel takes the intervals of its outline: piece by piece with the outline's
// law where both have as many pieces, so the strip's layers stay normal to the outline; else
// shared among its pieces by their lengths, each piece keeping one interval for every piece
// after it. Its spokes take the layer count of its region, graded from the outline.
For strip In {0:FEMStrips-1}
  region = FEMStripRegion~{strip};
  If(#FEMStripOuterCurves~{strip}() == #FEMStripInnerCurves~{strip}())
  For member In {0:#FEMStripOuterCurves~{strip}()-1}
    FEMCurve = FEMStripOuterCurves~{strip}(member); FEMPiece = FEMStripInnerCurves~{strip}(member);
    FEMCurveNodes~{FEMPiece} = FEMCurveNodes~{FEMCurve}; FEMCurveLaw~{FEMPiece} = 0;
    If(Exists(FEMCurveLaw~{FEMCurve})) FEMCurveLaw~{FEMPiece} = FEMCurveLaw~{FEMCurve}; EndIf
    If(FEMCurveLaw~{FEMPiece}) FEMCurveCoefficient~{FEMPiece} = FEMCurveCoefficient~{FEMCurve}; EndIf
    If(FEMCurveLaw~{FEMPiece} == 1)
      // The piece and its outline run the same way when their chords agree.
      FEMEnds() = Boundary{ Curve{FEMCurve}; }; FEMP() = Point{Abs(FEMEnds(0))}; FEMQ() = Point{Abs(FEMEnds(1))};
      FEMEnds() = Boundary{ Curve{FEMPiece}; }; FEMR() = Point{Abs(FEMEnds(0))}; FEMS() = Point{Abs(FEMEnds(1))};
      If((FEMQ(0)-FEMP(0))*(FEMS(0)-FEMR(0))+(FEMQ(1)-FEMP(1))*(FEMS(1)-FEMR(1)) < 0)
        FEMCurveCoefficient~{FEMPiece} = 1/FEMCurveCoefficient~{FEMCurve};
      EndIf
    EndIf
    FEMCurve = FEMPiece; Call FEMCurveLaw;
  EndFor
  Else
  FEMIntervals = 0;
  For member In {0:#FEMStripOuterCurves~{strip}()-1}
    FEMCurve = FEMStripOuterCurves~{strip}(member);
    FEMIntervals += FEMCurveNodes~{FEMCurve}-1;
  EndFor
  FEMLength = 0;
  For member In {0:#FEMStripInnerCurves~{strip}()-1}
    FEMLength += FEMStripInnerLengths~{strip}(member);
  EndFor
  FEMRemainder = FEMIntervals;
  For member In {0:#FEMStripInnerCurves~{strip}()-2}
    FEMCurve = FEMStripInnerCurves~{strip}(member);
    FEMCurveNodes~{FEMCurve} = Max(1,Min(Round(FEMIntervals*FEMStripInnerLengths~{strip}(member)/FEMLength),FEMRemainder-(#FEMStripInnerCurves~{strip}()-1-member)))+1;
    FEMCurveLaw~{FEMCurve} = 0; Call FEMCurveLaw;
    FEMRemainder -= FEMCurveNodes~{FEMCurve}-1;
  EndFor
  If(FEMRemainder < 1)
    Error("Strip %g of region %g has fewer outline intervals than parallel pieces", strip, region);
  EndIf
  FEMCurve = FEMStripInnerCurves~{strip}(#FEMStripInnerCurves~{strip}()-1);
  FEMCurveNodes~{FEMCurve} = FEMRemainder+1; FEMCurveLaw~{FEMCurve} = 0; Call FEMCurveLaw;
  EndIf
  Transfinite Curve {FEMStripSpokes~{strip}()} = FEMConductorLayers~{region}+1 Using Progression ConductorMeshGrowth;
  Transfinite Surface {FEMStripSurface~{strip}} = {FEMStripCorners~{strip}()} AlternateLeft;
EndFor
// A curve between two layers of a cable keeps the spacing of the chords of its layer, FEMLayerSegments per turn or
// the count of the arc of its patch, where that spacing is below the size of the points and the cables on it. The
// size grows from it by MeshGrowthSlope into the faces around. Curves of one spacing share one field, since the field
// of the union of curves is the minimum of their fields.
FEMLayerGroups = 0;
For boundary In {0:#FEMLayerBoundaryCurves()-1}
  FEMLayerRadius = FEMLayerBoundaryRadii(boundary);
  FEMLayerCurve = FEMLayerBoundaryCurves(boundary);
  If(ThinLayerStrips)
    FEMLayerSegments = FEMCurveSegments~{FEMLayerCurve};
    FEMLayerFraction = FEMLayerBoundaryFractions(boundary);
  Else
    FEMLayerThickness = FEMLayerBoundaryThicknesses(boundary);
    Call FEMLayerSegments;
    FEMLayerFraction = 1;
  EndIf
  FEMLayerSpacing = 2*Pi*FEMLayerRadius/FEMLayerSegments;
  FEMExistingSpacing = 1e300;
  For member In {0:#FEMLayerBoundaryPoints~{boundary}()-1}
    FEMPoint = FEMLayerBoundaryPoints~{boundary}(member);
    FEMExistingSpacing = Min(FEMExistingSpacing,FEMPointSize~{FEMPoint});
  EndFor
  For member In {0:#FEMLayerBoundaryCables~{boundary}()-1}
    cable = FEMLayerBoundaryCables~{boundary}(member);
    FEMExistingSpacing = Min(FEMExistingSpacing,CableSize~{cable});
  EndFor
  If(FEMLayerSpacing < FEMExistingSpacing)
    FEMGroup = -1;
    For group In {0:FEMLayerGroups-1}
      If(Abs(FEMLayerGroupSpacing~{group}-FEMLayerSpacing) <= 1e-12*FEMLayerSpacing) FEMGroup = group; EndIf
    EndFor
    If(FEMGroup < 0)
      FEMGroup = FEMLayerGroups; FEMLayerGroups += 1;
      FEMLayerGroupSpacing~{FEMGroup} = FEMLayerSpacing; FEMLayerGroupIntervals~{FEMGroup} = FEMLayerSegments*FEMLayerFraction;
      FEMLayerGroupCurves~{FEMGroup}() = {};
    EndIf
    FEMLayerGroupSpacing~{FEMGroup} = Min(FEMLayerGroupSpacing~{FEMGroup},FEMLayerSpacing);
    FEMLayerGroupIntervals~{FEMGroup} = Max(FEMLayerGroupIntervals~{FEMGroup},FEMLayerSegments*FEMLayerFraction);
    FEMLayerGroupCurves~{FEMGroup}() += {FEMLayerCurve};
  EndIf
EndFor
For group In {0:FEMLayerGroups-1}
  // Sampling is per CAD curve, so use arc intervals rather than a full turn.
  FEMSizeCurves() = {FEMLayerGroupCurves~{group}()}; FEMSize = FEMLayerGroupSpacing~{group};
  FEMSampling = Max(100,Ceil(16*FEMLayerGroupIntervals~{group})); Call FEMGrowth;
  FEMBackground() += {FEMField};
EndFor
// The size grows from the spacing of the final counts on the contour of each conductor, for the measurement lines
// (below). Gmsh meshes their curves before the faces, when an Extend field of the contour has no mesh to read, so the
// spacing is declared from the counts. Contours of one spacing share one field.
FEMContourGroups = 0;
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    FEMContourSize = FEMTangential~{region};
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMCurve = FEMRegionCurves~{region}(arc);
      // Keep finer angular currents on copper that touches the exterior medium.
      // Internal layer matching can subdivide a smooth dielectric jacket without
      // adding any angular variation to its exterior monopole.
      FEMMetalCurve~{FEMCurve} = FEMConductorArcFractions~{region}(arc);
      If(FEMMetalCurve~{FEMCurve} > 0)
        FEMMetalRadius~{FEMCurve} = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMMetalCurve~{FEMCurve});
      EndIf
      If(ThinLayerStrips && Exists(FEMAnnularCurve~{FEMCurve}))
        FEMRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMConductorArcFractions~{region}(arc));
        FEMContourSize = Min(FEMContourSize,2*Pi*FEMRadius/FEMCurveSegments~{FEMCurve});
      Else FEMContourSize = Min(FEMContourSize,FEMConductorArcLengths~{region}(arc)/(FEMCurveNodes~{FEMCurve}-1)); EndIf
    EndFor
    FEMGroup = -1;
    For group In {0:FEMContourGroups-1}
      If(Abs(FEMContourGroupSize~{group}-FEMContourSize) <= 1e-12*FEMContourSize) FEMGroup = group; EndIf
    EndFor
    If(FEMGroup < 0)
      FEMGroup = FEMContourGroups; FEMContourGroups += 1;
      FEMContourGroupSize~{FEMGroup} = FEMContourSize; FEMContourGroupCurves~{FEMGroup}() = {};
    EndIf
    FEMContourGroupSize~{FEMGroup} = Min(FEMContourGroupSize~{FEMGroup},FEMContourSize);
    FEMContourGroupCurves~{FEMGroup}() += {FEMRegionCurves~{region}()};
  EndIf
EndFor
For group In {0:FEMContourGroups-1}
  FEMSizeCurves() = {FEMContourGroupCurves~{group}()}; FEMSize = FEMContourGroupSize~{group}; FEMSampling = 200;
  Call FEMGrowth;
  FEMMeasurementSources~{0}() += {FEMField}; FEMMeasurementSources~{1}() += {FEMField};
EndFor
// The size around the cable of radius FEMR at FEMCX, FEMCY on the faces FEMRadialSurfaces, for functions of the order
// FEMOrder. For a logarithmic potential the energy error of an element of width h at the radius r is (h/r)^(2o) for
// the order o, so the angle and the slope of the second order are raised to the power 2/o.
Macro FEMLogSize
  FEMLocalAngular = FEMAngular^(2./FEMOrder); FEMLocalSlope = MeshGrowthSlope^(2./FEMOrder);
  FEMDistanceExpr = Sprintf("Sqrt((x-(%.17g))^2+(y-(%.17g))^2)",FEMCX,FEMCY);
  FEMLog = newf; Field[FEMLog] = MathEval;
  FEMLogExpr = StrCat[Sprintf("%.17g*Max(%.17g,Min(%.17g,",FEMLocalAngular,FEMR,FEMNear),FEMDistanceExpr,
    Sprintf("))+%.17g*Max(0,",FEMLocalSlope),FEMDistanceExpr,Sprintf("-%.17g)",FEMNear)];
  If(FEMSkinIntervals > 0)
    FEMLogExpr = StrCat["Min(",FEMLogExpr,Sprintf(",%.17g+%.17g*Max(0,",FEMEdge,FEMLocalSlope),
      FEMDistanceExpr,Sprintf("-%.17g))",FEMR)];
  EndIf
  Field[FEMLog].F = StrCat[FEMLogExpr];
  FEMField = newf; Field[FEMField] = Restrict; Field[FEMField].InField = FEMLog;
  Field[FEMField].SurfacesList = {FEMRadialSurfaces()}; FEMBackground() += {FEMField};
Return
// The isolated logarithmic potential has radial derivatives proportional to 1/r^p.
// Match the radial and tangential element width in logarithmic polar coordinates.
For cable In {0:NumCables-1}
  FEMR = CableRadius(cable); FEMCX = CableX(cable); FEMCY = CableY(cable);
  FEMHost = (FEMCY < 0);
  FEMNear = Abs(FEMCY);
  If(FEMKappaMagnitude~{FEMHost} > 0) FEMNear = Min(FEMNear,1/FEMKappaMagnitude~{FEMHost}); EndIf
  For other In {0:NumCables-1}
    If(other != cable)
      FEMGap = Sqrt((CableX(other)-FEMCX)^2+(CableY(other)-FEMCY)^2)-FEMR-CableRadius(other);
      FEMNear = Min(FEMNear,FEMR+Max(0,FEMGap)/2);
    EndIf
  EndFor
  If(FEMNear > FEMR && FEMR > 0)
    FEMIntervals = 0; FEMSkinIntervals = 0; FEMTurns = 0; FEMRound = 1;
    For member In {0:#FEMCableCurves~{cable}()-1}
      FEMArc = FEMCableCurves~{cable}(member);
      If(Exists(FEMMetalRadius~{FEMArc}))
        // A radial logarithmic field uses the cable radius. Inner arcs and end
        // faces of open tapes instead resolve the local metal thickness.
        If(Abs(FEMMetalRadius~{FEMArc}-FEMR) > ConductorGeometryTolerance*FEMR)
          FEMRound = 0;
        EndIf
        FEMTurns += FEMMetalCurve~{FEMArc};
        If(Exists(FEMCurveNodes~{FEMArc})) FEMIntervals += FEMCurveNodes~{FEMArc}-1; EndIf
        If(Exists(FEMFieldNodes~{FEMArc})) FEMSkinIntervals += FEMCurveNodes~{FEMArc}-FEMFieldNodes~{FEMArc}; EndIf
      Else
        FEMRound = 0;
      EndIf
    EndFor
    // A circular copper outline turns through 2 Pi. The sums of its arc
    // fractions accumulate floating-point roundoff over the CAD pieces.
    If(!FEMRound || Abs(FEMTurns-1) > #FEMCableCurves~{cable}()*Sqrt(2^-52))
      // On a jacket or an open metal outline the outer trace is independent
      // of the circular metal count. Retain both interpolation nodes per P2 edge.
      FEMIntervals = FEMCircleSegments/Mesh.ElementOrder; FEMSkinIntervals = 0;
    EndIf
    // The edges that the skin layers add to the outline resolve no variation of the field around the cable.
    // The medium keeps the angular width of the field's own edges and grows to it from the outline's edge.
    FEMEdge = 2*Pi*FEMR/FEMIntervals; FEMIntervals -= FEMSkinIntervals;
    // Even a bare circle has a logarithmic near field. Preserve the pristine
    // resolution in nodal intervals per turn in the surrounding medium.
    FEMAngular = 2*Pi/Max(FEMCircleSegments/Mesh.ElementOrder, Max(FEMCurvedIntervals,FEMIntervals));
    // Around a buried cable the direct earth has functions of the third order (helmholtz.pro) and its own size, below.
    FEMOrder = 2; FEMRadialSurfaces() = {FEMAirSurfaces(),FEMEarthSurfaces()};
    If(FEMBuriedIndex > 0) FEMRadialSurfaces() = {FEMAirSurfaces(),FEMChargeSurfaces(),FEMEarthPockets()}; EndIf
    Call FEMLogSize;
    If(FEMBuriedIndex > 0)
      FEMOrder = 3; FEMRadialSurfaces() = {FEMEarthSurface()};
      Call FEMLogSize;
    EndIf
  EndIf
EndFor
// Each passive region grades from its own boundary to its own size.
For region In {0:NumPhysicalRegions-1}
  If(FEMPassive~{region} && #FEMRegionSurfaces~{region}())
    FEMExtension = newf; Field[FEMExtension] = Extend;
    Field[FEMExtension].CurvesList = {FEMRegionCurves~{region}()};
    Field[FEMExtension].SizeMax = RegionSize~{region}; Field[FEMExtension].DistMax = RegionSize~{region}/MeshGrowthSlope;
    FEMField = newf; Field[FEMField] = Restrict; Field[FEMField].InField = FEMExtension;
    Field[FEMField].SurfacesList = {FEMRegionSurfaces~{region}()}; FEMBackground() += {FEMField};
  EndIf
EndFor
// The curves of the measurement lines below the band of the earth's layer (geometry.geo) continue its rows: the size
// at the depth d is the height h0 + (r - 1) d of a row, and beyond the layer's thickness it grows by MeshGrowthSlope
// up to MeshRemoteEarth.
If(FEMBandDepth > 0)
  FEMLayerSize = newf; Field[FEMLayerSize] = MathEval;
  Field[FEMLayerSize].F = Sprintf("Max(%.17g+%.17g*Min(-y,%.17g),Min(%.17g,%.17g+%.17g*Min(-y,%.17g)+%.17g*Max(0,-y-(%.17g))))",
    MeshWaveEarth,FEMLayerRatio-1,FEMBandDepth,
    MeshRemoteEarth,MeshWaveEarth,FEMLayerRatio-1,FEMBandDepth,
    MeshGrowthSlope,FEMBandDepth);
  FEMMeasurementSources~{1}() += {FEMLayerSize};
  // The shared interface also refines the adjacent air triangles. The lines in
  // the air take the same size near the interface.
  FEMInterfaceLineSize = newf; Field[FEMInterfaceLineSize] = MathEval;
  Field[FEMInterfaceLineSize].F = Sprintf("Min(%.17g,%.17g+%.17g*y)",MeshRemoteAir,MeshWaveEarth,MeshGrowthSlope);
  FEMMeasurementSources~{0}() += {FEMInterfaceLineSize};
EndIf
// The curves of the measurement lines (geometry.geo) are meshed before the faces, whose fields act on the curves
// embedded in them. A line has the growth from the contour spacing of each conductor and the rows of the band
// continued below it. In the air it has the size at the interface. A line also has the wave size of its medium for
// elements of the second order, and keeps it in an earth meshed for the third order. With the third-order size
// alone, the mutual entry of two buried wires at 10 MHz lay 4.4e-4 of itself from the mesh of half the size, and
// 3.6e-4 with it. The lines through the outer layers keep the transfinite law of the layers.
For medium In {0:1}
  If(#FEMMeasurementPhysical~{medium}() > 0)
    FEMLocal = newf; Field[FEMLocal] = Min;
    Field[FEMLocal].FieldsList = {FEMMeasurementSources~{medium}()};
    FEMField = newf; Field[FEMField] = Restrict;
    Field[FEMField].InField = FEMLocal; Field[FEMField].IncludeBoundary = 0;
    Field[FEMField].CurvesList = {FEMMeasurementPhysical~{medium}()};
    FEMBackground() += {FEMField};
  EndIf
EndFor
FEMField = newf; Field[FEMField] = Min; Field[FEMField].FieldsList = {FEMBackground()};
Background Field = FEMField;
