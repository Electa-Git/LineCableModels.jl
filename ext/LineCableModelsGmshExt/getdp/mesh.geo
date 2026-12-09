// Shared native mesh prescription. Every field uses current physical inputs.
// Bound size-field integration work along curves, including floating measurement lines.
Mesh.LcIntegrationPrecision = 1e-6;
Mesh.MshFileVersion = 4.1; Mesh.Binary = 1; Mesh.SaveAll = 1;
Mesh.MeshSizeMin = Min(MeshFine,Min(MeshWaveAir,MeshWaveEarth));
Mesh.MeshSizeMax = MeshRemoteMax;
Mesh.MeshSizeFromPoints = 1; Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFactor = 1; Mesh.ElementOrder = 2;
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
For region In {0:NumPhysicalRegions-1}
  For member In {0:#FEMRegionPoints~{region}()-1}
    FEMPoint = FEMRegionPoints~{region}(member);
    If(!Exists(FEMPointSize~{FEMPoint})) FEMPointSize~{FEMPoint} = RegionSize~{region};
    Else FEMPointSize~{FEMPoint} = Min(FEMPointSize~{FEMPoint},RegionSize~{region}); EndIf
    Characteristic Length {FEMPoint} = FEMPointSize~{FEMPoint};
  EndFor
EndFor
For i In {1:#FEMInterfacePoints()-2}
  Characteristic Length {FEMInterfacePoints(i)} = FEMInterfaceSizes(i);
EndFor
// Build the boundary fields once, at the native prescription's sizing stage.
Macro FEMTransferSize
  FEMTarget = FEMNextField; FEMNextField += 1; Field[FEMTarget] = MathEval;
  Field[FEMTarget].F = Sprintf("Min(%.17g,%.17g*Exp(Min(%.17g,%.17g*Max(0,F%g+F%g-%.17g)/%g)))",FEMRemote,FEMWave,FEMMaxGrowth,FEMAlpha,FEMFocus,FEMSecond,FEMResolved,2*FEMOrder);
  FEMCouplingFields() += {FEMTarget};
Return
Macro FEMLayerBoundaryTargets
// Grade from the prescribed annular contour spacing into neighbours.
// Layer-boundary targets are grouped by size to bound field evaluations.
FEMLayerBoundaryTargetCurves() = {}; FEMLayerGroups = 0;
For boundary In {0:#FEMLayerBoundaryCurves()-1}
  FEMLayerRadius = FEMLayerBoundaryRadii(boundary);
  FEMLayerCurve = FEMLayerBoundaryCurves(boundary);
  If(ThinLayerStrips)
    FEMLayerSegments = FEMCurveSegments~{FEMLayerCurve};
    FEMLayerFraction = FEMLayerBoundaryFractions(boundary);
  Else
    FEMLayerThickness = FEMLayerBoundaryThicknesses(boundary);
    FEMLayerSegments = 12*2^Max(0,Ceil(Log(Pi*Sqrt(FEMLayerRadius/(3*ConductorGeometryTolerance*FEMLayerThickness))/12)/Log(2)));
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
  If(FEMLayerSpacing < FEMExistingSpacing*(1-ThinLayerStrips*64*2^-52))
    FEMLayerCurve = FEMLayerBoundaryCurves(boundary);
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
    FEMLayerBoundaryTargetCurves() += {FEMLayerCurve};
  EndIf
EndFor
For group In {0:FEMLayerGroups-1}
  FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Distance;
  // Sampling is per CAD curve, so use arc intervals rather than a full turn.
  Field[FEMDistance].CurvesList = {FEMLayerGroupCurves~{group}()}; Field[FEMDistance].Sampling = Max(100,Ceil(16*FEMLayerGroupIntervals~{group}));
  FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Threshold;
  Field[FEMField].InField = FEMDistance; Field[FEMField].SizeMin = FEMLayerGroupSpacing~{group};
  Field[FEMField].SizeMax = MeshRemoteMax; Field[FEMField].DistMin = 0;
  Field[FEMField].DistMax = Max(FEMLayerGroupSpacing~{group},(MeshRemoteMax-FEMLayerGroupSpacing~{group})/MeshGrowthSlope);
  FEMBackground() += {FEMField};
  If(ThinLayerStrips)
    FEMMeasurementSources~{0}() += {FEMField}; FEMMeasurementSources~{1}() += {FEMField};
  Else FEMMeasurementCommon() += {FEMField}; EndIf
EndFor
Return
FEMBackground() = {}; FEMMeasurementCommon() = {}; FEMNextField = 1;
For cable In {0:NumCables-1}
  FEMCenterField~{cable} = FEMNextField; FEMNextField += 1;
  Field[FEMCenterField~{cable}] = Distance; Field[FEMCenterField~{cable}].PointsList = {FEMCenter~{cable}};
EndFor
For cable In {0:NumCables-1}
  FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Distance;
  Field[FEMDistance].CurvesList = {FEMCableCurves~{cable}()}; Field[FEMDistance].Sampling = 100;
  FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Threshold;
  Field[FEMField].InField = FEMDistance; Field[FEMField].SizeMin = CableSize~{cable};
  Field[FEMField].SizeMax = MeshRemoteMax; Field[FEMField].DistMin = 0;
  Field[FEMField].DistMax = Max(CableSize~{cable},(MeshRemoteMax-CableSize~{cable})/MeshGrowthSlope);
  FEMBackground() += {FEMField}; FEMMeasurementCommon() += {FEMField};
EndFor
If(!ThinLayerStrips) Call FEMLayerBoundaryTargets; EndIf
FEMConstant = FEMNextField; FEMNextField += 1; Field[FEMConstant] = MathEval; Field[FEMConstant].F = Sprintf("%.17g",MeshBulk);
FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict;
Field[FEMField].InField = FEMConstant; Field[FEMField].IncludeBoundary = 1;
Field[FEMField].SurfacesList = {FEMMaterialSurfaces()}; FEMBackground() += {FEMField};
  FEMLayoutCenter = newp; Point(FEMLayoutCenter) = {Xcenter,0,0,MeshBulk};
  FEMLayoutDistance = FEMNextField; FEMNextField += 1; Field[FEMLayoutDistance] = Distance;
  Field[FEMLayoutDistance].PointsList = {FEMLayoutCenter};
For medium In {0:1}
  FEMMeasurementSources~{medium}() = FEMMeasurementCommon();
  If(medium == 0)
    FEMSurfaces() = {FEMAirSurfaces(),FEMAirPml()}; FEMRemote = MeshRemoteAir; FEMWave = MeshWaveAir; FEMDecay = MeshDecayAir;
  Else
    FEMSurfaces() = {FEMEarthSurfaces(),FEMEarthPml()}; FEMRemote = MeshRemoteEarth; FEMWave = MeshWaveEarth; FEMDecay = MeshDecayEarth;
  EndIf
  FEMRadial = FEMNextField; FEMNextField += 1; Field[FEMRadial] = Threshold;
  Field[FEMRadial].InField = FEMLayoutDistance; Field[FEMRadial].SizeMin = MeshBulk;
  Field[FEMRadial].SizeMax = FEMRemote; Field[FEMRadial].DistMin = MeshExteriorStart;
  Field[FEMRadial].DistMax = MeshExteriorStart+(FEMRemote-MeshBulk)/MeshGrowthSlope;
  FEMMeasurementSources~{medium}() += {FEMRadial};
  FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict;
  Field[FEMField].InField = FEMRadial; Field[FEMField].IncludeBoundary = 1;
  Field[FEMField].SurfacesList = {FEMSurfaces()}; FEMBackground() += {FEMField};
  If(FEMWave < FEMRemote)
    FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Distance;
    Field[FEMDistance].CurvesList = {FEMCableCurves()}; Field[FEMDistance].Sampling = 200;
    FEMSources() = {FEMDistance};
    // The interface layer replaces the earth footprint wave-zone sources.
    If(medium == 0 || !FEMEarthLayerActive)
    For cable In {0:NumCables-1}
      FEMWidth = FEMCableWaveFootprint~{cable};
      FEML = newp; Point(FEML) = {CableX(cable)-FEMWidth,0,0,MeshBulk};
      FEMR = newp; Point(FEMR) = {CableX(cable)+FEMWidth,0,0,MeshBulk};
      FEMFoot = newl; Line(FEMFoot) = {FEML,FEMR};
      FEMFootprint = FEMNextField; FEMNextField += 1; Field[FEMFootprint] = Distance;
      Field[FEMFootprint].CurvesList = {FEMFoot};
      Field[FEMFootprint].Sampling = 1+Ceil(2*FEMWidth/FEMWave);
      FEMSources() += {FEMFootprint};
    EndFor
    EndIf
    FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Min; Field[FEMDistance].FieldsList = {FEMSources()};
    FEMWave2 = FEMWave; FEMMaxOrder = 2;
    If(medium==1 && FEMKappaA~{1}>0 && #FEMChargeSurfaces()>0) FEMMaxOrder = 3; EndIf
    For FEMOrder In {2:FEMMaxOrder}
    FEMWaveSurfaces() = {FEMSurfaces()};
    If(FEMMaxOrder==3)
      If(FEMOrder==3)
        FEMWaveSurfaces() = {FEMEarthSurface};
        // On a uniform line the leading relative wavenumber errors of conforming
        // P2 and P3 are -(kh)^4/1440 and -(kh)^6/201600. Equating these
        // interpolation estimates gives (k h3)^6=140(k h2)^4.
        FEMK = FEMKappaMagnitude~{1};
        FEMWave = Min(FEMRemote,Max(FEMWave2,(140*(FEMK*FEMWave2)^4)^(1./6.)/FEMK));
      Else
        FEMWaveSurfaces() = {FEMEarthPml(),FEMChargeSurfaces(),FEMEarthPockets()};
      EndIf
    EndIf
    // Grow the lossy-earth exterior wave target geometrically with distance.
    If(medium == 1 && FEMKappaA~{1} > 0)
    FEMWaveField = FEMNextField; FEMNextField += 1; Field[FEMWaveField] = MathEval;
    Field[FEMWaveField].F = Sprintf("Min(%.17g,%.17g*Exp(Min(%.17g,F%g*%.17g/2)))",FEMRemote,FEMWave,Log(FEMRemote/FEMWave),FEMDistance,FEMKappaA~{1});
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
    FEMInterfaceDistance = FEMNextField; FEMNextField += 1;
    Field[FEMInterfaceDistance] = Distance;
    Field[FEMInterfaceDistance].CurvesList = {FEMFiniteInterface()};
    Field[FEMInterfaceDistance].Sampling = 1+Ceil(2*DomainHalfwidth/(FEMWave*MeasurementLineSizeFactor));
    For receiver In {0:NumTerminals-1}
      FEMRayDistance~{receiver} = FEMNextField; FEMNextField += 1;
      Field[FEMRayDistance~{receiver}] = Distance;
      Field[FEMRayDistance~{receiver}].CurvesList = {FEMReceiverEarthCurves~{receiver}()};
      Field[FEMRayDistance~{receiver}].Sampling = 1+Ceil(DomainHalfwidth/(FEMWave*MeasurementLineSizeFactor));
    EndFor
    For cable In {0:NumCables-1}
      If(CableY(cable)<0)
        FEMFocus = FEMCenterField~{cable}; FEMCR = CableRadius(cable);
        FEMSecond = FEMInterfaceDistance;
        FEMResolved = Min(-CableY(cable),FEMCR+FEMReach/(2-FEMAirConductor));
        Call FEMTransferSize;
        For receiver In {0:NumTerminals-1}
          FEMAnchor() = Point{FEMSamplingPoints(receiver)};
          FEMRX = FEMAnchor(0);
          FEMDY = Max(0,CableY(cable)-Min(0,FEMAnchor(1)));
          FEMSeparation = Sqrt((CableX(cable)-FEMRX)^2+FEMDY^2);
          FEMResolved = Min(FEMSeparation,FEMCR+FEMReach);
          FEMSecond = FEMRayDistance~{receiver}; Call FEMTransferSize;
        EndFor
        For other In {cable+1:NumCables-1}
          If(CableY(other)<0)
            FEMSeparation = Sqrt((CableX(cable)-CableX(other))^2+(CableY(cable)-CableY(other))^2);
            FEMResolved = Min(FEMSeparation,FEMCR+CableRadius(other)+FEMReach);
            FEMSecond = FEMCenterField~{other}; Call FEMTransferSize;
          EndIf
        EndFor
      EndIf
    EndFor
    FEMWaveField = FEMNextField; FEMNextField += 1; Field[FEMWaveField] = Min;
    Field[FEMWaveField].FieldsList = {FEMCouplingFields()};
    Else
    FEMWaveField = FEMNextField; FEMNextField += 1; Field[FEMWaveField] = Threshold;
    Field[FEMWaveField].InField = FEMDistance; Field[FEMWaveField].SizeMin = FEMWave;
    Field[FEMWaveField].SizeMax = FEMRemote; Field[FEMWaveField].DistMin = FEMDecay;
    Field[FEMWaveField].DistMax = 2*FEMDecay;
    EndIf
    If(FEMOrder==2) FEMMeasurementSources~{medium}() += {FEMWaveField}; EndIf
    FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict; Field[FEMField].InField = FEMWaveField;
    Field[FEMField].IncludeBoundary = 1; Field[FEMField].SurfacesList = {FEMWaveSurfaces()}; FEMBackground() += {FEMField};
    EndFor
    FEMWave = FEMWave2;
  EndIf
EndFor
// One resolution scale also controls angular, first-normal and interior targets.
// FEMCurvedIntervals is shared with the annular target of the model data.
// Cache the first surface query; conductor sizing changes no surfaces.
FEMAllSurfaces() = {};
// Conductor contour targets are grouped by size to bound field evaluations.
FEMContourGroups = 0;
FEMJunctionVertices() = {}; FEMGradedCurves() = {}; FEMBulkGroups = 0; FEMSkinGroups = 0;
// Budgets belong to this prescription evaluation, including native reparses.
For patch In {0:FEMAnnularPatches-1}
  For member In {0:1}
    FEMCurve = FEMAnnularArcs~{patch}(member); FEMCurveSegments~{FEMCurve} = 0;
  EndFor
EndFor
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    Mesh.MeshSizeMin = 0;
    material = FEMConductorMaterial~{region};
    FEMSigma = MaterialYRe~{material};
    FEMB = MaterialYIm~{material};
    FEMH = Sqrt(FEMSigma^2+FEMB^2); FEMMu = MaterialMu~{material};
    If(FEMB >= 0 && FEMH+FEMB > 0) FEMDecay = Abs(FEMSigma)*Sqrt(FEMOmega*FEMMu/(2*(FEMH+FEMB)));
    Else FEMDecay = Sqrt(FEMOmega*FEMMu*(FEMH-FEMB)/2); EndIf
    FEMPhase = Sqrt(FEMOmega*FEMMu*(FEMH+FEMB)/2);
    FEMDelta = 1e300; If(FEMDecay > 0) FEMDelta = 1/FEMDecay; EndIf
    FEMWidth = RegionWidth~{region};
    // Two full turns, one at each radius, identify a circular conducting
    // annulus. Its normal skin-depth grid and its tangential interpolation
    // grid are independent. Two linear tangential intervals fit one P2 edge.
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
    FEMContourSize = FEMTangential~{region};
    FEMDivisions = RegionDivisions~{region};
    FEMFraction = RegionFraction~{region};
    // Quadratic metal has two interpolation intervals per edge. A pair
    // of original linear intervals fits one quadratic edge at the same nodal spacing.
    FEMCap = 2*MeshSizeFactor*FEMWidth/FEMDivisions;
    // In a transfinite conductor strip the width-based limit also resolves
    // the actual corner and offset geometry. Keep its prescribed section
    // divisions; the skin-depth interval below still uses quadratic order.
    If(FEMConductorStrips~{region}) FEMCap = MeshSizeFactor*FEMWidth/FEMDivisions; EndIf
    FEMBulk = Min(2*RegionSize~{region},FEMCap);
    If(FEMDecay*FEMWidth <= ConductorSkinDepths && FEMPhase > 0) FEMBulk = Min(FEMBulk,2*MeshSizeFactor*2*Pi/(12*FEMPhase)); EndIf
    FEMExtent = Min(ConductorSkinDepths*FEMDelta,FEMFraction*FEMWidth);
    If(FEMConductorStrips~{region}) FEMExtent = FEMStripDepth~{region}; EndIf
    FEMFirst = Min(MeshSizeFactor*2*FEMDelta/ConductorSkinDepthElements,FEMCap);
    // A region whose layer takes no part of its width has no layers: its bulk is graded
    // from the skin of its terminal.
    FEMLayers = 0; FEMSide = FEMTangential~{region};
    FEMSkinGraded = FEMExtent == 0 && FEMDelta < FEMWidth && FEMFirst < FEMBulk;
    If(FEMSkinGraded) FEMSide = Min(FEMSide,FEMFirst); EndIf
    If(FEMExtent > 0)
      If(ConductorMeshGrowth == 1)
        FEMLayers = Ceil(FEMExtent/FEMFirst); FEMFirst = FEMExtent/FEMLayers;
      Else
        FEMLayers = Ceil(Log(1+(ConductorMeshGrowth-1)*FEMExtent/FEMFirst)/Log(ConductorMeshGrowth));
        FEMFirst = FEMExtent*(ConductorMeshGrowth-1)/(ConductorMeshGrowth^FEMLayers-1);
      EndIf
    EndIf
    // A corner's spoke is longer than the normal strip depth.
    FEMVertices() = {};
    If(FEMConductorStrips~{region} > 0 && FEMDelta < FEMWidth)
      For strip In {0:FEMStrips-1}
        If(FEMStripRegion~{strip} == region)
          For member In {0:#FEMStripSpokes~{strip}()-1}
            FEMCurve = Abs(FEMStripSpokes~{strip}(member));
            FEMEnds() = Boundary{ Curve{FEMCurve}; };
            FEMP() = Point{Abs(FEMEnds(0))}; FEMQ() = Point{Abs(FEMEnds(1))};
            FEMLength = Sqrt((FEMP(0)-FEMQ(0))^2+(FEMP(1)-FEMQ(1))^2+(FEMP(2)-FEMQ(2))^2);
            If(FEMLength > FEMExtent*(1+1e-8))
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
    EndIf
    // Retain the smallest first layer at every corner across conductor regions.
    For member In {0:#FEMVertices()-1}
      FEMPoint = FEMVertices(member); FEMRecorded = 0;
      For point In {0:#FEMJunctionVertices()-1}
        If(FEMJunctionVertices(point) == FEMPoint) FEMRecorded = 1; EndIf
      EndFor
      If(FEMRecorded)
        FEMVertexFirst~{FEMPoint} = Min(FEMVertexFirst~{FEMPoint},FEMFirst);
      Else
        FEMJunctionVertices() += {FEMPoint}; FEMVertexFirst~{FEMPoint} = FEMFirst;
      EndIf
    EndFor
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMCurve = FEMRegionCurves~{region}(arc);
      // The size field alone spaces a curve of a graded region inside the metal of its
      // terminal. Its count is the one of the ungraded region, for the targets around it.
      If(FEMSkinGraded && !FEMConductorSkin~{region}(arc))
      If(!Exists(FEMCurveNodes~{FEMCurve}))
        FEMCurveNodes~{FEMCurve} = Ceil(FEMConductorArcLengths~{region}(arc)/RegionSize~{region})+1;
      EndIf
      Else
      FEMLocal = Ceil(FEMConductorArcLengths~{region}(arc)/FEMSide)+1;
      If(FEMConductorArcFractions~{region}(arc) > 0)
        // Allow 64 Float64 ulps when rounding angular interval counts.
        FEMLayerSegments = 0;
        If(!ThinLayerStrips)
          FEMLayerThickness = FEMConductorLayerThickness~{region}(arc);
          If(FEMLayerThickness > 0)
            FEMArcRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMConductorArcFractions~{region}(arc));
            FEMLayerSegments = 12*2^Max(0,Ceil(Log(Pi*Sqrt(FEMArcRadius/(3*ConductorGeometryTolerance*FEMLayerThickness))/12)/Log(2)));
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
        FEMAngularEpsilon = 0;
        If(FEMAngularIntervals > 0)
          FEMAngularEpsilon = 2^(Floor(Log(FEMAngularIntervals)/Log(2))-52);
        EndIf
        FEMAngular = Ceil(FEMAngularIntervals-64*FEMAngularEpsilon)+1;
        FEMArcNodes = Max(2,Max(FEMAngular,FEMLocal));
        FEMRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMConductorArcFractions~{region}(arc));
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
      FEMLength = FEMConductorArcLengths~{region}(arc);
      FEMIntervals = FEMArcNodes-1; FEMSpacing = FEMLength/FEMIntervals;
      FEMVertex() = {0,0};
      If(#FEMVertices() && FEMFirst < FEMSpacing)
        FEMEnds() = Boundary{ Curve{FEMCurve}; };
        For point In {0:1}
          For member In {0:#FEMVertices()-1}
            If(Abs(FEMEnds(point)) == FEMVertices(member)) FEMVertex(point) = 1; EndIf
          EndFor
        EndFor
      EndIf
      // A side another region graded keeps that region's corners and takes this region's.
      FEMRecorded = 0; FEMCurveFirst = FEMFirst;
      For member In {0:#FEMGradedCurves()-1}
        If(FEMGradedCurves(member) == FEMCurve) FEMRecorded = 1; EndIf
      EndFor
      If(FEMRecorded && (FEMVertex(0) || FEMVertex(1)))
        For point In {0:1}
          For member In {0:#FEMJunctionVertices()-1}
            FEMPoint = FEMJunctionVertices(member);
            If(Abs(FEMEnds(point)) == FEMPoint)
              FEMVertex(point) = 1; FEMCurveFirst = Min(FEMCurveFirst,FEMVertexFirst~{FEMPoint});
            EndIf
          EndFor
        EndFor
      EndIf
      If(FEMVertex(0) || FEMVertex(1)) FEMGradedCurves() += {FEMCurve}; EndIf
      If(FEMRecorded && !FEMVertex(0) && !FEMVertex(1))
        FEMArcNodes = FEMCurveNodes~{FEMCurve};
      ElseIf(FEMVertex(0) && FEMVertex(1))
        FEMBump = FEMCurveFirst/FEMSpacing;
        FEMGrading = 4*(1-FEMBump)/FEMIntervals;
        FEMBump *= FEMGrading/(Exp(FEMGrading)-1); FEMRoot = Sqrt(1-FEMBump);
        FEMArcNodes = Ceil(FEMIntervals*Log((1+FEMRoot)/(1-FEMRoot))/(2*FEMRoot))+1;
        Transfinite Curve {FEMCurve} = FEMArcNodes Using Bump FEMBump;
        FEMCurveLaw~{FEMCurve} = 2; FEMCurveCoefficient~{FEMCurve} = FEMBump;
      ElseIf(FEMVertex(0) || FEMVertex(1))
        FEMIntervals = Max(2,FEMIntervals); FEMSpacing = FEMLength/FEMIntervals;
        FEMGrading = (FEMLength-FEMCurveFirst)/(FEMLength-FEMSpacing);
        FEMArcNodes = Ceil(1+Log(FEMSpacing/FEMCurveFirst)/Log(FEMGrading))+1;
        If(FEMVertex(1)) FEMGrading = 1/FEMGrading; EndIf
        Transfinite Curve {FEMCurve} = FEMArcNodes Using Progression FEMGrading;
        FEMCurveLaw~{FEMCurve} = 1; FEMCurveCoefficient~{FEMCurve} = FEMGrading;
      Else Transfinite Curve {FEMCurve} = FEMArcNodes; FEMCurveLaw~{FEMCurve} = 0; EndIf
      FEMCurveNodes~{FEMCurve} = FEMArcNodes;
      FEMContourSize = Min(FEMContourSize,FEMConductorArcLengths~{region}(arc)/(FEMArcNodes-1));
      EndIf
    EndFor
    FEMLayer = FEMNextField; FEMNextField += 1; Field[FEMLayer] = BoundaryLayer;
    Field[FEMLayer].CurvesList = {FEMRegionCurves~{region}()};
    Field[FEMLayer].Size = FEMFirst; Field[FEMLayer].Ratio = ConductorMeshGrowth;
    Field[FEMLayer].Thickness = FEMExtent*(1+1e-8); Field[FEMLayer].Quads = 0;
    If(!#FEMAllSurfaces()) FEMAllSurfaces() = Surface{:}; EndIf
    If(#FEMVertices())
      FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Distance;
      Field[FEMDistance].PointsList = {FEMVertices()};
      FEMExtension = FEMNextField; FEMNextField += 1; Field[FEMExtension] = Threshold;
      Field[FEMExtension].InField = FEMDistance; Field[FEMExtension].SizeMin = FEMFirst;
      Field[FEMExtension].SizeMax = MeshRemoteMax; Field[FEMExtension].DistMin = 0;
      Field[FEMExtension].DistMax = (MeshRemoteMax-FEMFirst)/MeshGrowthSlope;
      FEMExcluded() = {FEMAllSurfaces()}; FEMExcluded() -= {FEMRegionSurfaces~{region}()};
      FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict;
      Field[FEMField].InField = FEMExtension; Field[FEMField].IncludeBoundary = 0;
      Field[FEMField].SurfacesList = {FEMExcluded()}; FEMBackground() += {FEMField};
    EndIf
    FEMExcluded() = {FEMAllSurfaces()};
    If(FEMDelta < FEMWidth && !FEMConductorStrips~{region} && FEMExtent > 0)
      FEMExcluded() -= {FEMRegionSurfaces~{region}()};
      Field[FEMLayer].ExcludedSurfacesList = {FEMExcluded()}; BoundaryLayer Field = FEMLayer;
    Else Field[FEMLayer].ExcludedSurfacesList = {FEMExcluded()}; EndIf
    // Without layers, the size grows from the first-layer size on the skin of the terminal
    // to the bulk size. The regions of one terminal and of the same sizes share one field.
    If(FEMSkinGraded)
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
    // The bulk targets are grouped by size to bound field evaluations.
    FEMGroup = -1;
    For group In {0:FEMBulkGroups-1}
      If(FEMBulkGroupSize~{group} == FEMBulk) FEMGroup = group; EndIf
    EndFor
    If(FEMGroup < 0)
      FEMGroup = FEMBulkGroups; FEMBulkGroups += 1;
      FEMBulkGroupSize~{FEMGroup} = FEMBulk; FEMBulkGroupSurfaces~{FEMGroup}() = {};
    EndIf
    FEMBulkGroupSurfaces~{FEMGroup}() += {FEMConductorBulkSurfaces~{region}()};
    // The strips of the region take its layer count on their spokes.
    FEMConductorLayers~{region} = FEMLayers;
  EndIf
EndFor
// The size grows with the distance to the skin by the growth ratio for each element crossed.
For group In {0:FEMSkinGroups-1}
  terminal = FEMSkinGroupTerminal~{group};
  FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Distance;
  Field[FEMDistance].CurvesList = {FEMTerminalSkin~{terminal}()};
  Field[FEMDistance].Sampling = Max(100,Ceil(16*FEMTerminalSkinLength~{terminal}/FEMSkinGroupFirst~{group}));
  FEMGraded = FEMNextField; FEMNextField += 1; Field[FEMGraded] = Threshold;
  Field[FEMGraded].InField = FEMDistance; Field[FEMGraded].SizeMin = FEMSkinGroupFirst~{group};
  Field[FEMGraded].SizeMax = FEMSkinGroupBulk~{group}; Field[FEMGraded].DistMin = 0;
  Field[FEMGraded].DistMax = 1e300;
  If(ConductorMeshGrowth > 1) Field[FEMGraded].DistMax = (FEMSkinGroupBulk~{group}-FEMSkinGroupFirst~{group})/(ConductorMeshGrowth-1); EndIf
  FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict;
  Field[FEMField].InField = FEMGraded; Field[FEMField].IncludeBoundary = 1;
  Field[FEMField].SurfacesList = {FEMSkinGroupSurfaces~{group}()}; FEMBackground() += {FEMField};
EndFor
For group In {0:FEMBulkGroups-1}
  FEMConstant = FEMNextField; FEMNextField += 1; Field[FEMConstant] = MathEval; Field[FEMConstant].F = Sprintf("%.17g",FEMBulkGroupSize~{group});
  FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict; Field[FEMField].InField = FEMConstant;
  Field[FEMField].SurfacesList = {FEMBulkGroupSurfaces~{group}()}; FEMBackground() += {FEMField};
EndFor
// Complete corner grading after every conductor has contributed its vertices.
// A flag for each visited curve: a list would be searched once for each curve.
For member In {0:#FEMGradedCurves()-1}
  FEMCurve = FEMGradedCurves(member); FEMCurveVisited~{FEMCurve} = 1;
EndFor
For region In {0:NumPhysicalRegions-1}
  If(FEMConductor~{region})
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMCurve = FEMRegionCurves~{region}(arc); FEMRecorded = Exists(FEMCurveVisited~{FEMCurve});
      If(!FEMRecorded)
        FEMCurveVisited~{FEMCurve} = 1;
        FEMLength = FEMConductorArcLengths~{region}(arc);
        FEMIntervals = FEMCurveNodes~{FEMCurve}-1; FEMSpacing = FEMLength/FEMIntervals;
        FEMEnds() = Boundary{ Curve{FEMCurve}; };
        FEMVertex() = {0,0}; FEMFirst = 1e300;
        For point In {0:1}
          For member In {0:#FEMJunctionVertices()-1}
            FEMPoint = FEMJunctionVertices(member);
            If(Abs(FEMEnds(point)) == FEMPoint)
              FEMVertex(point) = 1; FEMFirst = Min(FEMFirst,FEMVertexFirst~{FEMPoint});
            EndIf
          EndFor
        EndFor
        If((FEMVertex(0) || FEMVertex(1)) && FEMFirst < FEMSpacing)
          If(ConductorMeshGrowth == 1)
            FEMArcNodes = Ceil(FEMLength/FEMFirst)+1;
            Transfinite Curve {FEMCurve} = FEMArcNodes Using Bump 1;
            FEMCurveLaw~{FEMCurve} = 2; FEMCurveCoefficient~{FEMCurve} = 1;
          ElseIf(FEMVertex(0) && FEMVertex(1))
            // The logarithmic derivative bounds every adjacent Bump ratio.
            FEMIntervals = Max(FEMIntervals,Ceil(FEMLength/(FEMFirst+FEMLength*Log(ConductorMeshGrowth)/4)));
            FEMGrading = ConductorMeshGrowth+1;
            For(FEMIntervals:Ceil(FEMLength/FEMFirst))
              If(FEMGrading > ConductorMeshGrowth)
              FEMSpacing = FEMLength/FEMIntervals;
              If(FEMSpacing <= FEMFirst)
                FEMBump = 1; FEMArcNodes = FEMIntervals+1; FEMGrading = 1;
              Else
                FEMBump = FEMFirst/FEMSpacing;
                FEMGrading = 4*(1-FEMBump)/FEMIntervals;
                FEMBump *= FEMGrading/(Exp(FEMGrading)-1); FEMRoot = Sqrt(1-FEMBump);
                FEMArcNodes = Ceil(FEMIntervals*Log((1+FEMRoot)/(1-FEMRoot))/(2*FEMRoot))+1;
                FEMGrading = Exp(2*FEMRoot*Log((1+FEMRoot)/(1-FEMRoot))/(FEMArcNodes-1));
              EndIf
              If(FEMGrading > ConductorMeshGrowth) FEMIntervals += 1; EndIf
              EndIf
            EndFor
            Transfinite Curve {FEMCurve} = FEMArcNodes Using Bump FEMBump;
            FEMCurveLaw~{FEMCurve} = 2; FEMCurveCoefficient~{FEMCurve} = FEMBump;
          Else
            FEMIntervals = Max(2,FEMIntervals); FEMSpacing = FEMLength/FEMIntervals;
            FEMGrading = Min(ConductorMeshGrowth,(FEMLength-FEMFirst)/(FEMLength-FEMSpacing));
            FEMArcNodes = Ceil(Log(1+FEMLength*(FEMGrading-1)/FEMFirst)/Log(FEMGrading))+1;
            // Spread the growth over another interval before rounding the count.
            FEMGrading = FEMGrading^((FEMArcNodes-2)/(FEMArcNodes-1));
            FEMArcNodes = Ceil(Log(1+FEMLength*(FEMGrading-1)/FEMFirst)/Log(FEMGrading))+1;
            If(FEMVertex(1)) FEMGrading = 1/FEMGrading; EndIf
            Transfinite Curve {FEMCurve} = FEMArcNodes Using Progression FEMGrading;
            FEMCurveLaw~{FEMCurve} = 1; FEMCurveCoefficient~{FEMCurve} = FEMGrading;
          EndIf
          FEMCurveNodes~{FEMCurve} = FEMArcNodes;
        EndIf
      EndIf
    EndFor
  EndIf
EndFor
If(ThinLayerStrips)
// Annular patches separate normal resolution from the geometric contour target.
// Angular budgets propagate before rounding to counts on individual CAD arcs.
For patch In {0:FEMAnnularPatches-1}
  region = FEMAnnularRegion~{patch};
  FEMAnnularRadialNodes~{patch} = Max(2,Ceil(2/MeshSizeFactor))+1;
  FEMAnnularGapSegments~{patch}() = {};
  For member In {0:1}
    FEMRadius = FEMAnnularRadius~{patch}-member*FEMAnnularThickness~{patch};
    FEMGap = 12*2^Max(0,Ceil(Log(Pi*Sqrt(FEMRadius/(3*ConductorGeometryTolerance*FEMAnnularThickness~{patch}))/12)/Log(2)));
    FEMAnnularGapSegments~{patch}() += {Max(FEMCurvedIntervals,FEMGap)};
    FEMSegments = Max(FEMCurvedIntervals,2*Pi*FEMRadius/RegionSize~{region});
    FEMCurve = FEMAnnularArcs~{patch}(member); FEMAnnularCurve~{FEMCurve} = 1;
    FEMCurveSegments~{FEMCurve} = Max(FEMCurveSegments~{FEMCurve},FEMSegments);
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
          FEMSmallerIntervals = Ceil(FEMIntervals-64*2^(Floor(Log(FEMIntervals)/Log(2))-52));
        Else
          If(!Exists(FEMCurveNodes~{FEMSmaller}))
            FEMIntervals = FEMCurvedIntervals*FEMSmallerFraction;
            FEMCurveNodes~{FEMSmaller} = Ceil(FEMIntervals-64*2^(Floor(Log(FEMIntervals)/Log(2))-52))+1;
            Transfinite Curve {FEMSmaller} = FEMCurveNodes~{FEMSmaller}; FEMCurveLaw~{FEMSmaller} = 0;
          EndIf
          FEMSmallerIntervals = FEMCurveNodes~{FEMSmaller}-1;
        EndIf
        FEMSmallerAngle = 2*Pi*FEMSmallerFraction/FEMSmallerIntervals;
        FEMLeast = Floor(2*Pi*FEMLargerFraction/(FEMSmallerAngle-2*FEMAngularMatch))+1;
        // The larger arc takes the least count that meets the order: a patch arc through its
        // segments, any other arc through its declared count, a circle's base count first.
        If(Exists(FEMAnnularCurve~{FEMLarger}))
          FEMIntervals = FEMCurveSegments~{FEMLarger}*FEMLargerFraction;
          If(Ceil(FEMIntervals-64*2^(Floor(Log(FEMIntervals)/Log(2))-52)) < FEMLeast)
            FEMCurveSegments~{FEMLarger} = FEMLeast/FEMLargerFraction;
          EndIf
        Else
          If(!Exists(FEMCurveNodes~{FEMLarger}))
            FEMIntervals = FEMCurvedIntervals*FEMLargerFraction;
            FEMCurveNodes~{FEMLarger} = Ceil(FEMIntervals-64*2^(Floor(Log(FEMIntervals)/Log(2))-52))+1;
          EndIf
          If(FEMCurveNodes~{FEMLarger}-1 < FEMLeast) FEMCurveNodes~{FEMLarger} = FEMLeast+1; EndIf
          Transfinite Curve {FEMLarger} = FEMCurveNodes~{FEMLarger}; FEMCurveLaw~{FEMLarger} = 0;
        EndIf
      EndFor
    EndFor
  EndIf
EndFor
For patch In {0:FEMAnnularPatches-1}
  For member In {0:1}
    FEMCurve = FEMAnnularArcs~{patch}(member);
    FEMIntervals = FEMCurveSegments~{FEMCurve}*FEMAnnularFraction~{patch};
    FEMCurveNodes~{FEMCurve} = Ceil(FEMIntervals-64*2^(Floor(Log(FEMIntervals)/Log(2))-52))+1;
    Transfinite Curve {FEMCurve} = FEMCurveNodes~{FEMCurve}; FEMCurveLaw~{FEMCurve} = 0;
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
    FEMCurveNodes~{FEMPiece} = FEMCurveNodes~{FEMCurve}; FEMLaw = 0;
    If(Exists(FEMCurveLaw~{FEMCurve})) FEMLaw = FEMCurveLaw~{FEMCurve}; EndIf
    If(FEMLaw == 2)
      Transfinite Curve {FEMPiece} = FEMCurveNodes~{FEMPiece} Using Bump FEMCurveCoefficient~{FEMCurve};
    ElseIf(FEMLaw == 1)
      // The piece and its outline run the same way when their chords agree.
      FEMEnds() = Boundary{ Curve{FEMCurve}; }; FEMP() = Point{Abs(FEMEnds(0))}; FEMQ() = Point{Abs(FEMEnds(1))};
      FEMEnds() = Boundary{ Curve{FEMPiece}; }; FEMR() = Point{Abs(FEMEnds(0))}; FEMS() = Point{Abs(FEMEnds(1))};
      FEMGrading = FEMCurveCoefficient~{FEMCurve};
      If((FEMQ(0)-FEMP(0))*(FEMS(0)-FEMR(0))+(FEMQ(1)-FEMP(1))*(FEMS(1)-FEMR(1)) < 0) FEMGrading = 1/FEMGrading; EndIf
      Transfinite Curve {FEMPiece} = FEMCurveNodes~{FEMPiece} Using Progression FEMGrading;
    Else Transfinite Curve {FEMPiece} = FEMCurveNodes~{FEMPiece}; EndIf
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
    Transfinite Curve {FEMCurve} = FEMCurveNodes~{FEMCurve};
    FEMRemainder -= FEMCurveNodes~{FEMCurve}-1;
  EndFor
  If(FEMRemainder < 1)
    Error("Strip %g of region %g has fewer outline intervals than parallel pieces", strip, region);
  EndIf
  FEMCurve = FEMStripInnerCurves~{strip}(#FEMStripInnerCurves~{strip}()-1);
  FEMCurveNodes~{FEMCurve} = FEMRemainder+1;
  Transfinite Curve {FEMCurve} = FEMCurveNodes~{FEMCurve};
  EndIf
  Transfinite Curve {FEMStripSpokes~{strip}()} = FEMConductorLayers~{region}+1 Using Progression ConductorMeshGrowth;
  Transfinite Surface {FEMStripSurface~{strip}} = {FEMStripCorners~{strip}()} AlternateLeft;
EndFor
If(ThinLayerStrips) Call FEMLayerBoundaryTargets; EndIf
// Floating measurement curves and neighbouring fields see the final shared counts.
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
    // Reuse the native transfinite contour spacing and exterior growth law.
    // Boundary-size Extend fields are unavailable while floating 1D curves
    // are meshed, so this target is declared from the same arc counts above.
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
  FEMContourDistance = FEMNextField; FEMNextField += 1; Field[FEMContourDistance] = Distance;
  Field[FEMContourDistance].CurvesList = {FEMContourGroupCurves~{group}()}; Field[FEMContourDistance].Sampling = 200;
  FEMContourTarget = FEMNextField; FEMNextField += 1; Field[FEMContourTarget] = Threshold;
  Field[FEMContourTarget].InField = FEMContourDistance;
  Field[FEMContourTarget].SizeMin = FEMContourGroupSize~{group}; Field[FEMContourTarget].SizeMax = MeshRemoteMax;
  Field[FEMContourTarget].DistMin = 0; Field[FEMContourTarget].DistMax = Max(FEMContourGroupSize~{group},(MeshRemoteMax-FEMContourGroupSize~{group})/MeshGrowthSlope);
  FEMMeasurementSources~{0}() += {FEMContourTarget}; FEMMeasurementSources~{1}() += {FEMContourTarget};
EndFor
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
    FEMFinalOrder = 2;
    If(FEMBuriedIndex>0) FEMFinalOrder = 3; EndIf
    For FEMOrder In {2:FEMFinalOrder}
      FEMLocalAngular = FEMAngular; FEMLocalSlope = MeshGrowthSlope;
      FEMRadialSurfaces() = {FEMAirSurfaces(),FEMEarthSurfaces()};
      If(FEMFinalOrder==3)
        If(FEMOrder==3)
          // For a logarithmic field, matching the P2 and P3 energy error
          // gives (h3/r)^6 = (h2/r)^4 in the region carrying cubic modes.
          FEMLocalAngular = FEMAngular^(2./3.);
          FEMLocalSlope = MeshGrowthSlope^(2./3.);
          FEMRadialSurfaces() = {FEMEarthSurface};
        Else
          FEMRadialSurfaces() = {FEMAirSurfaces(),FEMChargeSurfaces(),FEMEarthPockets()};
        EndIf
      EndIf
      FEMDistanceExpr = Sprintf("F%g",FEMCenterField~{cable});
      FEMLog = FEMNextField; FEMNextField += 1; Field[FEMLog] = MathEval;
      FEMLogExpr = StrCat[Sprintf("%.17g*Max(%.17g,Min(%.17g,",FEMLocalAngular,FEMR,FEMNear),FEMDistanceExpr,
        Sprintf("))+%.17g*Max(0,",FEMLocalSlope),FEMDistanceExpr,Sprintf("-%.17g)",FEMNear)];
      If(FEMSkinIntervals > 0)
        FEMLogExpr = StrCat["Min(",FEMLogExpr,Sprintf(",%.17g+%.17g*Max(0,",FEMEdge,FEMLocalSlope),
          FEMDistanceExpr,Sprintf("-%.17g))",FEMR)];
      EndIf
      Field[FEMLog].F = StrCat[FEMLogExpr];
      FEMRestrict = FEMNextField; FEMNextField += 1; Field[FEMRestrict] = Restrict;
      Field[FEMRestrict].InField = FEMLog;
      Field[FEMRestrict].SurfacesList = {FEMRadialSurfaces()};
      FEMBackground() += {FEMRestrict};
    EndFor
  EndIf
EndFor
// Each passive region grades from its own boundary to its own size target.
For region In {0:NumPhysicalRegions-1}
  If(FEMPassive~{region} && #FEMRegionSurfaces~{region}())
    FEMExtension = FEMNextField; FEMNextField += 1; Field[FEMExtension] = Extend;
    Field[FEMExtension].CurvesList = {FEMRegionCurves~{region}()};
    Field[FEMExtension].SizeMax = RegionSize~{region}; Field[FEMExtension].DistMax = RegionSize~{region}/MeshGrowthSlope;
    FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict; Field[FEMField].InField = FEMExtension;
    Field[FEMField].SurfacesList = {FEMRegionSurfaces~{region}()}; FEMBackground() += {FEMField};
  EndIf
EndFor
// Earth-normal skin resolution, independent of the horizontal footprint law.
If(FEMEarthLayerActive)
  FEMEarthLayer = FEMNextField; FEMNextField += 1; Field[FEMEarthLayer] = BoundaryLayer;
  Field[FEMEarthLayer].CurvesList = {FEMFiniteInterface()};
  Field[FEMEarthLayer].Size = MeshWaveEarth; // A source or receiver below the interface transmits through the entire
  // layer. The forward and adjoint attenuations cancel along that path,
  // so its normal size is the constant bulk wave target.
  // On a normal step of length h0 the amplitude decays by exp(-alpha h0).
  // P2 gradient interpolation gives a transfer error proportional to h^4.
  // A continued transverse wave with no outward attenuation has zero
  // attenuation budget for mesh growth in the normal direction.
  FEMNormalBudget = Max(0,FEMKappaA~{1})*MeshWaveEarth;
  For cable In {0:NumCables-1}
    If(CableY(cable)<0)
      // Until the path reaches machine precision its target stays constant.
      // Beyond that point only its excess attenuation can be spent on growth.
      FEMExcess = (2-FEMAirConductor)*FEMKappaA~{1}*(-CableY(cable)-CableRadius(cable))+Log(2^-52);
      FEMNormalBudget = Min(FEMNormalBudget,Max(0,FEMExcess));
    EndIf
  EndFor
  Field[FEMEarthLayer].Ratio = Exp(FEMNormalBudget/4);
  Field[FEMEarthLayer].Thickness = FEMEarthLayerThickness; Field[FEMEarthLayer].Quads = 0;
  FEMExcluded() = Surface{:}; FEMExcluded() -= {FEMEarthSurfaces()};
  Field[FEMEarthLayer].ExcludedSurfacesList = {FEMExcluded()};
  BoundaryLayer Field = FEMEarthLayer;
  // The interface projection of a point on a vertical receiver is a CAD seed.
  FEMInterfaceDistance = FEMNextField; FEMNextField += 1; Field[FEMInterfaceDistance] = Distance;
  Field[FEMInterfaceDistance].PointsList = {FEMInterfacePoints()};
  FEMLayerSize = FEMNextField; FEMNextField += 1; Field[FEMLayerSize] = MathEval;
  Field[FEMLayerSize].F = Sprintf("Min(%.17g,%.17g+%.17g*Max(0,F%g-%.17g))",MeshRemoteEarth,MeshWaveEarth,MeshGrowthSlope,FEMInterfaceDistance,FEMEarthLayerThickness);
  FEMMeasurementSources~{1}() += {FEMLayerSize};
  // The shared interface also refines the adjacent air triangles. Floating
  // air lines must resolve that boundary neighbourhood without sizing surfaces.
  FEMInterfaceLineSize = FEMNextField; FEMNextField += 1; Field[FEMInterfaceLineSize] = MathEval;
  Field[FEMInterfaceLineSize].F = Sprintf("Min(%.17g,%.17g+%.17g*F%g)",MeshRemoteAir,MeshWaveEarth,MeshGrowthSlope,FEMInterfaceDistance);
  FEMMeasurementSources~{0}() += {FEMInterfaceLineSize};
EndIf
// Floating curves sample the minimum of all exterior targets; these fields never
// participate on surface entities. PML curves retain their transfinite law.
For medium In {0:1}
  If(#FEMMeasurementPhysical~{medium}() > 0)
    FEMLocal = FEMNextField; FEMNextField += 1; Field[FEMLocal] = Min;
    Field[FEMLocal].FieldsList = {FEMMeasurementSources~{medium}()};
    FEMHalf = FEMNextField; FEMNextField += 1; Field[FEMHalf] = Threshold;
    Field[FEMHalf].InField = FEMLocal; Field[FEMHalf].DistMin = 0;
    Field[FEMHalf].DistMax = MeshRemoteMax; Field[FEMHalf].SizeMin = 0;
    Field[FEMHalf].SizeMax = MeasurementLineSizeFactor*MeshRemoteMax; Field[FEMHalf].Sigmoid = 0;
    FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict;
    Field[FEMField].InField = FEMHalf; Field[FEMField].IncludeBoundary = 0;
    Field[FEMField].CurvesList = {FEMMeasurementPhysical~{medium}()};
    FEMBackground() += {FEMField};
  EndIf
EndFor
FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Min; Field[FEMField].FieldsList = {FEMBackground()};
Background Field = FEMField;
