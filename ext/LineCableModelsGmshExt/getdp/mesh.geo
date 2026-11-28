// Shared native mesh prescription. Every field uses current physical inputs.
// Bound size-field integration work along curves, including floating measurement lines.
Mesh.LcIntegrationPrecision = 1e-6;
Mesh.MshFileVersion = 4.1; Mesh.Binary = 1; Mesh.SaveAll = 1;
Mesh.MeshSizeMin = Min(MeshFine,Min(MeshWaveAir,MeshWaveEarth));
Mesh.MeshSizeMax = MeshRemoteMax;
Mesh.MeshSizeFromPoints = 1; Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFactor = 1; Mesh.ElementOrder = 1;
// Delaunay resolves the large conductor/earth size gradients.
Mesh.Algorithm = 5;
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
For medium In {0:1}
  FEMMeasurementSources~{medium}() = FEMMeasurementCommon();
  If(medium == 0)
    FEMSurfaces() = {FEMAirSurfaces(),FEMAirPml()}; FEMRemote = MeshRemoteAir; FEMWave = MeshWaveAir; FEMDecay = MeshDecayAir;
  Else
    FEMSurfaces() = {FEMEarthSurfaces(),FEMEarthPml()}; FEMRemote = MeshRemoteEarth; FEMWave = MeshWaveEarth; FEMDecay = MeshDecayEarth;
  EndIf
  FEMRadial = FEMNextField; FEMNextField += 1; Field[FEMRadial] = MathEval;
  Field[FEMRadial].F = Sprintf("Min(%.17g,%.17g+%.17g*Max(0,Sqrt((x-(%.17g))^2+y^2)-%.17g))",FEMRemote,MeshBulk,MeshGrowthSlope,Xcenter,MeshExteriorStart);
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
      FEMFootprint = FEMNextField; FEMNextField += 1; Field[FEMFootprint] = MathEval;
      Field[FEMFootprint].F = Sprintf("Sqrt(y^2+Max(Abs(x-(%.17g))-(%.17g),0)^2)",CableX(cable),FEMCableWaveFootprint~{cable});
      FEMSources() += {FEMFootprint};
    EndFor
    EndIf
    FEMDistance = FEMNextField; FEMNextField += 1; Field[FEMDistance] = Min; Field[FEMDistance].FieldsList = {FEMSources()};
    // Grow the lossy-earth exterior wave target geometrically with distance.
    If(medium == 1 && FEMKappaA~{1} > 0)
    FEMWaveField = FEMNextField; FEMNextField += 1; Field[FEMWaveField] = MathEval;
    // MathEval is not reentrant: inline footprints instead of evaluating their fields.
    If(FEMEarthLayerActive)
      // This minimum contains only the cable Distance field.
      Field[FEMWaveField].F = Sprintf("Min(%.17g,%.17g*Exp(F%g*%.17g/2))",FEMRemote,FEMWave,FEMDistance,FEMKappaA~{1});
    Else
      FEMWaveDistanceExpression = Sprintf("F%g",FEMSources(0));
      For cable In {0:NumCables-1}
        FEMWaveDistanceExpression = StrCat["Min(",FEMWaveDistanceExpression,
          Sprintf(",Sqrt(y^2+Max(Abs(x-(%.17g))-(%.17g),0)^2))",CableX(cable),FEMCableWaveFootprint~{cable})];
      EndFor
      Field[FEMWaveField].F = StrCat[Sprintf("Min(%.17g,%.17g*Exp((",FEMRemote,FEMWave),
        FEMWaveDistanceExpression,Sprintf(")*%.17g/2))",FEMKappaA~{1})];
    EndIf
    Else
    FEMWaveField = FEMNextField; FEMNextField += 1; Field[FEMWaveField] = Threshold;
    Field[FEMWaveField].InField = FEMDistance; Field[FEMWaveField].SizeMin = FEMWave;
    Field[FEMWaveField].SizeMax = FEMRemote; Field[FEMWaveField].DistMin = FEMDecay;
    Field[FEMWaveField].DistMax = 2*FEMDecay;
    EndIf
    FEMMeasurementSources~{medium}() += {FEMWaveField};
    FEMField = FEMNextField; FEMNextField += 1; Field[FEMField] = Restrict; Field[FEMField].InField = FEMWaveField;
    Field[FEMField].IncludeBoundary = 1; Field[FEMField].SurfacesList = {FEMSurfaces()}; FEMBackground() += {FEMField};
  EndIf
EndFor
If(ConductorGeometryTolerance <= 0 || ConductorSkinDepthElements <= 0 || ConductorMeshGrowth < 1 || ConductorSkinDepths <= 0 || ConductorThicknessElements < 1 || ConductorThicknessElements != Floor(ConductorThicknessElements))
  Error("Conductor mesh controls must be positive; growth must be at least one");
EndIf
// One resolution scale also controls angular, first-normal and interior targets.
// FEMCircleSegments is shared with the annular target in parameters.pro.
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
    FEMSigma = MaterialSigma~{material}(FrequencyIndex-1);
    FEMB = FEMOmega*MaterialEpsilon~{material}(FrequencyIndex-1);
    FEMH = Sqrt(FEMSigma^2+FEMB^2); FEMMu = MaterialMu(material-1);
    If(FEMB >= 0 && FEMH+FEMB > 0) FEMDecay = Abs(FEMSigma)*Sqrt(FEMOmega*FEMMu/(2*(FEMH+FEMB)));
    Else FEMDecay = Sqrt(FEMOmega*FEMMu*(FEMH-FEMB)/2); EndIf
    FEMPhase = Sqrt(FEMOmega*FEMMu*(FEMH+FEMB)/2);
    FEMDelta = 1e300; If(FEMDecay > 0) FEMDelta = 1/FEMDecay; EndIf
    FEMWidth = RegionWidth~{region};
    FEMContourSize = RegionSize~{region};
    FEMDivisions = RegionDivisions~{region};
    FEMFraction = RegionFraction~{region};
    FEMCap = MeshSizeFactor*FEMWidth/FEMDivisions; FEMBulk = Min(RegionSize~{region},FEMCap);
    If(FEMDecay*FEMWidth <= ConductorSkinDepths && FEMPhase > 0) FEMBulk = Min(FEMBulk,MeshSizeFactor*2*Pi/(12*FEMPhase)); EndIf
    FEMExtent = Min(ConductorSkinDepths*FEMDelta,FEMFraction*FEMWidth);
    If(FEMConductorStrips~{region}) FEMExtent = FEMStripDepth~{region}; EndIf
    FEMFirst = Min(MeshSizeFactor*FEMDelta/ConductorSkinDepthElements,FEMCap);
    // A region whose layer takes no part of its width has no layers: its bulk is graded
    // from the skin of its terminal.
    FEMLayers = 0; FEMSide = RegionSize~{region};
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
        FEMAngularIntervals = Max(FEMCircleSegments,FEMLayerSegments)*FEMConductorArcFractions~{region}(arc);
        FEMAngularEpsilon = 0;
        If(FEMAngularIntervals > 0)
          FEMAngularEpsilon = 2^(Floor(Log(FEMAngularIntervals)/Log(2))-52);
        EndIf
        FEMAngular = Ceil(FEMAngularIntervals-64*FEMAngularEpsilon)+1;
        FEMArcNodes = Max(2,Max(FEMAngular,FEMLocal));
        FEMRadius = FEMConductorArcLengths~{region}(arc)/(2*Pi*FEMConductorArcFractions~{region}(arc));
        FEMCurveSegments~{FEMCurve} = Max(FEMCircleSegments,2*Pi*FEMRadius/RegionSize~{region});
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
    // These passive constants are also retained for mesh-parity inspection.
    FEMConductorDelta~{region} = FEMDelta; FEMConductorFirst~{region} = FEMFirst;
    FEMConductorExtent~{region} = FEMExtent; FEMConductorBulk~{region} = FEMBulk;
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
    FEMAnnularGapSegments~{patch}() += {Max(FEMCircleSegments,FEMGap)};
    FEMSegments = Max(FEMCircleSegments,2*Pi*FEMRadius/RegionSize~{region});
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
            FEMIntervals = FEMCircleSegments*FEMSmallerFraction;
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
            FEMIntervals = FEMCircleSegments*FEMLargerFraction;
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
  FEMOuter = FEMAnnularArcs~{patch}(0); FEMAnnularNodes~{patch} = FEMCurveNodes~{FEMOuter};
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
    FEMContourSize = RegionSize~{region};
    For arc In {0:#FEMRegionCurves~{region}()-1}
      FEMCurve = FEMRegionCurves~{region}(arc);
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
  Field[FEMEarthLayer].Size = MeshWaveEarth; Field[FEMEarthLayer].Ratio = 1.4;
  Field[FEMEarthLayer].Thickness = FEMEarthLayerThickness; Field[FEMEarthLayer].Quads = 0;
  FEMExcluded() = Surface{:}; FEMExcluded() -= {FEMEarthSurfaces()};
  Field[FEMEarthLayer].ExcludedSurfacesList = {FEMExcluded()};
  BoundaryLayer Field = FEMEarthLayer;
  FEMLayerSize = FEMNextField; FEMNextField += 1; Field[FEMLayerSize] = MathEval;
  Field[FEMLayerSize].F = Sprintf("Min(%.17g,%.17g+%.17g*Max(0,Abs(y)-%.17g))",MeshRemoteEarth,MeshWaveEarth,MeshGrowthSlope,FEMEarthLayerThickness);
  FEMMeasurementSources~{1}() += {FEMLayerSize};
  // The shared interface also refines the adjacent air triangles. Floating
  // air lines must resolve that boundary neighbourhood without sizing surfaces.
  FEMInterfaceLineSize = FEMNextField; FEMNextField += 1; Field[FEMInterfaceLineSize] = MathEval;
  Field[FEMInterfaceLineSize].F = Sprintf("Min(%.17g,%.17g+%.17g*Abs(y))",MeshRemoteAir,MeshWaveEarth,MeshGrowthSlope);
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

// Native values are recorded for inspection; Julia never reconstructs them.
If(Exists(MeshMetadataPath))
  Printf("pml_ppw_clamp_bounds %.17g %.17g",PmlPPWClampMin,PmlPPWClampMax) >> MeshMetadataPath;
  Printf("pml_medium_points_per_wavelength %.17g %.17g",FEMPmlPPW~{0},FEMPmlPPW~{1}) >> MeshMetadataPath;
  Printf("physical_domain_halfwidth_m %.17g",DomainHalfwidth) > MeshMetadataPath;
  Printf("measurement_line_size_factor %.17g",MeasurementLineSizeFactor) >> MeshMetadataPath;
  Printf("pml_thickness_m %.17g %.17g %.17g",PmlSideThickness,PmlTopThickness,PmlBottomThickness) >> MeshMetadataPath;
  Printf("minimum_mesh_size_m %.17g",Mesh.MeshSizeMin) >> MeshMetadataPath;
  Printf("domain_mesh_size_m %.17g",MeshBulk) >> MeshMetadataPath;
  Printf("earth_interface_layer %.17g %g",FEMEarthLayerThickness,FEMEarthLayerClippedOrOmitted) >> MeshMetadataPath;
  Printf("air_excited %g",FEMAirExcited) >> MeshMetadataPath;
  Printf("interface_mesh_size_m %.17g",MeshInterface) >> MeshMetadataPath;
  Printf("exterior_mesh_sizes_m %.17g %.17g",MeshRemoteAir,MeshRemoteEarth) >> MeshMetadataPath;
  Printf("exterior_start_radius_m %.17g",MeshExteriorStart) >> MeshMetadataPath;
  Printf("wave_mesh_sizes_m %.17g %.17g",MeshWaveAir,MeshWaveEarth) >> MeshMetadataPath;
  Printf("wave_decay_radii_m %.17g %.17g",MeshDecayAir,MeshDecayEarth) >> MeshMetadataPath;
  Printf("adjacent_growth_factor %.17g",MeshGrowth) >> MeshMetadataPath;
  Printf("pml_eta %.17g %.17g %.17g",PmlSideEta,PmlTopEta,PmlBottomEta) >> MeshMetadataPath;
  Printf("pml_strength %.17g %.17g %.17g",PmlSideStrength,PmlTopStrength,PmlBottomStrength) >> MeshMetadataPath;
  Printf("transverse_wavenumbers %.17g %.17g %.17g %.17g",FEMKappaA~{0},FEMKappaB~{0},FEMKappaA~{1},FEMKappaB~{1}) >> MeshMetadataPath;
  Printf("cutoff_flags %g %g",FEMCutoff~{0},FEMCutoff~{1}) >> MeshMetadataPath;
  Printf("sizing_floor_flags %g %g",FEMPmlFloorActive~{0},FEMPmlFloorActive~{1}) >> MeshMetadataPath;
  Printf("pml_effective_layers %g %g %g",FEMPmlSideLayers,FEMPmlTopLayers,FEMPmlBottomLayers) >> MeshMetadataPath;
  Printf("pml_side_attenuation %.17g %.17g",FEMPmlSideAttenuation~{0},FEMPmlSideAttenuation~{1}) >> MeshMetadataPath;
  Printf("pml_top_attenuation %.17g",FEMPmlTopAttenuation) >> MeshMetadataPath;
  Printf("pml_bottom_attenuation %.17g",FEMPmlBottomAttenuation) >> MeshMetadataPath;
  Printf("pml_side_net_attenuation %.17g %.17g",FEMPmlSideNetAttenuation~{0},FEMPmlSideNetAttenuation~{1}) >> MeshMetadataPath;
  Printf("pml_top_net_attenuation %.17g",FEMPmlTopNetAttenuation) >> MeshMetadataPath;
  Printf("pml_bottom_net_attenuation %.17g",FEMPmlBottomNetAttenuation) >> MeshMetadataPath;
  For region In {0:NumPhysicalRegions-1}
    Printf("region_mesh_sizes_m %.17g",RegionSize~{region}) >> MeshMetadataPath;
  EndFor
  For cable In {0:NumCables-1}
    Printf("cable_outer_mesh_sizes_m %.17g",CableSize~{cable}) >> MeshMetadataPath;
    Printf("cable_interface_mesh_sizes_m %.17g",MeshCableInterface~{cable}) >> MeshMetadataPath;
  EndFor
  For region In {0:NumPhysicalRegions-1}
    If(FEMConductor~{region})
      Printf("conductor_targets %.17g %.17g %.17g %.17g",FEMConductorDelta~{region},FEMConductorFirst~{region},FEMConductorExtent~{region},FEMConductorBulk~{region}) >> MeshMetadataPath;
    Else Printf("conductor_targets null") >> MeshMetadataPath; EndIf
  EndFor
EndIf

// Exact polygon CAD uses degree-one polylines. Resolve their turns without
// making each source tessellation chord an independent meshing entity.
For i In {0:#FEMPolygonCurves()-1}
  FEMCurve = FEMPolygonCurves(i);
  FEMSize = Sqrt(FEMPolygonAreaScales(i)*ConductorGeometryTolerance);
  FEMEnds() = {FEMPolygonFirstPoints(i),FEMPolygonLastPoints(i)};
  For point In {0:1}
    FEMTag = FEMEnds(point);
    If(Exists(FEMPointSize~{FEMTag})) FEMSize = Min(FEMSize,FEMPointSize~{FEMTag}); EndIf
  EndFor
  Transfinite Curve {FEMCurve} = Max(2,Ceil(FEMPolygonLengths(i)/FEMSize)+1);
EndFor
