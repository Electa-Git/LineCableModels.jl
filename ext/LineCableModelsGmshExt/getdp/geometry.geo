// Cartesian exterior around the serialized physical CAD. Dimensions and
// resolution targets have already been evaluated in parameters.pro.
// GEO compares distances relative to the model's bounding-box diagonal. Keep
// the declared physical CAD tolerance when the exterior grows near DC.
FEMBoxWidth = 2*(DomainHalfwidth+PmlSideThickness);
FEMBoxHeight = 2*DomainHalfwidth+PmlTopThickness+PmlBottomThickness;
Geometry.Tolerance = CADGeometryTolerance/Max(1,Sqrt(FEMBoxWidth^2+FEMBoxHeight^2));
Geometry.ToleranceBoolean = 0;
Macro FEMEdgeMesh
  FEMEdgeFirst = Min(FEMEdgeFirst,FEMEdgeLast);
  If(FEMEdgeFirst == FEMEdgeLast)
    FEMEdgeCount = Max(2,Ceil(FEMEdgeLength/FEMEdgeLast)); FEMEdgeRatio = 1;
  Else
    FEMEdgeGap = (FEMEdgeLast-FEMEdgeFirst)/FEMEdgeFirst;
    FEMEdgeLog = FEMEdgeGap < 1e-6 ? FEMEdgeGap*(1-FEMEdgeGap/2+FEMEdgeGap^2/3) : Log(FEMEdgeLast/FEMEdgeFirst);
    FEMEdgeCount = Max(2,Ceil(FEMEdgeLength*FEMEdgeLog/(FEMEdgeLast-FEMEdgeFirst)));
    FEMEdgeRatio = Exp(FEMEdgeLog/(FEMEdgeCount-1));
  EndIf
  If(FEMEdgeReverse) FEMEdgeRatio = 1/FEMEdgeRatio; EndIf
  Transfinite Curve {FEMEdgeCurve} = FEMEdgeCount+1 Using Progression FEMEdgeRatio;
Return

// A line across a layer, from FEMChainStart to FEMChainEnd, as one line of one interval between each two nodes of
// the layer's direction (parameters.pro). FEMChainInner is the coordinate of the layer's entry, FEMChainSign the
// outward sense, FEMChainFixed the other coordinate, and FEMChainFromInner is 1 when the start is the entry.
// A transfinite surface whose sides are such lines takes its four corners by hand.
Macro FEMChain
  FEMChainLines() = {}; FEMChainPrevious = FEMChainStart;
  FEMChainCount = #FEMPmlU~{FEMChainDirection}()-1;
  For node In {1:FEMChainCount}
    If(node == FEMChainCount)
      FEMChainNext = FEMChainEnd;
    Else
      FEMChainU = FEMChainFromInner ? FEMPmlU~{FEMChainDirection}(node) : FEMPmlU~{FEMChainDirection}(FEMChainCount-node);
      FEMChainCoordinate = FEMChainInner+FEMChainSign*FEMChainThickness*FEMChainU;
      FEMChainNext = newp;
      If(FEMChainHorizontal)
        Point(FEMChainNext) = {FEMChainCoordinate,FEMChainFixed,0,MeshBulk};
      Else
        Point(FEMChainNext) = {FEMChainFixed,FEMChainCoordinate,0,MeshBulk};
      EndIf
    EndIf
    FEMChainLine = newl; Line(FEMChainLine) = {FEMChainPrevious,FEMChainNext};
    Transfinite Curve {FEMChainLine} = 2;
    FEMChainLines() += {FEMChainLine}; FEMChainPrevious = FEMChainNext;
  EndFor
Return

FEMLeft = Xcenter-DomainHalfwidth; FEMRight = Xcenter+DomainHalfwidth;
FEMInnerX() = {FEMLeft,FEMRight};
FEMGridX() = {FEMLeft-PmlSideThickness,FEMInnerX(),FEMRight+PmlSideThickness};
FEMGridY() = {-DomainHalfwidth-PmlBottomThickness,-DomainHalfwidth,0,DomainHalfwidth,DomainHalfwidth+PmlTopThickness};
FEMNx = #FEMGridX(); FEMNy = #FEMGridY();
For ix In {0:FEMNx-1}
  For iy In {0:FEMNy-1}
    FEMGridPoint~{ix}~{iy} = newp;
    Point(FEMGridPoint~{ix}~{iy}) = {FEMGridX(ix),FEMGridY(iy),0,MeshBulk};
  EndFor
EndFor
For ix In {0:FEMNx-2}
  For iy In {0:FEMNy-1}
    // Interior horizontal lines are needed only at the bottom and top.
    If(ix == 0 || ix == FEMNx-2 || iy == 0 || iy == 1 || iy == 3 || iy == 4)
      If(ix == 0 || ix == FEMNx-2)
        FEMChainDirection = 0; FEMChainHorizontal = 1; FEMChainThickness = PmlSideThickness;
        FEMChainStart = FEMGridPoint~{ix}~{iy}; FEMChainEnd = FEMGridPoint~{ix+1}~{iy}; FEMChainFixed = FEMGridY(iy);
        FEMChainFromInner = ix != 0; FEMChainInner = ix == 0 ? FEMLeft : FEMRight; FEMChainSign = ix == 0 ? -1 : 1;
        Call FEMChain;
        FEMH~{ix}~{iy}() = FEMChainLines();
      Else
        FEMHorizontal~{ix}~{iy} = newl;
        Line(FEMHorizontal~{ix}~{iy}) = {FEMGridPoint~{ix}~{iy},FEMGridPoint~{ix+1}~{iy}};
        FEMRemote = iy < 2 ? MeshRemoteEarth : MeshRemoteAir;
        Transfinite Curve {FEMHorizontal~{ix}~{iy}} = Max(2,Ceil((FEMGridX(ix+1)-FEMGridX(ix))/FEMRemote))+1;
        FEMH~{ix}~{iy}() = {FEMHorizontal~{ix}~{iy}};
      EndIf
    EndIf
  EndFor
EndFor
For ix In {0:FEMNx-1}
  For iy In {0:FEMNy-2}
    If(iy == 0 || iy == 3 || ix == 0 || ix == 1 || ix == FEMNx-2 || ix == FEMNx-1)
      If(iy == 0 || iy == 3)
        FEMChainDirection = iy == 0 ? 2 : 1; FEMChainHorizontal = 0;
        FEMChainThickness = iy == 0 ? PmlBottomThickness : PmlTopThickness;
        FEMChainStart = FEMGridPoint~{ix}~{iy}; FEMChainEnd = FEMGridPoint~{ix}~{iy+1}; FEMChainFixed = FEMGridX(ix);
        FEMChainFromInner = iy == 3; FEMChainInner = iy == 0 ? -DomainHalfwidth : DomainHalfwidth; FEMChainSign = iy == 0 ? -1 : 1;
        Call FEMChain;
        FEMV~{ix}~{iy}() = FEMChainLines();
      Else
        FEMVertical~{ix}~{iy} = newl;
        Line(FEMVertical~{ix}~{iy}) = {FEMGridPoint~{ix}~{iy},FEMGridPoint~{ix}~{iy+1}};
        FEMV~{ix}~{iy}() = {FEMVertical~{ix}~{iy}};
        FEMEdgeCurve = FEMVertical~{ix}~{iy}; FEMEdgeLength = DomainHalfwidth;
        FEMEdgeLast = iy == 1 ? MeshRemoteEarth : MeshRemoteAir;
        FEMWave = iy == 1 ? MeshWaveEarth : MeshWaveAir;
        FEMEdgeFirst = Min(FEMEdgeLast,Min(MeshBulk,FEMWave));
        FEMEdgeReverse = iy == 1;
        Call FEMEdgeMesh;
      EndIf
    EndIf
  EndFor
EndFor

// One seed source: cable centres, plus the layout's existing central seeds.
FEMInterfaceCandidates() = {CableX(),Xcenter,Xcenter-2,Xcenter+2};
FEMInterfaceCandidates() = Unique[FEMInterfaceCandidates()];
FEMInterfaceTolerance = Max(1e-9,1e-12*(FEMRight-FEMLeft));
FEMInterfaceX() = {FEMLeft}; FEMInterfaceSizes() = {Min(MeshBulk,MeshInterface)};
For i In {0:#FEMInterfaceCandidates()-1}
  FEMX = FEMInterfaceCandidates(i); FEMSize = MeshBulk;
  If(Abs(FEMX-Xcenter) <= FEMInterfaceTolerance) FEMSize = Min(FEMSize,MeshInterface); EndIf
  For cable In {0:NumCables-1}
    If(Abs(FEMX-CableX(cable)) <= FEMInterfaceTolerance) FEMSize = Min(FEMSize,MeshCableInterface~{cable}); EndIf
  EndFor
  FEMLast = #FEMInterfaceX()-1;
  FEMMergeDistance = Max(FEMInterfaceTolerance,.1*Min(FEMSize,FEMInterfaceSizes(FEMLast)));
  If(FEMX-FEMInterfaceX(FEMLast) > FEMMergeDistance && FEMRight-FEMX > Max(FEMInterfaceTolerance,.1*FEMSize))
    FEMInterfaceX() += {FEMX}; FEMInterfaceSizes() += {FEMSize};
  ElseIf(Abs(FEMX-FEMInterfaceX(FEMLast)) <= FEMMergeDistance)
    FEMInterfaceSizes(FEMLast) = Min(FEMInterfaceSizes(FEMLast),FEMSize);
  EndIf
EndFor
FEMInterfaceX() += {FEMRight}; FEMInterfaceSizes() += {Min(MeshBulk,MeshInterface)};
FEMInterfacePoints() = {FEMGridPoint~{1}~{2}};
For i In {1:#FEMInterfaceX()-2}
  FEMPoint = newp; Point(FEMPoint) = {FEMInterfaceX(i),0,0,MeshInterface};
  FEMInterfacePoints() += {FEMPoint};
EndFor
FEMInterfacePoints() += {FEMGridPoint~{FEMNx-2}~{2}};
FEMFiniteInterface() = {};
For i In {0:#FEMInterfacePoints()-2}
  If(FEMInterfaceX(i+1)-FEMInterfaceX(i) < FEMInterfaceTolerance) Error("Interface segment shorter than native tolerance"); EndIf
  FEMCurve = newl; Line(FEMCurve) = {FEMInterfacePoints(i),FEMInterfacePoints(i+1)};
  FEMFiniteInterface() += {FEMCurve};
EndFor
FEMAirOutline() = {FEMVertical~{FEMNx-2}~{2}};
FEMEarthOutline() = {-FEMVertical~{1}~{1}};
For ix In {FEMNx-3:1:-1}
  FEMAirOutline() += {-FEMHorizontal~{ix}~{3}};
EndFor
For ix In {1:FEMNx-3}
  FEMEarthOutline() += {FEMHorizontal~{ix}~{1}};
EndFor
FEMAirOutline() += {-FEMVertical~{1}~{2}};
FEMEarthOutline() += {FEMVertical~{FEMNx-2}~{1}};
FEMLoop = newll; Curve Loop(FEMLoop) = {FEMFiniteInterface(),FEMAirOutline()};
FEMAirSurface = news; Plane Surface(FEMAirSurface) = {FEMLoop,FEMAirHoles()};
FEMAirSurfaces() = {FEMAirSurface,FEMAirPockets()};
FEMReverseInterface() = {};
For i In {#FEMFiniteInterface()-1:0:-1}
  FEMReverseInterface() += {-FEMFiniteInterface(i)};
EndFor
// A logarithmic radial midpoint lies strictly between each cable and the
// midpoint of its clear gap. The charge annuli therefore have disjoint closures.
FEMChargeSurfaces() = {}; FEMChargeBoundary() = {};
// physical.geo lists the separate earth holes in burial order, as generated
// by build(Geometry). Any pair whose enclosing disks meet uses one common
// charge patch, including the case where touching outlines merge their holes.
FEMBuriedIndex = 0; FEMJoined = 0; FEMSoilRadius = 0;
FEMMinX = FEMRight; FEMMaxX = FEMLeft; FEMMinY = 0; FEMMaxY = -DomainHalfwidth;
For cable In {0:NumCables-1}
  FEMCX = CableX(cable); FEMCY = CableY(cable); FEMR = CableRadius(cable);
  If(FEMCY<0)
    FEMGap~{cable} = -FEMCY-FEMR;
    For other In {0:NumCables-1}
      If(other != cable && CableY(other)<0)
        FEMGap~{cable} = Min(FEMGap~{cable},Sqrt((CableX(other)-FEMCX)^2+(CableY(other)-FEMCY)^2)-FEMR-CableRadius(other));
      EndIf
    EndFor
    If(FEMBuriedIndex < #FEMEarthHoles()) FEMCableHole~{cable} = FEMEarthHoles(FEMBuriedIndex); EndIf
    FEMBuriedIndex += 1;
    If(FEMGap~{cable}<=CADGeometryTolerance) FEMJoined = 1; EndIf
    FEMMinX = Min(FEMMinX,FEMCX-FEMR); FEMMaxX = Max(FEMMaxX,FEMCX+FEMR);
    FEMMinY = Min(FEMMinY,FEMCY-FEMR); FEMMaxY = Max(FEMMaxY,FEMCY+FEMR);
    FEMSoilRadius = Max(FEMSoilRadius,FEMR);
  EndIf
EndFor
If(FEMJoined || FEMBuriedIndex != #FEMEarthHoles())
  For cable In {0:NumCables-1}
    FEMCenter~{cable} = newp; Point(FEMCenter~{cable}) = {CableX(cable),CableY(cable),0,MeshBulk};
  EndFor
  // Contacting outlines may form one exterior hole and interior pockets.
  // Surround the existing holes together. The margin is the same logarithmic
  // radial increment as for a separate cable, bounded by the exterior walls.
  FEMClear = Min(Min(FEMMinX-FEMLeft,FEMRight-FEMMaxX),Min(FEMMinY+DomainHalfwidth,-FEMMaxY));
  FEMMargin = (FEMClear/2)/(1+Sqrt(1+FEMClear/(2*FEMSoilRadius)));
  FEMXX() = {FEMMinX-FEMMargin,FEMMaxX+FEMMargin,FEMMaxX+FEMMargin,FEMMinX-FEMMargin};
  FEMYY() = {FEMMinY-FEMMargin,FEMMinY-FEMMargin,FEMMaxY+FEMMargin,FEMMaxY+FEMMargin};
  For corner In {0:3}
    FEMCorner~{corner} = newp; Point(FEMCorner~{corner}) = {FEMXX(corner),FEMYY(corner),0,MeshBulk};
  EndFor
  For corner In {0:3}
    FEMNextCorner = (corner+1)%4; FEMEdge = newl; Line(FEMEdge) = {FEMCorner~{corner},FEMCorner~{FEMNextCorner}};
    FEMChargeBoundary() += {FEMEdge};
  EndFor
  FEMRing = newll; Curve Loop(FEMRing) = {FEMChargeBoundary()};
  FEMAnnulus = news; Plane Surface(FEMAnnulus) = {FEMRing,FEMEarthHoles()};
  FEMChargeSurfaces() += {FEMAnnulus}; FEMEarthHoles() = {FEMRing};
Else
  For cable In {0:NumCables-1}
    FEMCenter~{cable} = newp; Point(FEMCenter~{cable}) = {CableX(cable),CableY(cable),0,MeshBulk};
    If(CableY(cable)<0)
      FEMCX = CableX(cable); FEMCY = CableY(cable); FEMR = CableRadius(cable); FEMGap = FEMGap~{cable};
      // Charge is resolved explicitly up to the logarithmic radial midpoint
      // between the metal and the shorter of the half gap and one earth
      // attenuation length. Both limits vary continuously with frequency.
      FEMChargeDepth = FEMGap/2;
      If(FEMKappaA~{1}>0) FEMChargeDepth = Min(FEMChargeDepth,1/FEMKappaA~{1}); EndIf
      FEMReach = Sqrt(FEMR*(FEMR+FEMChargeDepth));
      For corner In {0:3}
        FEMCorner~{corner} = newp;
        Point(FEMCorner~{corner}) = {FEMCX+FEMReach*Cos(corner*Pi/2),FEMCY+FEMReach*Sin(corner*Pi/2),0,MeshBulk};
      EndFor
      FEMArcs() = {};
      For corner In {0:3}
        FEMNextCorner = (corner+1)%4;
        FEMArc = newl; Circle(FEMArc) = {FEMCorner~{corner},FEMCenter~{cable},FEMCorner~{FEMNextCorner}};
        FEMArcs() += {FEMArc};
      EndFor
      FEMRing = newll; Curve Loop(FEMRing) = {FEMArcs()};
      FEMAnnulus = news; Plane Surface(FEMAnnulus) = {FEMRing,FEMCableHole~{cable}};
      FEMChargeSurfaces() += {FEMAnnulus}; FEMChargeBoundary() += {FEMArcs()};
      FEMEarthHoles() -= {FEMCableHole~{cable}}; FEMEarthHoles() += {FEMRing};
    EndIf
  EndFor
EndIf
FEMLoop = newll; Curve Loop(FEMLoop) = {FEMReverseInterface(),FEMEarthOutline()};
FEMEarthSurface = news; Plane Surface(FEMEarthSurface) = {FEMLoop,FEMEarthHoles()};
FEMEarthSurfaces() = {FEMEarthSurface,FEMEarthPockets(),FEMChargeSurfaces()};
FEMAirPml() = {}; FEMEarthPml() = {}; FEMOuterAir() = {}; FEMOuterEarth() = {};
FEMInterfaceCurves() = FEMFiniteInterface();
For ix In {0:FEMNx-2}
  For iy In {0:FEMNy-2}
    If(ix == 0 || ix == FEMNx-2 || iy == 0 || iy == 3)
      FEMLower() = FEMH~{ix}~{iy}(); FEMUpper() = FEMH~{ix}~{iy+1}();
      FEMRightCurve() = FEMV~{ix+1}~{iy}(); FEMLeftCurve() = FEMV~{ix}~{iy}();
      FEMLoopCurves() = {FEMLower(),FEMRightCurve()};
      For i In {1:#FEMUpper()}
        FEMLoopCurves() += {-FEMUpper(#FEMUpper()-i)};
      EndFor
      For i In {1:#FEMLeftCurve()}
        FEMLoopCurves() += {-FEMLeftCurve(#FEMLeftCurve()-i)};
      EndFor
      FEMLoop = newll; Curve Loop(FEMLoop) = {FEMLoopCurves()};
      FEMSurface = news; Plane Surface(FEMSurface) = {FEMLoop};
      Transfinite Surface {FEMSurface} = {FEMGridPoint~{ix}~{iy},FEMGridPoint~{ix+1}~{iy},FEMGridPoint~{ix+1}~{iy+1},FEMGridPoint~{ix}~{iy+1}} AlternateLeft;
      If(PmlQuadrangles) Recombine Surface {FEMSurface}; EndIf
      FEMOuter() = {};
      If(ix == 0) FEMOuter() += {FEMLeftCurve()}; EndIf
      If(ix == FEMNx-2) FEMOuter() += {FEMRightCurve()}; EndIf
      If(iy == 0) FEMOuter() += {FEMLower()}; EndIf
      If(iy == 3) FEMOuter() += {FEMUpper()}; EndIf
      If(iy >= 2)
        FEMAirPml() += {FEMSurface}; FEMOuterAir() += {FEMOuter()};
      Else
        FEMEarthPml() += {FEMSurface}; FEMOuterEarth() += {FEMOuter()};
      EndIf
      If(iy == 1 && (ix == 0 || ix == FEMNx-2)) FEMInterfaceCurves() += {FEMUpper()}; EndIf
    EndIf
  EndFor
EndFor

// Independent sampling curves have their own points and no surface embedding.
FEMSamplingPoints() = {};
FEMMeasurementPhysical~{0}() = {}; FEMMeasurementPhysical~{1}() = {};
For region In {0:NumPhysicalRegions-1}
  FEMMeasurementBounds~{region}() = BoundingBox Curve {FEMRegionCurves~{region}()};
EndFor
For terminal In {0:NumTerminals-1}
  FEMReceiverEarthCurves~{terminal}() = {};
  FEMShift = Min(1e-5,.01*FEMReceiverMetalDimension(terminal));
  FEMX = FEMReceiverX(terminal)+FEMShift;
  FEMRayX~{terminal} = FEMX;
  // The restricted measurement field supplies the local line targets.
  FEMEnd = newp; Point(FEMEnd) = {FEMX,FEMReceiverY(terminal),0,MeshRemoteMax};
  // Every line starts at infinite depth: the outer boundary of the bottom layer, through it.
  FEMStartY = -DomainHalfwidth;
  FEMStart = newp; Point(FEMStart) = {FEMX,FEMStartY,0,MeshRemoteMax};
  // Seed every crossed cable neighbourhood and the interface where the line crosses it. These
  // are independent points on the floating line. These points do not constrain the surface
  // mesh. Without seeds, 1D size integration can miss a narrow exterior field dip.
  FEMMeasureY() = {FEMStartY,FEMReceiverY(terminal)};
  If(FEMReceiverY(terminal) > 0) FEMMeasureY() += {0}; EndIf
  For region In {0:NumPhysicalRegions-1}
    FEMBounds() = FEMMeasurementBounds~{region}();
    If(FEMX >= FEMBounds(0) && FEMX <= FEMBounds(3))
      For side In {0:1}
        FEMSeedY = FEMBounds(1+3*side);
        If(FEMSeedY > FEMStartY+CADGeometryTolerance && FEMSeedY < FEMReceiverY(terminal)-CADGeometryTolerance)
          FEMMergeDistance = Abs(FEMSeedY-FEMMeasureY(0));
          For i In {1:#FEMMeasureY()-1}
            FEMMergeDistance = Min(FEMMergeDistance,Abs(FEMSeedY-FEMMeasureY(i)));
          EndFor
          If(FEMMergeDistance >= CADGeometryTolerance) FEMMeasureY() += {FEMSeedY}; EndIf
        EndIf
      EndFor
    EndIf
  EndFor
  FEMMeasureY() = Unique(FEMMeasureY());
  FEMMeasurement() = {}; FEMPrevious = FEMStart;
  For segment In {1:#FEMMeasureY()-1}
    If(segment == #FEMMeasureY()-1) FEMNext = FEMEnd;
    Else FEMNext = newp; Point(FEMNext) = {FEMX,FEMMeasureY(segment),0,MeshRemoteMax}; EndIf
    FEMPhysical = newl; Line(FEMPhysical) = {FEMPrevious,FEMNext};
    // A segment lies in the air or in the earth, split at the interface.
    FEMMedium = (FEMMeasureY(segment-1)+FEMMeasureY(segment)) > 0 ? 0 : 1;
    FEMMeasurementPhysical~{FEMMedium}() += {FEMPhysical};
    If(FEMMedium == 1) FEMReceiverEarthCurves~{terminal}() += {FEMPhysical}; EndIf
    FEMMeasurement() += {FEMPhysical}; FEMPrevious = FEMNext;
  EndFor
  FEMOuter = newp; Point(FEMOuter) = {FEMX,-DomainHalfwidth-PmlBottomThickness,0,MeshRemoteEarth};
  // Through the bottom layer, each of its intervals in equal parts.
  FEMParts = Ceil(1/MeasurementLineSizeFactor); FEMCount = #FEMPmlU~{2}()-1; FEMPrevious = FEMOuter;
  For node In {1:FEMCount}
    FEMUOuter = FEMPmlU~{2}(FEMCount-node+1); FEMUInner = FEMPmlU~{2}(FEMCount-node);
    For part In {1:FEMParts}
      If(node == FEMCount && part == FEMParts)
        FEMNext = FEMStart;
      Else
        FEMNext = newp;
        Point(FEMNext) = {FEMX,-DomainHalfwidth-PmlBottomThickness*(FEMUOuter+(FEMUInner-FEMUOuter)*part/FEMParts),0,MeshRemoteEarth};
      EndIf
      FEMPmlLine = newl; Line(FEMPmlLine) = {FEMPrevious,FEMNext};
      Transfinite Curve {FEMPmlLine} = 2;
      FEMMeasurement() += {FEMPmlLine}; FEMPrevious = FEMNext;
    EndFor
  EndFor
  FEMSamplingPoints() += {FEMEnd};
  Physical Curve(Sprintf("LCM/measurement_line/%04g",terminal+1),MEASUREMENT_LINE+terminal) = {FEMMeasurement()};
EndFor
Physical Surface("LCM/domain/air",AIR_EM) = {FEMAirSurfaces()};
Physical Surface("LCM/domain/earth",EARTH_EM) = {FEMEarthSurfaces()};
Physical Surface("LCM/domain/air_pml",AIR_PML) = {FEMAirPml()};
Physical Surface("LCM/domain/earth_pml",EARTH_PML) = {FEMEarthPml()};
Physical Surface("LCM/domain/pml",DOMAIN_PML) = {FEMAirPml(),FEMEarthPml()};
Physical Curve("LCM/boundary/magnetic_dirichlet",OUTBND_EM) = {FEMOuterAir(),FEMOuterEarth()};
Physical Curve("LCM/boundary/electric_reference_air",OUTBND_ELE_AIR) = {FEMOuterAir()};
Physical Curve("LCM/boundary/electric_reference_earth",OUTBND_ELE_REF) = {FEMOuterEarth()};
Physical Curve("LCM/boundary/pml_inner",INNER_PML_BND) = {FEMAirOutline(),FEMEarthOutline()};
Physical Curve("LCM/interface/air_earth",INTERFACE_AIR_SOIL) = {FEMInterfaceCurves()};
// The projection of voltage.pro needs the field only on the surfaces that the measurement line of a traced terminal
// crosses. The bounding box of a surface includes both neighbours of a line that lies on its boundary.
If(FEMTracedTerminals)
  FEMCandidates~{0}() = {};
  For r In {0:NumPhysicalRegions-1}
    If(!FEMConductor~{r}) FEMCandidates~{0}() += {FEMRegionSurfaces~{r}()}; EndIf
  EndFor
  FEMCandidates~{1}() = {FEMEarthSurfaces(),FEMAirSurfaces()};
  FEMCandidates~{2}() = {FEMEarthPml(),FEMAirPml()};
  FEMReadTag() = {RECEIVER_CABLE,RECEIVER_WAVE,RECEIVER_PML};
  For medium In {0:2}
    FEMSelected() = {};
    If(#FEMCandidates~{medium}())
      For k In {0:#FEMCandidates~{medium}()-1}
        surf = FEMCandidates~{medium}(k);
        box() = BoundingBox Surface{surf};
        hit = 0;
        For terminal In {0:NumTerminals-1}
          If(!FEMFieldVoltage~{terminal} && FEMRayX~{terminal} >= box(0)-CADGeometryTolerance && FEMRayX~{terminal} <= box(3)+CADGeometryTolerance && FEMReceiverY(terminal) >= box(1)-CADGeometryTolerance && -DomainHalfwidth-PmlBottomThickness <= box(4)+CADGeometryTolerance)
            hit = 1;
          EndIf
        EndFor
        If(hit) FEMSelected() += {surf}; EndIf
      EndFor
    EndIf
    If(#FEMSelected()) Physical Surface(Sprintf("LCM/receiver_media/%g",medium),FEMReadTag(medium)) = {FEMSelected()}; EndIf
  EndFor
EndIf
If(#FEMChargeSurfaces() || #FEMEarthPockets())
  Physical Surface("LCM/earth/charge",CHARGE_EARTH) = {FEMChargeSurfaces(),FEMEarthPockets()};
EndIf
// The scalar reference on all direct-earth interfaces and outer walls is zero.
Physical Curve("LCM/earth/charge_reference",CHARGE_BOUNDARY) = {FEMChargeBoundary(),FEMInterfaceCurves(),FEMOuterAir(),FEMOuterEarth()};
Physical Surface("LCM/earth/direct",DIRECT_EARTH) = {FEMEarthSurface};

