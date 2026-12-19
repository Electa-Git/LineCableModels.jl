// Cartesian exterior around the serialized physical CAD. Dimensions and
// element sizes have already been evaluated in parameters.pro.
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
        Point(FEMChainNext) = {FEMChainCoordinate,FEMChainFixed,0};
      Else
        Point(FEMChainNext) = {FEMChainFixed,FEMChainCoordinate,0};
      EndIf
    EndIf
    FEMChainLine = newl; Line(FEMChainLine) = {FEMChainPrevious,FEMChainNext};
    Transfinite Curve {FEMChainLine} = 2;
    FEMChainLines() += {FEMChainLine}; FEMChainPrevious = FEMChainNext;
  EndFor
Return

// The measurement line of a terminal is a chain of edges of the mesh (voltage.pro). Outside the cables it is the
// vertical at the first abscissa of its points (model data), from the outer wall of the bottom layer to the point
// where it enters a cable, and from each point where it leaves a cable to the next one where it enters one.
// FEMVerticalX lists these abscissae, each once: the lines of the terminals within CADGeometryTolerance of each
// other share one. FEMColumn of a terminal is the index of its abscissa.
FEMLeft = Xcenter-DomainHalfwidth; FEMRight = Xcenter+DomainHalfwidth;
FEMVerticalX() = {};
For terminal In {0:NumTerminals-1}
  FEMNew = 1;
  For column In {0:#FEMVerticalX()-1}
    If(Fabs(FEMVerticalX(column)-FEMTargetX~{terminal}(0)) <= CADGeometryTolerance) FEMNew = 0; EndIf
  EndFor
  If(FEMNew) FEMVerticalX() += {FEMTargetX~{terminal}(0)}; EndIf
EndFor
FEMVerticalX() = Unique[FEMVerticalX()];
FEMColumns = #FEMVerticalX();
For terminal In {0:NumTerminals-1}
  For column In {0:FEMColumns-1}
    If(Fabs(FEMVerticalX(column)-FEMTargetX~{terminal}(0)) <= CADGeometryTolerance) FEMColumn~{terminal} = column; EndIf
  EndFor
EndFor

// The holes of the main face of each medium are curve loops of the curves that physical.geo lists for each.
FEMAirHoles() = {};
For hole In {0:NumAirHoles-1}
  FEMHole = newll; Curve Loop(FEMHole) = {FEMAirHoleCurves~{hole}()}; FEMAirHoles() += {FEMHole};
EndFor
FEMEarthHoles() = {};
For hole In {0:NumEarthHoles-1}
  FEMHole = newll; Curve Loop(FEMHole) = {FEMEarthHoleCurves~{hole}()}; FEMEarthHoles() += {FEMHole};
EndFor

// A logarithmic radial midpoint lies strictly between each cable and the
// midpoint of its clear gap. The charge annuli therefore have disjoint closures.
FEMChargeSurfaces() = {}; FEMChargeBoundary() = {};
// physical.geo lists the separate earth holes in burial order, as generated
// by build(Geometry). Any pair whose enclosing disks meet uses one common
// charge patch, including the case where touching outlines merge their holes.
FEMBuriedIndex = 0; FEMJoined = 0; FEMSoilRadius = 0;
// FEMPatchRadius is the radius of the charge patch of each cable, zero for a cable in the air. One common patch has
// the rectangle FEMXX, FEMYY instead. A measurement line crosses the outline of a patch at a point of it.
FEMPatchJoined = 0;
For cable In {0:NumCables-1}
  FEMPatchRadius~{cable} = 0;
EndFor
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
  FEMPatchJoined = 1;
  For cable In {0:NumCables-1}
    FEMCenter~{cable} = newp; Point(FEMCenter~{cable}) = {CableX(cable),CableY(cable),0};
  EndFor
  // Contacting outlines may form one exterior hole and interior pockets.
  // Surround the existing holes together. The margin is the same logarithmic
  // radial increment as for a separate cable, bounded by the exterior walls.
  FEMClear = Min(Min(FEMMinX-FEMLeft,FEMRight-FEMMaxX),Min(FEMMinY+DomainHalfwidth,-FEMMaxY));
  FEMMargin = (FEMClear/2)/(1+Sqrt(1+FEMClear/(2*FEMSoilRadius)));
  FEMXX() = {FEMMinX-FEMMargin,FEMMaxX+FEMMargin,FEMMaxX+FEMMargin,FEMMinX-FEMMargin};
  FEMYY() = {FEMMinY-FEMMargin,FEMMinY-FEMMargin,FEMMaxY+FEMMargin,FEMMaxY+FEMMargin};
  For corner In {0:3}
    FEMCorner~{corner} = newp; Point(FEMCorner~{corner}) = {FEMXX(corner),FEMYY(corner),0};
  EndFor
  // The bottom and the top of the rectangle have a point at each abscissa of a measurement line between its sides.
  FEMPrevious = FEMCorner~{0};
  For column In {0:FEMColumns-1}
    FEMJoinedCrosses~{column} = FEMVerticalX(column) > FEMXX(0)+CADGeometryTolerance && FEMVerticalX(column) < FEMXX(1)-CADGeometryTolerance;
    If(FEMJoinedCrosses~{column})
      FEMJoinedBottom~{column} = newp; Point(FEMJoinedBottom~{column}) = {FEMVerticalX(column),FEMYY(0),0};
      FEMEdge = newl; Line(FEMEdge) = {FEMPrevious,FEMJoinedBottom~{column}}; FEMChargeBoundary() += {FEMEdge};
      FEMPrevious = FEMJoinedBottom~{column};
    EndIf
  EndFor
  FEMEdge = newl; Line(FEMEdge) = {FEMPrevious,FEMCorner~{1}}; FEMChargeBoundary() += {FEMEdge};
  FEMEdge = newl; Line(FEMEdge) = {FEMCorner~{1},FEMCorner~{2}}; FEMChargeBoundary() += {FEMEdge};
  FEMPrevious = FEMCorner~{2};
  For column In {FEMColumns-1:0:-1}
    If(FEMJoinedCrosses~{column})
      FEMJoinedTop~{column} = newp; Point(FEMJoinedTop~{column}) = {FEMVerticalX(column),FEMYY(2),0};
      FEMEdge = newl; Line(FEMEdge) = {FEMPrevious,FEMJoinedTop~{column}}; FEMChargeBoundary() += {FEMEdge};
      FEMPrevious = FEMJoinedTop~{column};
    EndIf
  EndFor
  FEMEdge = newl; Line(FEMEdge) = {FEMPrevious,FEMCorner~{3}}; FEMChargeBoundary() += {FEMEdge};
  FEMEdge = newl; Line(FEMEdge) = {FEMCorner~{3},FEMCorner~{0}}; FEMChargeBoundary() += {FEMEdge};
  FEMRing = newll; Curve Loop(FEMRing) = {FEMChargeBoundary()};
  FEMAnnulus = news; Plane Surface(FEMAnnulus) = {FEMRing,FEMEarthHoles()};
  FEMChargeSurfaces() += {FEMAnnulus}; FEMEarthHoles() = {FEMRing}; FEMJoinedSurface = FEMAnnulus;
Else
  For cable In {0:NumCables-1}
    FEMCenter~{cable} = newp; Point(FEMCenter~{cable}) = {CableX(cable),CableY(cable),0};
    If(CableY(cable)<0)
      FEMCX = CableX(cable); FEMCY = CableY(cable); FEMR = CableRadius(cable); FEMGap = FEMGap~{cable};
      // Charge is resolved explicitly up to the logarithmic radial midpoint
      // between the metal and the shorter of the half gap and one earth
      // attenuation length. Both limits vary continuously with frequency.
      FEMChargeDepth = FEMGap/2;
      If(FEMKappaA~{1}>0) FEMChargeDepth = Min(FEMChargeDepth,1/FEMKappaA~{1}); EndIf
      FEMReach = Sqrt(FEMR*(FEMR+FEMChargeDepth));
      FEMPatchRadius~{cable} = FEMReach;
      // The circle of the patch has a point at each quarter turn and at each crossing of a measurement line. A
      // line within CADGeometryTolerance of the center crosses it at the bottom and the top quarter turns.
      FEMPatchAngles() = {0,Pi/2,Pi,3*Pi/2};
      For column In {0:FEMColumns-1}
        FEMDX = FEMVerticalX(column)-FEMCX;
        FEMPatchCrosses~{cable}~{column} = Fabs(FEMDX) < FEMReach-CADGeometryTolerance;
        FEMTopAngle~{column} = Pi/2; FEMBottomAngle~{column} = 3*Pi/2;
        If(FEMPatchCrosses~{cable}~{column} && Fabs(FEMDX) > CADGeometryTolerance)
          FEMPatchHalf = Sqrt(FEMReach^2-FEMDX^2);
          FEMTopAngle~{column} = Atan2(FEMPatchHalf,FEMDX); FEMBottomAngle~{column} = Atan2(-FEMPatchHalf,FEMDX)+2*Pi;
          FEMPatchAngles() += {FEMTopAngle~{column},FEMBottomAngle~{column}};
        EndIf
      EndFor
      FEMPatchAngles() = Unique[FEMPatchAngles()];
      FEMPatchPoints() = {};
      For i In {0:#FEMPatchAngles()-1}
        FEMPoint = newp;
        Point(FEMPoint) = {FEMCX+FEMReach*Cos(FEMPatchAngles(i)),FEMCY+FEMReach*Sin(FEMPatchAngles(i)),0};
        FEMPatchPoints() += {FEMPoint};
        For column In {0:FEMColumns-1}
          If(FEMPatchCrosses~{cable}~{column} && FEMPatchAngles(i) == FEMTopAngle~{column}) FEMPatchTop~{cable}~{column} = FEMPoint; EndIf
          If(FEMPatchCrosses~{cable}~{column} && FEMPatchAngles(i) == FEMBottomAngle~{column}) FEMPatchBottom~{cable}~{column} = FEMPoint; EndIf
        EndFor
      EndFor
      FEMArcs() = {}; FEMCount = #FEMPatchPoints();
      For i In {0:FEMCount-1}
        FEMArc = newl; Circle(FEMArc) = {FEMPatchPoints(i),FEMCenter~{cable},FEMPatchPoints((i+1)%FEMCount)};
        FEMArcs() += {FEMArc};
      EndFor
      FEMRing = newll; Curve Loop(FEMRing) = {FEMArcs()};
      FEMAnnulus = news; Plane Surface(FEMAnnulus) = {FEMRing,FEMCableHole~{cable}};
      FEMChargeSurfaces() += {FEMAnnulus}; FEMChargeBoundary() += {FEMArcs()}; FEMPatchSurface~{cable} = FEMAnnulus;
      FEMEarthHoles() -= {FEMCableHole~{cable}}; FEMEarthHoles() += {FEMRing};
    EndIf
  EndFor
EndIf

// The layer of the earth under the interface is a band of structured triangles, FEMBandDepth deep. Its rows stack
// heights h0 = MeshWaveEarth times powers of the ratio FEMLayerRatio from the interface down, and its columns stand on
// the nodes of the interface: each segment of the bottom of the band copies the nodes of the segment of the interface
// above it. The measurement lines are sides of its rectangles, and below it curves embedded in the earth, the patches
// and the air. The band is the layer's thickness (parameters.pro), at most half the depth of the top of the shallowest
// charge patch and the depth of the earth less one element of MeshRemoteEarth, so that the unstructured earth around
// it has room for its elements. With no layer, or a band thinner than 2 h0, FEMBandDepth is 0 and there is no band.
FEMBandDepth = 0; FEMLayerRatio = 1;
If(FEMEarthLayerActive)
  // A source or target conductor below the interface transmits through the entire
  // layer. The forward and adjoint attenuations cancel along that path,
  // so the height of the first row is the constant bulk wave size h0.
  // On a normal step of length h0 the amplitude decays by exp(-alpha h0).
  // P2 gradient interpolation gives a transfer error proportional to h^4.
  // A continued transverse wave with no outward attenuation has zero
  // attenuation budget for mesh growth in the normal direction.
  FEMNormalBudget = Max(0,FEMKappaA~{1})*MeshWaveEarth;
  For cable In {0:NumCables-1}
    If(CableY(cable)<0)
      // Until the path reaches machine precision its size stays constant.
      // Beyond that point only its excess attenuation can be spent on growth.
      FEMExcess = (2-FEMAirConductor)*FEMKappaA~{1}*(-CableY(cable)-CableRadius(cable))+Log(2^-52);
      FEMNormalBudget = Min(FEMNormalBudget,Max(0,FEMExcess));
    EndIf
  EndFor
  FEMLayerRatio = Exp(FEMNormalBudget/4);
  FEMBandDepth = Min(FEMEarthLayerThickness,DomainHalfwidth-MeshRemoteEarth);
  If(FEMPatchJoined)
    FEMBandDepth = Min(FEMBandDepth,-FEMYY(2)/2);
  Else
    For cable In {0:NumCables-1}
      If(CableY(cable)<0)
        FEMBandDepth = Min(FEMBandDepth,(-CableY(cable)-FEMPatchRadius~{cable})/2);
      EndIf
    EndFor
  EndIf
  If(FEMBandDepth < 2*MeshWaveEarth) FEMBandDepth = 0; EndIf
EndIf
If(FEMBandDepth > 0)
  // N rows of heights a r^k, k = 0 ... N-1, fill the depth b: a = b (r - 1)/(r^N - 1) <= h0, and b/N for r = 1.
  If(FEMLayerRatio == 1)
    FEMBandRows = Ceil(FEMBandDepth/MeshWaveEarth); FEMBandLast = FEMBandDepth/FEMBandRows;
  Else
    FEMBandRows = Ceil(Log(1+FEMBandDepth*(FEMLayerRatio-1)/MeshWaveEarth)/Log(FEMLayerRatio));
    FEMBandLast = FEMBandDepth*(FEMLayerRatio-1)*FEMLayerRatio^(FEMBandRows-1)/(FEMLayerRatio^FEMBandRows-1);
  EndIf
EndIf

// The grid of the exterior has a vertical at each abscissa of a measurement line: column j is at FEMGridX(2+j).
FEMInnerX() = {FEMLeft,FEMVerticalX(),FEMRight};
FEMGridX() = {FEMLeft-PmlSideThickness,FEMInnerX(),FEMRight+PmlSideThickness};
FEMGridY() = {-DomainHalfwidth-PmlBottomThickness,-DomainHalfwidth,0,DomainHalfwidth,DomainHalfwidth+PmlTopThickness};
FEMNx = #FEMGridX(); FEMNy = #FEMGridY();
For ix In {0:FEMNx-1}
  For iy In {0:FEMNy-1}
    FEMGridPoint~{ix}~{iy} = newp;
    Point(FEMGridPoint~{ix}~{iy}) = {FEMGridX(ix),FEMGridY(iy),0};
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
        FEMEdgeLast = iy == 1 ? MeshRemoteEarth : MeshRemoteAir;
        FEMWave = iy == 1 ? MeshWaveEarth : MeshWaveAir;
        FEMEdgeFine = Min(FEMEdgeLast,Min(MeshBulk,FEMWave));
        If(iy == 1 && FEMBandDepth > 0)
          // The wall of the earth in two at the depth of the band. The upper piece has the rows of the band, and
          // along the lower one the size grows from the last row to MeshRemoteEarth.
          FEMWallPoint~{ix} = newp; Point(FEMWallPoint~{ix}) = {FEMGridX(ix),-FEMBandDepth,0};
          FEMWallLower~{ix} = newl; Line(FEMWallLower~{ix}) = {FEMGridPoint~{ix}~{1},FEMWallPoint~{ix}};
          FEMWallUpper~{ix} = newl; Line(FEMWallUpper~{ix}) = {FEMWallPoint~{ix},FEMGridPoint~{ix}~{2}};
          FEMEdgeCurve = FEMWallLower~{ix}; FEMEdgeLength = DomainHalfwidth-FEMBandDepth;
          FEMEdgeFirst = FEMBandLast; FEMEdgeReverse = 1;
          Call FEMEdgeMesh;
          Transfinite Curve {FEMWallUpper~{ix}} = FEMBandRows+1 Using Progression 1/FEMLayerRatio;
          FEMV~{ix}~{iy}() = {FEMWallLower~{ix},FEMWallUpper~{ix}};
        Else
          FEMVertical~{ix}~{iy} = newl;
          Line(FEMVertical~{ix}~{iy}) = {FEMGridPoint~{ix}~{iy},FEMGridPoint~{ix}~{iy+1}};
          FEMV~{ix}~{iy}() = {FEMVertical~{ix}~{iy}};
          FEMEdgeCurve = FEMVertical~{ix}~{iy}; FEMEdgeLength = DomainHalfwidth;
          FEMEdgeFirst = FEMEdgeFine; FEMEdgeReverse = iy == 1;
          Call FEMEdgeMesh;
        EndIf
      EndIf
    EndIf
  EndFor
EndFor

// The interface has a point at each abscissa of a measurement line, between the walls of the domain: point i + 1 is
// that of column i.
FEMInterfaceX() = {FEMInnerX()}; FEMInterfacePoints() = {};
For ix In {1:FEMNx-2}
  FEMInterfacePoints() += {FEMGridPoint~{ix}~{2}};
EndFor
For column In {0:FEMColumns-1}
  FEMInterfaceIndex~{column} = column+1;
EndFor
FEMFiniteInterface() = {};
For i In {0:#FEMInterfacePoints()-2}
  FEMCurve = newl; Line(FEMCurve) = {FEMInterfacePoints(i),FEMInterfacePoints(i+1)};
  FEMFiniteInterface() += {FEMCurve};
EndFor
FEMAirOutline() = {FEMVertical~{FEMNx-2}~{2}};
For ix In {FEMNx-3:1:-1}
  FEMAirOutline() += {-FEMHorizontal~{ix}~{3}};
EndFor
FEMAirOutline() += {-FEMVertical~{1}~{2}};
FEMLoop = newll; Curve Loop(FEMLoop) = {FEMFiniteInterface(),FEMAirOutline()};
FEMAirSurface = news; Plane Surface(FEMAirSurface) = {FEMLoop,FEMAirHoles()};
FEMAirSurfaces() = {FEMAirSurface,FEMAirPockets()};

// The band: a rectangle between each two of the walls of the earth and the measurement lines, whose bottom has a
// point under each point of the interface. Then the earth below it, FEMEarthLower, with the holes of the patches;
// with no band, the whole earth.
FEMEarthOutline() = {};
For ix In {1:FEMNx-3}
  FEMEarthOutline() += {FEMHorizontal~{ix}~{1}};
EndFor
FEMLoopCurves() = {FEMEarthOutline()};
If(FEMBandDepth > 0)
  FEMBandUnder() = {FEMWallPoint~{1}};
  For k In {1:#FEMInterfacePoints()-2}
    FEMPoint = newp; Point(FEMPoint) = {FEMInterfaceX(k),-FEMBandDepth,0}; FEMBandUnder() += {FEMPoint};
  EndFor
  FEMBandUnder() += {FEMWallPoint~{FEMNx-2}};
  For column In {0:FEMColumns-1}
    FEMBandPoint~{column} = FEMBandUnder(FEMInterfaceIndex~{column});
    FEMBandSide~{column} = newl;
    Line(FEMBandSide~{column}) = {FEMBandPoint~{column},FEMInterfacePoints(FEMInterfaceIndex~{column})};
    Transfinite Curve {FEMBandSide~{column}} = FEMBandRows+1 Using Progression 1/FEMLayerRatio;
  EndFor
  FEMBandBottom() = {};
  For k In {0:#FEMInterfacePoints()-2}
    FEMCurve = newl; Line(FEMCurve) = {FEMBandUnder(k),FEMBandUnder(k+1)}; FEMBandBottom() += {FEMCurve};
    Periodic Curve {FEMCurve} = {FEMFiniteInterface(k)} Translate {0,-FEMBandDepth,0};
  EndFor
  FEMBandSurfaces() = {};
  For i In {0:FEMColumns}
    FEMLeftIndex = 0; FEMRightIndex = #FEMInterfacePoints()-1;
    If(i > 0) FEMLeftIndex = FEMInterfaceIndex~{i-1}; EndIf
    If(i < FEMColumns) FEMRightIndex = FEMInterfaceIndex~{i}; EndIf
    FEMBandLoop() = {};
    For k In {FEMLeftIndex:FEMRightIndex-1}
      FEMBandLoop() += {FEMBandBottom(k)};
    EndFor
    If(i == FEMColumns)
      FEMBandLoop() += {FEMWallUpper~{FEMNx-2}};
    Else
      FEMBandLoop() += {FEMBandSide~{i}};
    EndIf
    For k In {FEMRightIndex-1:FEMLeftIndex:-1}
      FEMBandLoop() += {-FEMFiniteInterface(k)};
    EndFor
    If(i == 0)
      FEMBandLoop() += {-FEMWallUpper~{1}};
    Else
      FEMBandLoop() += {-FEMBandSide~{i-1}};
    EndIf
    FEMLoop = newll; Curve Loop(FEMLoop) = {FEMBandLoop()};
    FEMSurface = news; Plane Surface(FEMSurface) = {FEMLoop}; FEMBandSurfaces() += {FEMSurface};
    Transfinite Surface {FEMSurface} = {FEMBandUnder(FEMLeftIndex),FEMBandUnder(FEMRightIndex),
      FEMInterfacePoints(FEMRightIndex),FEMInterfacePoints(FEMLeftIndex)} AlternateLeft;
  EndFor
  FEMLoopCurves() += {FEMWallLower~{FEMNx-2}};
  For k In {#FEMBandBottom()-1:0:-1}
    FEMLoopCurves() += {-FEMBandBottom(k)};
  EndFor
  FEMLoopCurves() += {-FEMWallLower~{1}};
  FEMEarthOutline() += {FEMWallLower~{1},FEMWallUpper~{1},FEMWallLower~{FEMNx-2},FEMWallUpper~{FEMNx-2}};
Else
  FEMLoopCurves() += {FEMVertical~{FEMNx-2}~{1}};
  For k In {#FEMFiniteInterface()-1:0:-1}
    FEMLoopCurves() += {-FEMFiniteInterface(k)};
  EndFor
  FEMLoopCurves() += {-FEMVertical~{1}~{1}};
  FEMEarthOutline() += {FEMVertical~{1}~{1},FEMVertical~{FEMNx-2}~{1}};
EndIf
FEMLoop = newll; Curve Loop(FEMLoop) = {FEMLoopCurves()};
FEMEarthLower = news; Plane Surface(FEMEarthLower) = {FEMLoop,FEMEarthHoles()};
FEMEarthSurface() = {FEMEarthLower};
If(FEMBandDepth > 0) FEMEarthSurface() += {FEMBandSurfaces()}; EndIf
FEMEarthSurfaces() = {FEMEarthSurface(),FEMEarthPockets(),FEMChargeSurfaces()};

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

// The points where the line of a column crosses the bottom of the band, the interface and the outline of a patch,
// FEMBreakY and FEMBreakTag of the column.
For column In {0:FEMColumns-1}
  FEMBreakY~{column}() = {0};
  FEMBreakTag~{column}() = {FEMInterfacePoints(FEMInterfaceIndex~{column})};
  If(FEMBandDepth > 0)
    FEMBreakY~{column}() += {-FEMBandDepth}; FEMBreakTag~{column}() += {FEMBandPoint~{column}};
  EndIf
  If(FEMPatchJoined)
    If(FEMJoinedCrosses~{column})
      FEMBreakY~{column}() += {FEMYY(0),FEMYY(2)};
      FEMBreakTag~{column}() += {FEMJoinedBottom~{column},FEMJoinedTop~{column}};
    EndIf
  Else
    For cable In {0:NumCables-1}
      If(CableY(cable) < 0)
        If(FEMPatchCrosses~{cable}~{column})
          FEMPatchHalf = Sqrt(FEMPatchRadius~{cable}^2-(FEMVerticalX(column)-CableX(cable))^2);
          FEMBreakY~{column}() += {CableY(cable)-FEMPatchHalf,CableY(cable)+FEMPatchHalf};
          FEMBreakTag~{column}() += {FEMPatchBottom~{cable}~{column},FEMPatchTop~{cable}~{column}};
        EndIf
      EndIf
    EndFor
  EndIf
EndFor

// A piece of a line from the point FEMPieceFrom to the point FEMPieceTo above it, of middle FEMPieceY, in column
// FEMColumnNow. In the band it is the side of a rectangle. Elsewhere it is a curve embedded in the air, in a charge
// patch or in the earth below the band, once: the lines of the terminals of one column share it.
// FEMMeasurementPhysical lists the curves of the lines in the air, index 0, and in the earth, index 1 (mesh.geo).
FEMMeasurementPhysical~{0}() = {}; FEMMeasurementPhysical~{1}() = {};
If(FEMBandDepth > 0)
  For column In {0:FEMColumns-1}
    FEMMeasurementPhysical~{1}() += {FEMBandSide~{column}};
  EndFor
EndIf
Macro FEMPiece
  If(FEMPieceY > -FEMBandDepth && FEMPieceY < 0)
    FEMPiece = FEMBandSide~{FEMColumnNow};
  ElseIf(Exists(FEMPieceOf~{FEMPieceFrom}))
    FEMPiece = FEMPieceOf~{FEMPieceFrom};
  Else
    FEMPiece = newl; Line(FEMPiece) = {FEMPieceFrom,FEMPieceTo}; FEMPieceOf~{FEMPieceFrom} = FEMPiece;
    FEMPieceX = FEMVerticalX(FEMColumnNow);
    If(FEMPieceY > 0)
      FEMHost = FEMAirSurface; FEMMeasurementPhysical~{0}() += {FEMPiece};
    Else
      FEMHost = FEMEarthLower; FEMMeasurementPhysical~{1}() += {FEMPiece};
      If(FEMPatchJoined)
        If(FEMPieceX > FEMXX(0) && FEMPieceX < FEMXX(1) && FEMPieceY > FEMYY(0) && FEMPieceY < FEMYY(2))
          FEMHost = FEMJoinedSurface;
        EndIf
      Else
        For cable In {0:NumCables-1}
          If(CableY(cable) < 0)
            If((FEMPieceX-CableX(cable))^2+(FEMPieceY-CableY(cable))^2 < FEMPatchRadius~{cable}^2)
              FEMHost = FEMPatchSurface~{cable};
            EndIf
          EndIf
        EndFor
      EndIf
    EndIf
    Curve{FEMPiece} In Surface{FEMHost};
  EndIf
Return

// The line of a terminal runs up the vertical through the bottom layer, then along each stretch outside the cables,
// from the point where it leaves a cable (at first the bottom of the earth) to the next point where it enters one. A
// stretch is cut at each point of FEMBreakY between its ends. FEMTargetPoints (physical.geo) has the point of the
// CAD at each point of the line. FEMTargetEarthCurves lists the curves of the line in the earth (mesh.geo).
// Inside the cables the line is a chain of curves of the cables (physical.geo): FEMTargetAlong lists those that
// it runs along from their first point, and FEMTargetAgainst those that it runs the other way. The integral
// takes the curves along the line in the physical line of the terminal and the others in the next one.
For terminal In {0:NumTerminals-1}
  FEMColumnNow = FEMColumn~{terminal};
  FEMMeasurement() = {FEMV~{2+FEMColumnNow}~{0}()};
  FEMTargetEarthCurves~{terminal}() = {};
  FEMPartY = -DomainHalfwidth; FEMPartTag = FEMGridPoint~{2+FEMColumnNow}~{1};
  For node In {0:#FEMTargetY~{terminal}()-2:2}
    FEMToY = FEMTargetY~{terminal}(node); FEMToTag = FEMTargetPoints~{terminal}(node);
    If(FEMToTag == 0 || FEMPartTag == 0)
      Error("The measurement line of terminal %g meets an outline at no point of the CAD", terminal+1);
    EndIf
    For pass In {0:#FEMBreakY~{FEMColumnNow}()}
      If(FEMPartTag != FEMToTag)
        FEMNextY = FEMToY; FEMNextTag = FEMToTag;
        For b In {0:#FEMBreakY~{FEMColumnNow}()-1}
          If(FEMBreakY~{FEMColumnNow}(b) > FEMPartY+CADGeometryTolerance && FEMBreakY~{FEMColumnNow}(b) < FEMNextY-CADGeometryTolerance)
            FEMNextY = FEMBreakY~{FEMColumnNow}(b); FEMNextTag = FEMBreakTag~{FEMColumnNow}(b);
          EndIf
        EndFor
        FEMPieceFrom = FEMPartTag; FEMPieceTo = FEMNextTag; FEMPieceY = (FEMPartY+FEMNextY)/2;
        Call FEMPiece;
        FEMMeasurement() += {FEMPiece};
        If(FEMPieceY < 0) FEMTargetEarthCurves~{terminal}() += {FEMPiece}; EndIf
        FEMPartY = FEMNextY; FEMPartTag = FEMNextTag;
      EndIf
    EndFor
    FEMPartY = FEMTargetY~{terminal}(node+1); FEMPartTag = FEMTargetPoints~{terminal}(node+1);
  EndFor
  Physical Curve(Sprintf("LCM/measurement_line/%04g",terminal+1),MEASUREMENT_LINE+2*terminal) =
    {FEMMeasurement(),FEMTargetAlong~{terminal}()};
  If(#FEMTargetAgainst~{terminal}())
    Physical Curve(Sprintf("LCM/measurement_line/%04g/against",terminal+1),MEASUREMENT_LINE+2*terminal+1) =
      {FEMTargetAgainst~{terminal}()};
  EndIf
EndFor
// The physical groups of the CAD (physical.geo). Each material lists its surfaces and its class; the surfaces of
// the conductive materials are the conductors and the others the passive media of the cables. All of them, in the
// order of the materials, are the surfaces of the cables (FEMMaterialSurfaces).
FEMMaterialSurfaces() = {}; FEMConductorSurfaces() = {}; FEMPassiveSurfaces() = {};
For material In {0:NumMaterialGroups-1}
  Physical Surface(StrCat(Sprintf("LCM/material/%04g/",material+1),FEMMaterialClass~{material}),MATERIAL+material) =
    {FEMMaterialSurfaces~{material}()};
  FEMMaterialSurfaces() += {FEMMaterialSurfaces~{material}()};
  If(MaterialIsConductor(material))
    FEMConductorSurfaces() += {FEMMaterialSurfaces~{material}()};
  Else
    FEMPassiveSurfaces() += {FEMMaterialSurfaces~{material}()};
  EndIf
EndFor
If(#FEMConductorSurfaces())
  Physical Surface("LCM/domain/conductors",METAL) = {FEMConductorSurfaces()};
EndIf
If(#FEMPassiveSurfaces())
  Physical Surface("LCM/domain/passive_cable_media",PASSIVE_CABLE) = {FEMPassiveSurfaces()};
EndIf
// Each terminal is its surfaces and the curves around them.
For terminal In {0:NumTerminals-1}
  Physical Surface(StrCat(Sprintf("LCM/terminal/%04g/",terminal+1),FEMTerminalLabel~{terminal}),TERMINAL+terminal) =
    {FEMTerminalSurfaces~{terminal}()};
  Physical Curve(Sprintf("LCM/terminal_contour/%04g",terminal+1),TERMINAL_CONTOUR+terminal) =
    {FEMTerminalContour~{terminal}()};
EndFor
// Each cable is its outline, under the identifier of its design. The outlines of the cables in contact around
// pockets of earth are one group, numbered by its first cable (FEMCableContact).
For cable In {0:NumCables-1}
  Physical Curve(StrCat(Sprintf("LCM/cable_contour/%04g/",cable+1),FEMCableLabel~{cable}),CABLE_CONTOUR+cable) =
    {FEMCableCurves~{cable}()};
EndFor
For cable In {0:NumCables-1}
  FEMContactCurves() = {}; FEMContactCables = 0;
  For other In {0:NumCables-1}
    If(FEMCableContact~{other} == cable)
      FEMContactCurves() += {FEMCableCurves~{other}()}; FEMContactCables += 1;
    EndIf
  EndFor
  If(FEMContactCables > 1)
    Physical Curve(Sprintf("LCM/contact/%04g",cable+1),CONTACT+cable) = {FEMContactCurves()};
  EndIf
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
If(#FEMChargeSurfaces() || #FEMEarthPockets())
  Physical Surface("LCM/earth/charge",CHARGE_EARTH) = {FEMChargeSurfaces(),FEMEarthPockets()};
EndIf
// The scalar reference on all direct-earth interfaces and outer walls is zero.
Physical Curve("LCM/earth/charge_reference",CHARGE_BOUNDARY) = {FEMChargeBoundary(),FEMInterfaceCurves(),FEMOuterAir(),FEMOuterEarth()};
Physical Surface("LCM/earth/direct",DIRECT_EARTH) = {FEMEarthSurface()};
