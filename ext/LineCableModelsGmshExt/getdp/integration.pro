// Quadrature controls of the cables and of the layers are supplied by the native model data.
Function {
  MassRule[All] = 0;
  MassRule[Region[{AIR_PML,EARTH_PML}]] = 1;
  MassRule[Region[{EARTH_EM}]] = 2;
  VolumeRule[All] = 0;
  VolumeRule[Region[{RECEIVER_PML}]] = 1;
  VolumeRule[Region[{RECEIVER_WAVE}]] = 2;
  VolumeRule[Region[{AIR_PML, EARTH_PML}]] = 1;
  VolumeRule[Region[{AIR_EM, EARTH_EM}]] = 2;
}
Integration {
  { Name I1; Criterion VolumeRule[];
    Case {
      { Type Gauss;
        Case {
          { GeoElement Point; NumberOfPoints 1; }
          { GeoElement Line; NumberOfPoints 4; } { GeoElement Line2; NumberOfPoints 4; }
          { GeoElement Triangle; NumberOfPoints PhysicalVolumeQuadrature; }
          { GeoElement Quadrangle; NumberOfPoints 9; }
          { GeoElement Triangle2; NumberOfPoints PhysicalVolumeQuadrature; }
          { GeoElement Quadrangle2; NumberOfPoints 9; }
        }
      }
      If(PmlQuadrangles)
        { Type GaussLegendre;
          Case { { GeoElement Quadrangle; NumberOfPoints PmlQuadrature; } { GeoElement Quadrangle2; NumberOfPoints PmlQuadrature; } }
        }
      Else
        { Type Gauss;
          Case { { GeoElement Triangle; NumberOfPoints VolumeQuadrature; } { GeoElement Triangle2; NumberOfPoints VolumeQuadrature; } }
        }
      EndIf
      // Quadratic-field products and cubic gradient products have degree four.
      { Type Gauss;
        Case { { GeoElement Triangle; NumberOfPoints VolumeQuadrature; } { GeoElement Triangle2; NumberOfPoints VolumeQuadrature; } { GeoElement Quadrangle; NumberOfPoints 9; } }
      }
    }
  }
  { Name CubicMass; Criterion MassRule[];
    Case {
      { Type Gauss;
        Case {
          { GeoElement Point; NumberOfPoints 1; }
          { GeoElement Line; NumberOfPoints 4; } { GeoElement Line2; NumberOfPoints 4; }
          { GeoElement Triangle; NumberOfPoints PhysicalVolumeQuadrature; }
          { GeoElement Quadrangle; NumberOfPoints 9; }
          { GeoElement Triangle2; NumberOfPoints PhysicalVolumeQuadrature; }
          { GeoElement Quadrangle2; NumberOfPoints 9; }
        }
      }
      If(PmlQuadrangles)
        { Type GaussLegendre;
          Case { { GeoElement Quadrangle; NumberOfPoints PmlQuadrature; } { GeoElement Quadrangle2; NumberOfPoints PmlQuadrature; } }
        }
      Else
        { Type Gauss;
          Case { { GeoElement Triangle; NumberOfPoints VolumeQuadrature; } { GeoElement Triangle2; NumberOfPoints VolumeQuadrature; } }
        }
      EndIf
      // The air and the earth carry second-order functions: the cubic axial mass has degree six on enriched earth triangles.
      { Type Gauss;
        Case { { GeoElement Triangle; NumberOfPoints VolumeQuadrature; } { GeoElement Triangle2; NumberOfPoints VolumeQuadrature; } { GeoElement Quadrangle; NumberOfPoints 9; } }
      }
    }
  }
  // The integral of the field along a measurement line (voltage.pro).
  { Name I2;
    Case {
      { Type Gauss;
        Case { { GeoElement Line; NumberOfPoints 4; } { GeoElement Line2; NumberOfPoints 4; } }
      }
    }
  }
  // The trace of the circulation field on a measurement line (voltage.pro). An element of the line crosses edges of
  // the two-dimensional mesh, where the tangential field along the line jumps, and the rule has no point on them. On the
  // mesh of the three cores in a steel pipe at 10 MHz, the admittances changed by 1.377, 0.203 and 0.326 of the
  // references' bound between 4 and 8, 8 and 16, and 16 and 32 points. Sixteen is the first of these rules whose
  // two neighbours differ from it by less than the bound.
  { Name TracedLine;
    Case {
      { Type GaussLegendre;
        Case { { GeoElement Line; NumberOfPoints 16; } { GeoElement Line2; NumberOfPoints 16; } }
      }
    }
  }
}
