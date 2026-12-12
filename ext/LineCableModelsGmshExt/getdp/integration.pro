// Quadrature controls of the cables and of the layers are supplied by the native model data.
Function {
  MassRule[All] = 0;
  MassRule[Region[{AIR_PML,EARTH_PML}]] = 1;
  MassRule[Region[{EARTH_EM}]] = 2;
  VolumeRule[All] = 0;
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
  // The integral along a measurement line (voltage.pro). On a straight edge the tangential component of a function
  // of the third order is a polynomial of the third order, which three points integrate exactly.
  { Name I2;
    Case {
      { Type Gauss;
        Case { { GeoElement Line; NumberOfPoints 3; } { GeoElement Line2; NumberOfPoints 3; } }
      }
    }
  }
}
