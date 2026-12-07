// The model data of the run and the geometry that Julia writes, then the native library. Gmsh stops at the first
// Error of the native files, as GetDP does.
General.AbortOnError = 4;
Include "../model_data.pro";
Include "parameters.pro";
Include "../physical.geo";
Include "geometry.geo";
Include "mesh.geo";
