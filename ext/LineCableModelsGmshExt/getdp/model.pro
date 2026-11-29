// Immutable inputs for one frequency and its requested terminal excitations.
If(!Exists(ModelDataPath))
  Error("Pass the immutable input path with -setstring ModelDataPath");
EndIf
Include ModelDataPath;
Include "parameters.pro";
If(#ReceiverInAir() != NumTerminals)
  Error("Provide one voltage reference convention per terminal");
EndIf
UnitSource = 1.0;
Include "jacobian.pro";
Include "integration.pro";
Include "solver.pro";
Include "helmholtz.pro";
