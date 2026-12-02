using Gmsh
using GetDP_jll
using LineCableModels.Commons: ComputationOptions, defaults
using LineCableModels.Engine: GmshBackend

@testset "Gmsh computation options" begin
    options = ComputationOptions(GmshBackend, FEM; mesh_size_factor = 2.0)
    expected = merge(defaults(GmshBackend, FEM), (mesh_size_factor = 2.0,))
    @test propertynames(options) == keys(expected)
    @test all(getproperty(options, key) === value for (key, value) in pairs(expected))
    @test_throws ArgumentError ComputationOptions(GmshBackend, FEM; mesh_policy = :reuse)

    native = (
        PmlSideThicknessFactor = 1.0,
        PmlTopThicknessFactor = 1.0,
        PmlBottomThicknessFactor = 1.0,
        PmlSideLayers = 16,
        PmlTopLayers = 16,
        PmlBottomLayers = 16,
        PmlSideGrading = log(20),
        PmlTopGrading = log(20),
        PmlBottomGrading = log(20),
        ExteriorMeshSizeFactor = 1.0,
        InterfaceRefinementFactor = 1.0,
        ConductorGeometryTolerance = 1e-3,
        ConductorSkinDepthElements = 6.0,
        ConductorMeshGrowth = sqrt(1.25),
        ConductorSkinDepths = 5.0,
        ConductorThicknessElements = 4,
        VolumeQuadrature = 12,
        PhysicalVolumeQuadrature = 3,
        PmlQuadrangles = 1,
        PmlQuadrature = 9,
        MumpsOrdering = 0,
        PetscPrealloc = 0,
        MumpsErrorAnalysis = 2,
        MumpsRefinementMax = 0,
        MumpsBackwardErrorTolerance = 1e-9,
        ThinLayerStrips = 1)
    @test defaults(GmshBackend, FEM).overrides == native

    options = ComputationOptions(GmshBackend, FEM; overrides = (PmlSideLayers = 48,))
    @test options.overrides === merge(native, (PmlSideLayers = 48,))
    @test ComputationOptions(GmshBackend, FEM;
        overrides = (PmlSideLayers = 48.0,)).overrides.PmlSideLayers === 48

    for (overrides, name) in (((Foo = 1,), "Foo"),
        ((PmlSideLayers = 0,), "PmlSideLayers"),
        ((ConductorMeshGrowth = 0.5,), "ConductorMeshGrowth"),
        ((ConductorSkinDepths = Inf,), "ConductorSkinDepths"),
        ((VolumeQuadrature = 5,), "VolumeQuadrature"))
        @test_throws ArgumentError ComputationOptions(GmshBackend, FEM; overrides)
        @test_throws name ComputationOptions(GmshBackend, FEM; overrides)
    end
    @test_throws "max_elements must be at least 1" ComputationOptions(GmshBackend, FEM;
        max_elements = 0)
end

# The controls of the loop of the modes are options of a formulation with modes alone, with
# the defaults of the Gmsh backend.
@testset "the options of the Gmsh backend follow the formulation" begin
    loop = (:max_evals, :rtol, :step_rtol, :max_halvings, :tm_pole)
    @test isempty(intersect(keys(defaults(GmshBackend, FEM)), loop))
    modal = typeof(FEM(; modes = :fan2009))
    @test keys(defaults(GmshBackend, modal)) ==
          (keys(defaults(GmshBackend, FEM))..., loop...)
    @test defaults(GmshBackend, modal).rtol == 1e-5
    @test defaults(GmshBackend, modal).max_halvings == 4
    @test ComputationOptions(GmshBackend, modal; trace = true).trace
    @test_throws "unknown options (:max_halvings,)" ComputationOptions(
        GmshBackend, FEM; max_halvings = 3)
end

# With the extension loaded, the generic computation builds the options and refuses a
# formulation that the Gmsh backend does not compute.
@testset "the Gmsh backend refuses the coaxial formulation" begin
    problem = Dict(REFERENCES)["two_bare_wires"]
    @test_throws ArgumentError("GmshBackend does not implement CoaxialFormulation") compute(
        GmshBackend(), problem, CoaxialFormulation())
end
