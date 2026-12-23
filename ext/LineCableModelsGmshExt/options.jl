"Native expert controls, each with its default and allowed range."
const OVERRIDES = (
    PmlSideThicknessFactor = (default = 1.0, range = OpenInterval(0.0, Inf)),
    PmlTopThicknessFactor = (default = 1.0, range = OpenInterval(0.0, Inf)),
    PmlBottomThicknessFactor = (default = 1.0, range = OpenInterval(0.0, Inf)),
    PmlSideLayers = (default = 16, range = 1:(typemax(Cint) - 1)),
    PmlTopLayers = (default = 16, range = 1:(typemax(Cint) - 1)),
    PmlBottomLayers = (default = 16, range = 1:(typemax(Cint) - 1)),
    InterfaceRefinementFactor = (default = 1.0, range = Interval{:closed, :open}(1.0, Inf)),
    ConductorGeometryTolerance = (default = 1e-3, range = OpenInterval(0.0, Inf)),
    ConductorSkinDepthElements = (default = 6.0, range = OpenInterval(0.0, Inf)),
    ConductorMeshGrowth = (
        default = sqrt(1.25), range = Interval{:closed, :open}(1.0, Inf)),
    ConductorSkinDepths = (default = 5.0, range = OpenInterval(0.0, Inf)),
    ConductorThicknessElements = (default = 4, range = 1:typemax(Cint)),
    VolumeQuadrature = (default = 12, range = (4, 7, 12, 13)),
    PhysicalVolumeQuadrature = (default = 3, range = (3, 4, 7, 12, 13)),
    PmlQuadrangles = (default = 1, range = (0, 1)),
    PmlQuadrature = (default = 9, range = (4, 9, 16)),
    # METIS (5) and the automatic choice (7) end GetDP_jll 3.5.2 with signal 11.
    MumpsOrdering = (default = 0, range = (-1, 0, 2, 3, 4, 6)),
    # Entries reserved per matrix row. Below a row's count, PETSc reallocates during the assembly.
    PetscPrealloc = (default = 0, range = 0:typemax(Cint)),
    MumpsErrorAnalysis = (default = 2, range = (0, 1, 2)),
    MumpsRefinementMax = (default = 0, range = 0:typemax(Cint)),
    MumpsBackwardErrorTolerance = (
        default = 1e-9, range = OpenInterval(0.0, Inf)),
    ThinLayerStrips = (default = 1, range = (0, 1)))

"""
$(TYPEDSIGNATURES)

Return the segments per turn whose inscribed polygon bounds the relative error
of a circle's area by `τ` \\[dimensionless\\]:

``n=12⋅2^{max(0,⌈log₂(√(2π²/(3τ))/12)⌉)}``.

The count is an `Int`.
"""
function segments(τ::Real)
    return 12 * 2^max(0, ceil(Int, log2(sqrt(2π^2 / (3τ)) / 12)))
end
