"""
    LineCableModels

Compute the series impedances and shunt admittances of cables per unit length. The parts of
a cable are declared with the data model, and the cables are placed above or in the earth in
a problem. The formulas are selected by a formulation, and the computation is executed by a
backend. A study over several values of the inputs is declared in a block of
[`@parametric`](@ref). The finite-element backend is defined in the Gmsh extension, and the propagation of
input uncertainty in the Measurements extension. The derivatives with respect to the inputs
are defined in the ForwardDiff extension, and the enclosures of the Bessel functions on an
interval argument in the IntervalArithmetic extension.
"""
module LineCableModels

import SparseArrays

include("commons/Commons.jl")
include("parametricinputs/ParametricInputs.jl")
include("materials/Materials.jl")
include("earth/Earth.jl")
include("basegeometry/BaseGeometry.jl")
include("datamodel/DataModel.jl")
include("engine/Engine.jl")
include("atpdraw/ATPDraw.jl")

using .Commons: build, resolve, validate, compute, defaults, select, nominal, tolerance,
                AbstractFormulation,
                AbstractBackend, FormulationOptions, ComputationOptions
using .ParametricInputs: limits, percent, Combinatorial, MonteCarlo, LinearError, Grid,
                         Gridspace, ParametricBuilder, point, points
using .Materials: Material, Electric, Thermal, resistivity, permittivity,
                  permeability, reference_temperature, temperature_coefficient,
                  loss_tangent, heat_capacity, emissivity, absorptivity, viscosity,
                  expansion
using .Earth: EarthLayer, EarthModel, homogeneous, @layers
using .BaseGeometry: Placement, area, perimeter, centroid, support, distance, far, istangent
using .DataModel: AbstractShape, AbstractPrimitive, Circular, Tubular, Rectangular,
                  SectorShaped, Elliptic, Polygonal, AbstractLayoutPattern,
                  CircularPattern, LinearPattern, LayRatio, Pitch, LayAngle, boundary, r_in,
                  r_ex, placements, overlength, pitch, offset, helical, pack,
                  PerforatedShape, ArcPolygon, PackedShape, AbstractCablePart, Solid,
                  Group, Stranded, Enclosure, Terminal, PowerDiagram, CableDesign,
                  CableSystem, CableData, regions, terminals,
                  @design, @terminal, @at, @system, @duct, @trefoil, @flat, solid, shell,
                  core, filler, insulation, screen, sheath, bedding, jacket, stranded,
                  rope, wires, tape, cores, duct, trefoil, flat
using .Engine: ε₀, μ₀, AbstractFormula, admittivity, domain,
               impedance!, potential!, evaluate!, initialize_buffers,
               LineParametersProblem, CoaxialFormulation, FEM, LCMBackend,
               GmshBackend, backend, meshreport, LineParameters, PropagationParameters,
               alpha, beta,
               velocity, BundleReduction, KronReduction, factorize!,
               SommerfeldIntegral, integrate, Λ,
               ParametricResults, draws, sobol,
               @parametric, @formulation, @air, @earth, @mixed
using .ATPDraw: ATPDraw
using .Engine.LineModels: Section, bothends, singlepoint, crossbonded, transposed, PiModel,
                          ExactPi, NominalPi, fortescue, impedance, admittance, resistance,
                          reactance, conductance, susceptance
using PrecompileTools: @setup_workload, @compile_workload

export Material, EarthLayer, EarthModel, homogeneous,
       @layers
export resistivity, permittivity, permeability, reference_temperature,
       temperature_coefficient, loss_tangent, heat_capacity, emissivity, absorptivity,
       viscosity, expansion
export Placement, AbstractShape, AbstractPrimitive, Circular, Tubular, Rectangular,
       SectorShaped, Elliptic, Polygonal
export AbstractLayoutPattern, CircularPattern, LinearPattern, LayRatio, Pitch, LayAngle
export area, perimeter, centroid, support, distance, far, boundary, r_in, r_ex, placements,
       overlength, pitch, offset, helical, pack
export AbstractCablePart, Solid, Group, Stranded, Enclosure, Terminal, PowerDiagram,
       CableDesign, CableSystem, CableData, regions, terminals, build
export @design, @terminal, @at, @system, @duct, @trefoil, @flat
export solid, shell, core, filler, insulation, screen, sheath, bedding, jacket, stranded,
       rope, wires, tape, cores, duct, trefoil, flat
public Commons, Materials, Earth, DataModel, validate, resolve, Electric, Thermal,
       PerforatedShape, ArcPolygon, PackedShape
public istangent
export compute, LineParametersProblem, CoaxialFormulation, FEM, LineParameters,
       PropagationParameters, alpha, beta, velocity
export Section, bothends, singlepoint, crossbonded, transposed, ExactPi, NominalPi,
       fortescue,
       impedance, admittance, resistance, reactance, conductance, susceptance
export @formulation, @air, @earth, @mixed
export ATPDraw
export @parametric, limits, percent, Combinatorial, MonteCarlo, LinearError, draws, sobol
public ParametricInputs, Grid, Gridspace, ParametricBuilder, ParametricResults, point,
       points
public Engine, BaseGeometry, defaults, select, AbstractFormulation, AbstractBackend,
       FormulationOptions,
       ComputationOptions
public ε₀, μ₀, LCMBackend, GmshBackend, backend, meshreport, PiModel
public AbstractFormula
public admittivity, domain, impedance!, potential!, evaluate!,
       initialize_buffers, BundleReduction, KronReduction, factorize!,
       SommerfeldIntegral, integrate, nominal, tolerance, Λ

include("map.jl")
include("workload.jl")

end
