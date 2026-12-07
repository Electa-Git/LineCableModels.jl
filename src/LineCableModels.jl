"""
    LineCableModels

Compute the series impedances and shunt admittances of cables per unit length. The parts of
a cable are declared with the data model, and the cables are placed above or in the earth in
a problem. The formulas are selected by a formulation, and the computation is executed by a
backend. The finite-element backend is defined in the Gmsh extension, and the propagation of
input uncertainty in the Measurements extension. The derivatives with respect to the inputs
are defined in the ForwardDiff extension, and the enclosures of the Bessel functions on an
interval argument in the IntervalArithmetic extension.
"""
module LineCableModels

import SparseArrays

include("commons/Commons.jl")
include("materials/Materials.jl")
include("earth/Earth.jl")
include("basegeometry/BaseGeometry.jl")
include("datamodel/DataModel.jl")
include("engine/Engine.jl")

using .Commons: build, resolve, validate, compute, defaults, select, nominal, tolerance,
                AbstractFormulation,
                AbstractBackend, FormulationOptions, ComputationOptions
using .Materials: Material, material
using .Earth: EarthLayer, EquivalentEarthLayer, EarthModel, homogeneous, @layers
using .BaseGeometry: Placement, area, perimeter, centroid, support, distance, istangent
using .DataModel: AbstractShape, AbstractPrimitive, Circular, Tubular, Rectangular,
                  Offset, SectorShaped, Elliptic, Polygonal, AbstractLayoutPattern,
                  CircularPattern,
                  LinearPattern, Helix,
                  LayRatio, Pitch, LayAngle, boundary, r_in,
                  r_ex,
                  placements, overlength, pitch, PerforatedShape, ArcPolygon,
                  AbstractCablePart, Region,
                  Stack, Terminal, Repeat, Lay, Group, Enclosure, Assembly, CablePart,
                  Packing, PowerDiagram,
                  CableDesign,
                  CableSystem, CableBlueprint, make_blueprint, @design, @terminal, @at,
                  @system, @duct, @trefoil, @flat, core,
                  solid, filler, insulation, screen,
                  sheath, bedding,
                  jacket, stranded, rope, wires, tape, cores, duct, trefoil, flat
using .Engine: ε₀, μ₀, AbstractInternalImpedance,
               AbstractInsulationImpedance, AbstractInsulationAdmittance,
               AbstractSemiconAdmittance, AbstractEarthReturn, AbstractShunt,
               AbstractResistivity, AbstractEarthProperties, admittivity, domain,
               impedance!, potential!, to_buffer!, from_buffer, initialize_buffers,
               LineParametersProblem, CoaxialFormulation, FEM, LCMBackend,
               GmshBackend, backend, LineParameters, PropagationParameters, alpha, beta,
               velocity, bundle!, eliminate!, factorize!,
               transposition!,
               SommerfeldIntegral, integrate, Λ, reductions,
               @formulation, @air, @earth, @mixed
using PrecompileTools: @setup_workload, @compile_workload

export Material, material, EarthLayer, EquivalentEarthLayer, EarthModel, homogeneous,
       @layers
export Placement, AbstractShape, AbstractPrimitive, Circular, Tubular, Rectangular,
       SectorShaped, Elliptic, Polygonal, Offset
export AbstractLayoutPattern, CircularPattern, LinearPattern, Helix, LayRatio, Pitch,
       LayAngle
export area, perimeter, centroid, support, distance, boundary, r_in, r_ex, placements,
       overlength,
       pitch
export AbstractCablePart, Region, Stack, Terminal, Repeat, Lay, Group, Enclosure, Assembly,
       Packing, PowerDiagram,
       CableDesign,
       CableSystem, build, make_blueprint
export @design, @terminal, @at, @system, @duct, @trefoil, @flat, core, solid, filler,
       insulation, screen,
       sheath, bedding, jacket, stranded, rope, wires, tape, cores, duct, trefoil, flat
public Commons, Materials, Earth, DataModel, validate, resolve, PerforatedShape, ArcPolygon
public CablePart, CableBlueprint, istangent
export compute, LineParametersProblem, CoaxialFormulation, FEM, LineParameters,
       PropagationParameters, alpha, beta, velocity
export @formulation, @air, @earth, @mixed
public Engine, BaseGeometry, defaults, select, AbstractFormulation, AbstractBackend,
       FormulationOptions,
       ComputationOptions
public ε₀, μ₀, LCMBackend, GmshBackend, backend
public AbstractInternalImpedance, AbstractInsulationImpedance, AbstractInsulationAdmittance,
       AbstractSemiconAdmittance, AbstractEarthReturn, AbstractShunt, AbstractResistivity,
       AbstractEarthProperties
public admittivity, domain, impedance!, potential!, to_buffer!, from_buffer,
       initialize_buffers, bundle!, eliminate!, factorize!, transposition!,
       SommerfeldIntegral, integrate, nominal, tolerance, Λ, reductions

include("workload.jl")

end
