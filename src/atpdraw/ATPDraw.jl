"""
    LineCableModels.ATPDraw

Write cables for [ATPDraw](https://www.atpdraw.net), the graphical preprocessor of the program
ATP-EMTP. The function [`write`](@ref LineCableModels.ATPDraw.write) has two methods. The matrices
of a result are written in the format of the option *Matrix import* of the line and cable component
(LCC). A problem is written as a project that contains this component. Its cables are coaxial, side by
side or in one pipe, and ATPDraw computes the matrices.
"""
module ATPDraw

using DocStringExtensions: TYPEDSIGNATURES
using Printf: @printf, @sprintf
using ..Commons: AbstractFormulation, nominal
using ..BaseGeometry: centroid
using ..Materials: resistivity
using ..DataModel: CONDUCTOR, CableData, Circular, Tubular, boundary, r_ex, r_in,
                   solenoid_correction
using ..Engine: LineParameters, LineParametersProblem, admittivity, ε₀

public write

"""
$(TYPEDSIGNATURES)

Write the matrices of `line` to the file `path`, in the XML format that ATPDraw imports. The file
has one matrix of series impedances \\[Ω/m\\] and one of shunt admittances \\[S/m\\] per frequency,
with a row for each conductor of `line.terminals`. A number with an uncertainty is written as its
nominal value.

In ATPDraw, select *Internal calculation* and *Matrix import* in the dialog of the LCC component,
and enter the length of the line there. The attribute `Length="1"` of the file is the unit of
length of the matrices, one meter.

# Arguments

- `path`: path of the file, with the extension `.xml`.
- `line`: line parameters of any backend.

# Returns

- `path`.
"""
function write(path::AbstractString, line::LineParameters)
    entry(z) = @sprintf("%.16E%+.16Ei", nominal(real(z)), nominal(imag(z)))
    open(path, "w") do io
        println(io, "<ZY NumPhases=\"$(length(line.terminals))\" Length=\"1\" ",
            "ZFmt=\"R+Xi\" YFmt=\"G+Bi\">")
        for (name, matrices) in ("Z" => line.Z, "Y" => line.Y),
            (f, M) in zip(line.frequencies, eachslice(matrices; dims = 3))

            @printf(io, "  <%s Freq=\"%.16E\">\n", name, nominal(f))
            foreach(row -> println(io, "    ", join(entry.(row), ", ")), eachrow(M))
            println(io, "  </$name>")
        end
        println(io, "</ZY>")
    end
    return path
end

"""
$(TYPEDSIGNATURES)

Write the cables of `problem` to the file `path`, as an ATPDraw project with one LCC component. The
impedances and the admittances are computed by ATPDraw, with the formulas of ATP or its own.

Each conductor is a tube with a homogeneous insulation around it, from the [`CableData`](@ref) of
the system. The dielectric layers ``l`` between the outer radius ``a`` of a conductor and the inner
radius ``b`` of the next one have the relative permittivity ``\\varepsilon_r`` and the shunt
conductance ``G`` of

```math
\\hat{y} = \\ln\\frac{b}{a} \\left(\\sum_l \\frac{1}{\\hat{y}_l} \\ln\\frac{b_l}{a_l}\\right)^{-1}, \\qquad
\\varepsilon_r = \\frac{\\operatorname{Im} \\hat{y}}{2 \\pi f \\varepsilon_0}, \\qquad
G = \\frac{2 \\pi \\operatorname{Re} \\hat{y}}{\\ln (b / a)},
```

where ``\\hat{y}_l`` is the admittivity of the layer \\[S/m\\]. Their relative permeability is

```math
\\mu_r = \\frac{1}{\\ln (b / a)} \\left(\\sum_l \\mu_l \\ln\\frac{b_l}{a_l} + 2 \\pi^2 L\\right).
```

The term ``L`` is that of the axial fields of helical conductors, from the matrix of
[`solenoid_correction`](@ref LineCableModels.DataModel.solenoid_correction). For the layers between
the conductors ``i`` and ``j`` of a cable, it is ``L_{ii} - 2 L_{ij} + L_{jj}``, and the impedance
of the loop of the two conductors is that of the cable. For the layers around the outermost
conductor ``n``, it is ``L_{n-1,n} - L_{nm}``, with ``m`` the outermost conductor of another cable, and
the mutual impedance of the two outermost conductors is that of the cable. The other self and mutual
impedances of a cable with helical conductors are approximate, because the component has one
permeability per insulation.

The phases of the component are the cores of the cables, then their sheaths, their armours and the
pipe. ATP takes the cable with the most conductors first. The nodes of the conductor index `k` in the
`connections` of the system have the names `CkSND` and `CkRCV`. Conductors with one index have
nodes of one name, which ATP connects. Ground a conductor at its nodes in ATPDraw. The component is
written as a π circuit, and another model is selected in its dialog.

# Cables in a pipe

One cable of the system can contain others, with one conductor around them, such as a pipe or the
armour of a three-core cable. It is written as an *enclosing pipe*.

- The dielectrics in the pipe have one relative permittivity, the one above with ``a`` the largest
  outer radius of the cables in it. It is exact where these dielectrics have equal permittivity. Their
  conductance is left out.
- The axial field of a helical pipe or armour is left out.

# Arguments

- `path`: path of the file, with the extension `.xml`.
- `problem`: cable system, earth, temperature and frequencies. Each number is written at its
  nominal value.
- `formulation`: formulation with the relations of the materials and of the earth. The
  resistivities are written at the temperature of the problem. The earth is its equivalent at
  `frequency`, of which ATPDraw takes the resistivity.

# Keywords

- `line_length`: length of the line \\[m\\].
- `frequency`: frequency of the π circuit and of the relations of the materials \\[Hz\\]. Default: the
  first frequency of `problem`.

# Returns

- `path`.

# Errors

- Throws `ArgumentError` for a conductor or a layer that is not round and for a cable of more than
  three concentric conductors.
- Throws `ArgumentError` for cables in a common covering without metal, for a pipe beside other cables
  and for a pipe of more than one conductor. In each case, write the matrices of the result instead.

# Notes

- A system with cables in the air and in the earth requires *Internal calculation*, of
  ATPDraw 7.6 or later.
"""
function write(path::AbstractString, problem::LineParametersProblem,
        formulation::AbstractFormulation; line_length::Real,
        frequency::Real = first(problem.frequencies))
    (; system, earth, temperature) = map(nominal, problem)
    f = oftype(temperature, nominal(frequency))
    data = CableData(system)
    enclosed = length(data.members) == 1 && !isempty(only(data.members).members)
    # The component describes the cables of the system, or those in its one pipe.
    bundle = enclosed ? only(data.members) : data
    cables = bundle.members
    own = conductors(bundle, [0], formulation, f, temperature)
    all(cable -> isempty(cable.members) && length(cable) <= 3, cables) &&
    length(own) == enclosed &&
    all(region -> boundary(region.shape) isa Circular,
        [bundle.regions; mapreduce(cable -> cable.regions, vcat, cables)]) ||
        throw(ArgumentError(
            "the LCC component of ATPDraw describes cables of at most three round concentric " *
            "conductors, side by side or in one pipe, and the system $(system.id) has other " *
            "cables. Write the matrices of its result: " *
            "ATPDraw.write(path, compute(problem, formulation))"))

    # ATP takes the cable with the most conductors first, and numbers the cores, the sheaths, the
    # armours and the pipe in this order. `rows` are the rows of the system.
    order = sortperm(cables; by = length, rev = true)
    before = cumsum(length.(cables)) .- length.(cables)
    rows = [before[k] + level for level in 1:3 for k in order if level <= length(cables[k])]
    enclosed && push!(rows, length(data))
    # A position is positive in the medium of `InAirGrnd`, 1 for the air and -1 for the earth.
    medium = any(cable -> imag(centroid(cable)) < 0, data.members) ? -1 : 1
    soil = last(formulation.equivalent_earth(earth, formulation.earth_properties, f))
    L = axial(bundle)
    # In a pipe, the place of a cable is its distance from the center and its angle in degrees.
    place(at) = enclosed ?
                (
        PosX = abs(at - centroid(bundle)), PosY = rad2deg(angle(at - centroid(bundle)))) :
                (PosX = real(at), PosY = medium * imag(at))

    open(path, "w") do io
        println(io, "<?xml version=\"1.0\"?>")
        element(io, "project"; Application = "ATPDraw", Version = 7, VersionXML = 1) do
            element(io, "header"; Timestep = 1.0e-6, Tmax = 0.1, XOPT = 0, COPT = 0,
                TopLeftX = 200, TopLeftY = 0)
            element(io, "objects") do
                element(io, "comp"; Name = "LCC") do
                    element(io, "comp_content"; PosX = 280, PosY = 360,
                        NumPhases = length(rows), Icon = "default", SinglePhaseIcon = true) do
                        for (side, suffix, x) in (("IN", "SND", -20), ("OUT", "RCV", 20)),
                            (k, row) in enumerate(rows)

                            (; connection) = system.terminals[row]
                            element(io, "node"; Name = "$side$k",
                                Value = "C$connection$suffix", UserNamed = true, Kind = k,
                                PosX = x, PosY = 10k - 20)
                        end
                        element(io, "data"; Name = "Length", Value = nominal(line_length))
                        element(io, "data"; Name = "Freq", Value = f)
                        element(io, "data"; Name = "Grnd resis", Value = soil.ρ)
                    end
                    element(io, "LCC"; NumPhases = length(rows),
                        LineCablePipe = enclosed ? 3 : 2, ModelType = 1) do
                        element(
                            io, "cable_header"; InAirGrnd = medium, CableConstant = false,
                            MatrixOutput = true, ExtraCG = true) do
                            for k in order
                                element(io, "cable"; NumCond = length(cables[k]),
                                    Rout = r_ex(last(cables[k].tubes).shape),
                                    place(centroid(cables[k]))...) do
                                    for conductor in conductors(
                                        cables[k], L[k], formulation, f, temperature)
                                        element(io, "conductor"; conductor...)
                                    end
                                end
                            end
                        end
                        for (; Rin, Rout, rho, muC, epsI) in own
                            element(io, "pipe"; Infinite = false, RP1 = Rin, RP2 = Rout,
                                RP3 = r_ex(last(bundle.tubes).shape), rho, mu = muC,
                                eps1 = filler(bundle, formulation, f, temperature).epsI,
                                eps2 = epsI)
                        end
                    end
                end
            end
            element(io, "variables"; NumSim = 1, IOPCVP = 0)
        end
    end
    return path
end

# The conductors of a cable from the inside out, without those of its members, each with its
# insulation. `L` has the term of the axial field of each.
function conductors(cable::CableData, L::AbstractVector, formulation, f, θ)
    (; tubes) = cable
    metal = findall(tube -> tube.material isa CONDUCTOR, tubes)
    stops = [metal[2:end] .- 1; lastindex(tubes)]
    return [(; Rin = r_in(tubes[l].shape), Rout = r_ex(tubes[l].shape),
                rho = resistivity(formulation.resistivity, tubes[l].material.electric, θ),
                muC = tubes[l].material.electric.μᵣ,
                insulation(tubes[(l + 1):stop], term, formulation, f, θ)...)
            for (l, stop, term) in zip(metal, stops, L)]
end

# The homogeneous insulation with the admittance and the inductance of the concentric `layers`.
function insulation(layers::AbstractVector, L::Real, formulation, f, θ)
    isempty(layers) && return (muI = 1, epsI = 1, Cext = 0, Gext = 0)
    w = [log(r_ex(layer.shape) / r_in(layer.shape)) for layer in layers]
    μ = [layer.material.electric.μᵣ for layer in layers]
    ŷ = sum(w) /
        sum(w ./ [admittivity(formulation, layer.material, f, θ) for layer in layers])
    # ATPDraw adds `Cext` and `Gext` to the admittance that it computes from `epsI`.
    return (muI = (sum(w .* μ) + 2π^2 * L) / sum(w), epsI = imag(ŷ) / (2π * f * ε₀),
        Cext = 0, Gext = 2π * real(ŷ) / sum(w))
end

# The insulation between the cables in a pipe and the pipe. Its inner radius is the largest outer
# radius of the cables.
function filler(pipe::CableData, formulation, f, θ)
    (; tubes, members) = pipe
    (; shape, material) = first(tubes)
    a = maximum(cable -> r_ex(last(cable.tubes).shape), members)
    wall = findfirst(tube -> tube.material isa CONDUCTOR, tubes)
    return insulation(
        [(; shape = Tubular(a, r_ex(shape), shape.at), material);
         tubes[2:(wall - 1)]],
        0, formulation, f, θ)
end

# The term of the axial field in the insulation of each conductor, cable by cable. The loop of two
# conductors of a cable and the mutual impedance of the two outermost ones are exact. The field that
# the cables of a pipe have in common, from the lay of the cables, is subtracted.
function axial(data::CableData)
    L = solenoid_correction(data)
    counts = length.(data.members)
    outermost = cumsum(counts)
    return map(outermost, counts) do n, count
        between = [L[i, i] - 2L[i, i + 1] + L[i + 1, i + 1]
                   for i in (n - count + 1):(n - 1)]
        m = findfirst(!=(n), outermost)
        common = m === nothing ? zero(eltype(L)) : L[n, outermost[m]]
        return [between; L[max(n - 1, n - count + 1), n] - common]
    end
end

# Print an XML element with its attributes, and between its tags what `content` prints.
function element(content, io::IO, name::AbstractString; attributes...)
    println(io, "<", name, attribute.(keys(attributes), values(values(attributes)))..., ">")
    content()
    println(io, "</", name, ">")
end
function element(io::IO, name::AbstractString; attributes...)
    println(
        io, "<", name, attribute.(keys(attributes), values(values(attributes)))..., "/>")
end
attribute(name::Symbol, value) = " $name=\"$value\""
attribute(name::Symbol, value::AbstractFloat) = " $name=\"$(Float64(value))\""

end
