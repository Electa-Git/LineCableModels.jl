"""
$(TYPEDEF)

Select the formulas for a coaxial line-parameters computation, with the matrix reductions as
options. One block at each frequency is shared by equal earth formulas.

$(TYPEDFIELDS)
"""
# The slot `modes` is the first parameter, so that `CoaxialFormulation{<:Modes.Formula}` keeps
# the bounds of the others.
struct CoaxialFormulation{
    M <: Union{Tuple{}, Modes.Formula},
    I <: InternalImpedance.Formula,
    D <: InsulationImpedance.Formula,
    K <: InsulationAdmittance.Formula,
    S <: SemiconAdmittance.Formula,
    Z <: NamedTuple{(:air, :earth, :mixed), <:Tuple{Vararg{EarthReturn.Formula}}},
    Y <: NamedTuple{(:air, :earth, :mixed), <:Tuple{Vararg{EarthReturn.Formula}}},
    U <: Shunt.Formula,
    R <: Resistivity.Formula,
    P <: EarthProperties.Formula,
    E <: EarthProperties.Formula,
    L <: Tuple{Vararg{AbstractFormulation}},
    O <: FormulationOptions
} <: AbstractFormulation
    "Formula for the surface impedances of each equivalent conductor."
    internal_impedance::I
    "Formula for the magnetic series-impedance term across each dielectric interval."
    insulation_impedance::D
    "Admittivity law for insulator layers."
    insulation_admittance::K
    "Admittivity law for semicon layers."
    semicon_admittance::S
    """
    Earth-return impedance formulas `(air, earth, mixed)` of the pairs in the air, in the
    earth and across the interface.
    """
    earth_impedance::Z
    """
    Earth-return potential-coefficient formulas `(air, earth, mixed)` of the pairs in the
    air, in the earth and across the interface.
    """
    earth_admittance::Y
    "Formula for potential coefficients inside each cable."
    shunt::U
    "Temperature law for conductor resistivity."
    resistivity::R
    "Frequency law for the properties of each earth layer."
    earth_properties::P
    "Model of the equivalent earth of the layers below the air."
    equivalent_earth::E
    "Formula that continues the modes from one frequency to the next, or none, `()`."
    modes::M
    "Distinct formulas of the slots, computed once at construction."
    formulas::L
    "Options: the reductions."
    options::O
    function CoaxialFormulation(
            internal_impedance::I, insulation_impedance::D, insulation_admittance::K,
            semicon_admittance::S, earth_impedance::Z, earth_admittance::Y, shunt::U,
            resistivity::R, earth_properties::P, equivalent_earth::E, modes::M,
            options::O) where {
            I <: InternalImpedance.Formula,
            D <: InsulationImpedance.Formula,
            K <: InsulationAdmittance.Formula,
            S <: SemiconAdmittance.Formula,
            Z <: NamedTuple{(:air, :earth, :mixed), <:Tuple{Vararg{EarthReturn.Formula}}},
            Y <: NamedTuple{(:air, :earth, :mixed), <:Tuple{Vararg{EarthReturn.Formula}}},
            U <: Shunt.Formula,
            R <: Resistivity.Formula,
            P <: EarthProperties.Formula,
            E <: EarthProperties.Formula,
            M <: Union{Tuple{}, Modes.Formula},
            O <: FormulationOptions{CoaxialFormulation}
    }
        map(formula -> validate(formula, impedance!), earth_impedance)
        map(formula -> validate(formula, potential!), earth_admittance)
        validate(internal_impedance, insulation_impedance)
        validate((Tuple(earth_impedance)..., Tuple(earth_admittance)...), CoaxialFormulation)
        validate(earth_properties, EarthLayer)
        validate(equivalent_earth, EarthModel)
        # The distinct formulas of the slots, without none, `()`.
        formulas = foldl(
            (found,
                formula) -> formula === () || any(f -> f == formula, found) ? found :
                            (found..., formula),
            (internal_impedance, insulation_impedance,
                insulation_admittance, semicon_admittance,
                Tuple(earth_impedance)..., Tuple(earth_admittance)..., shunt, resistivity,
                earth_properties, equivalent_earth, modes);
            init = ())
        return new{M, I, D, K, S, Z, Y, U, R, P, E, typeof(formulas), O}(
            internal_impedance, insulation_impedance, insulation_admittance, semicon_admittance,
            earth_impedance, earth_admittance, shunt, resistivity, earth_properties,
            equivalent_earth, modes, formulas, options)
    end
end

function defaults(::Type{CoaxialFormulation})
    return (bundle = true, kron = true, transposition = false)
end

"""
$(TYPEDSIGNATURES)

Build a coaxial formulation. Each formula keyword accepts `:id`,
`:id => (key = value, ...)`, a formula of its family, or `:default`, the default of its slot.
Other keywords set the formulation options. Earth slots with the same identifier must hold
equal formulas.

# Keywords

- `internal_impedance`: conductor surface-impedance formula. Default: `:schelkunoff1934`.
- `insulation_impedance`: magnetic dielectric-interval formula. Default: `:ametani1980`.
- `insulation_admittance`: admittivity law for insulator layers. Default: `:lossless`.
- `semicon_admittance`: admittivity law for semicon layers. Default: `:lossless`.
- `earth_impedance`: earth-return impedance formula, or a record `(air, earth, mixed)` of them.
  A key left out has the default formula. Default: `:martins2026`.
- `earth_admittance`: earth-return potential-coefficient formula, or a record
  `(air, earth, mixed)` of them. A key left out has the default formula. Default:
  `:martins2026`.
- `shunt`: formula for potential coefficients inside cables. Default: `:series`.
- `resistivity`: conductor resistivity law. Default: `:linear`.
- `earth_properties`: frequency law of each earth layer. Default: `:constant`.
- `equivalent_earth`: model of the equivalent earth of the layers below the air. Default:
  `:bottommost`.
- `modes`: formula by which the modes are continued from one frequency to the next, a
  formula of [`Modes`](@ref). Default: none, `()`.
- `bundle`: merge conductors with the same positive connection index. Default: `true`.
- `kron`: remove conductors with connection index zero by a [`KronReduction`](@ref).
  Default: `true`.
- `transposition`: apply ideal cyclic transposition. Default: `false`.

An earth-return formula that depends on the longitudinal wavenumber has the prescribed
wavenumber as its option `Γ`. The option is one value \\[1/m\\], or a medium as an
[`EarthLayer`](@ref), whose propagation constant at each frequency is the wavenumber. The
earth formulas of one formulation have the same prescribed wavenumber. Where none is
prescribed, `Γ = 0` is used.

# Returns

- A [`CoaxialFormulation`](@ref) with typed formula slots and options.

# Notes

A formula evaluated at a harmonic order has the option `order`, default 0, the highest order
of the field around each member of an interior. The option is defined for the
internal-impedance formula `:schelkunoff1934` and for the insulation-impedance and shunt
formulas. The impedances are computed at the order of the internal-impedance and the
insulation-impedance formulas, which must be equal. The potential coefficients are computed
at the order of the shunt formula. At order 0 the field is uniform around each conductor,
and the proximity effect between the members and between each member and its bore is
neglected.

The orders apply to the interior of a bore alone. Between separate cables, each cable is
represented in the earth formulas by a current on its axis, and their proximity effect is
neglected at every order.

# Errors

- Throws `ArgumentError` for an unknown formula identifier or option, or invalid integration
  controls.
- Throws `ArgumentError` for different formulas of one identifier in the earth slots.
- Throws `DomainError` for an earth formula that is not defined for the quantity of its
  slot.
- Throws `DomainError` for a model of the equivalent earth in `earth_properties`, or a law in
  `equivalent_earth`.
- Throws `DomainError` when the option `Γ` of an earth formula is nonfinite.
- Throws `ArgumentError` when the options `Γ` of two earth formulas differ.
- Throws `ArgumentError` when the internal-impedance and the insulation-impedance formulas
  have different orders.
- Throws `DomainError` when the option `order` of a formula is negative.
"""
function CoaxialFormulation(;
        internal_impedance = :default, insulation_impedance = :default,
        insulation_admittance = :default, semicon_admittance = :default,
        earth_impedance = :default, earth_admittance = :default, shunt = :default,
        resistivity = :default, earth_properties = :default, equivalent_earth = :default,
        modes = (), kw...)
    return CoaxialFormulation(
        select(CoaxialFormulation, Val(:internal_impedance), internal_impedance),
        select(CoaxialFormulation, Val(:insulation_impedance), insulation_impedance),
        select(CoaxialFormulation, Val(:insulation_admittance), insulation_admittance),
        select(CoaxialFormulation, Val(:semicon_admittance), semicon_admittance),
        select(CoaxialFormulation, Val(:earth_impedance), earth_impedance),
        select(CoaxialFormulation, Val(:earth_admittance), earth_admittance),
        select(CoaxialFormulation, Val(:shunt), shunt),
        select(CoaxialFormulation, Val(:resistivity), resistivity),
        select(CoaxialFormulation, Val(:earth_properties), earth_properties),
        select(CoaxialFormulation, Val(:equivalent_earth), equivalent_earth),
        select(CoaxialFormulation, Val(:modes), modes),
        FormulationOptions(CoaxialFormulation; kw...))
end

"""
$(TYPEDSIGNATURES)

Check that earth slots with one identifier share one formula. Its impedance and
potential coefficients depend on the same circumference currents.

# Arguments

- `earth`: pair of earth-return formulas with the same identifier.
- `CoaxialFormulation`: formulation type of the slots.

# Returns

- `earth`, unchanged.

# Errors

- Throws `ArgumentError` when the two formulas differ.
"""
function validate(earth::Tuple{EarthReturn.Formula{ID}, EarthReturn.Formula{ID}},
        ::Type{CoaxialFormulation}) where {ID}
    first(earth) == last(earth) || throw(ArgumentError(
        "the earth slots hold two different :$ID formulas; a formula that gives Z and P " *
        "together is one formula in both slots"))
    return earth
end

# Formulas of two identifiers give each the quantity of its own slot. Where both read the
# longitudinal wavenumber, they prescribe the same one: a computation has one point. A formula
# reads it where it declares the option `Γ`.
function validate(earth::Tuple{EarthReturn.Formula{A}, EarthReturn.Formula{B}},
        ::Type{CoaxialFormulation}) where {A, B}
    all(id -> haskey(defaults(EarthReturn.Formula{id}), :Γ), (A, B)) &&
        Γx(first(earth)) != Γx(last(earth)) &&
        throw(ArgumentError(
            "the earth formulas :$A and :$B prescribe different Γ; the earth formulas of one " *
            "formulation prescribe the same longitudinal wavenumber"))
    return earth
end

# The formulas of the earth slots with one identifier must be equal.
function validate(formulas::NTuple{6, EarthReturn.Formula}, ::Type{CoaxialFormulation})
    for a in formulas, b in formulas

        validate((a, b), CoaxialFormulation)
    end
    return formulas
end

"""
$(TYPEDEF)

Select the material laws for a finite-element line-parameters computation, with the
longitudinal wavenumber `Γ` \\[1/m\\] and matrix reductions as options. The field solver is
defined in the Gmsh extension. With a formula in the slot `modes`, the line is computed in
its modes.

$(TYPEDFIELDS)
"""
struct FEM{
    M <: Union{Tuple{}, Modes.Formula},
    K <: InsulationAdmittance.Formula,
    S <: SemiconAdmittance.Formula,
    R <: Resistivity.Formula,
    P <: EarthProperties.Formula,
    E <: EarthProperties.Formula,
    L <: Tuple{Vararg{AbstractFormulation}},
    O <: FormulationOptions
} <: AbstractFormulation
    "Admittivity law for insulator layers."
    insulation_admittance::K
    "Admittivity law for semicon layers."
    semicon_admittance::S
    "Temperature law for conductor resistivity."
    resistivity::R
    "Frequency law for the properties of each earth layer."
    earth_properties::P
    "Model of the equivalent earth of the layers below the air."
    equivalent_earth::E
    "Formula that continues the modes from one frequency to the next, or none, `()`."
    modes::M
    "Formulas of the slots, which a computation validates against its problem."
    formulas::L
    "Options: the longitudinal wavenumber `Γ` \\[1/m\\] and the reductions."
    options::O
    function FEM(insulation_admittance::K, semicon_admittance::S, resistivity::R,
            earth_properties::P, equivalent_earth::E, modes::M,
            options::O) where {
            K <: InsulationAdmittance.Formula,
            S <: SemiconAdmittance.Formula,
            R <: Resistivity.Formula,
            P <: EarthProperties.Formula,
            E <: EarthProperties.Formula,
            M <: Union{Tuple{}, Modes.Formula},
            O <: FormulationOptions{FEM}
    }
        validate(earth_properties, EarthLayer)
        validate(equivalent_earth, EarthModel)
        # The laws, of five families, and the formula of the modes where the slot has one.
        laws = (insulation_admittance, semicon_admittance, resistivity,
            earth_properties, equivalent_earth)
        formulas = modes === () ? laws : (laws..., modes)
        return new{M, K, S, R, P, E, typeof(formulas), O}(
            insulation_admittance, semicon_admittance, resistivity,
            earth_properties, equivalent_earth, modes, formulas, options)
    end
end

function defaults(::Type{FEM})
    return (Γ = (), bundle = true, kron = true, transposition = false)
end

# The Γx of a coaxial formulation is that of its earth formulas, one value or none. That of a
# finite-element formulation is the value of its option.
function Γx(formulation::CoaxialFormulation)
    return foldl((a, b) -> a === () ? b : a,
        map(Γx,
            (Tuple(formulation.earth_impedance)..., Tuple(formulation.earth_admittance)...)))
end
Γx(formulation::FEM) = formulation.options.Γ

"""
$(TYPEDSIGNATURES)

Build a finite-element formulation. Each formula keyword accepts `:id`,
`:id => (key = value, ...)`, a formula of its family, or `:default`, the default of its slot.
Other keywords set the formulation options.

# Keywords

- `insulation_admittance`: admittivity law for insulator layers. Default: `:lossless`.
- `semicon_admittance`: admittivity law for semicon layers. Default: `:lossless`.
- `resistivity`: conductor resistivity law. Default: `:linear`.
- `earth_properties`: frequency law of each earth layer. Default: `:constant`.
- `equivalent_earth`: model of the equivalent earth of the layers below the air. Default:
  `:bottommost`.
- `modes`: formula by which the modes are continued from one frequency to the next, a
  formula of [`Modes`](@ref). Default: none, `()`.
- `Γ`: longitudinal wavenumber \\[1/m\\]: one value, or the [`EarthLayer`](@ref) of a
  medium, whose propagation constant it then is. Default: none, `()`. Without a formula in
  `modes`, `Γ = 0` is used where none is given. With one, the `Γ` of each mode is the
  solution of the modal equation.
- `bundle`: merge conductors with the same positive connection index. Default: `true`.
- `kron`: remove conductors with connection index zero by a [`KronReduction`](@ref).
  Default: `true`.
- `transposition`: apply ideal cyclic transposition. Default: `false`.

# Returns

- An [`FEM`](@ref) formulation with typed material laws and options.

# Errors

- Throws `ArgumentError` for an unknown formula identifier or option.
- Throws `DomainError` for a model of the equivalent earth in `earth_properties`, or a law in
  `equivalent_earth`.
- Throws `DomainError` when `Γ` is nonfinite.
"""
function FEM(; insulation_admittance = :default, semicon_admittance = :default,
        resistivity = :default, earth_properties = :default, equivalent_earth = :default,
        modes = (), kw...)
    return FEM(select(FEM, Val(:insulation_admittance), insulation_admittance),
        select(FEM, Val(:semicon_admittance), semicon_admittance),
        select(FEM, Val(:resistivity), resistivity),
        select(FEM, Val(:earth_properties), earth_properties),
        select(FEM, Val(:equivalent_earth), equivalent_earth),
        select(FEM, Val(:modes), modes), FormulationOptions(FEM; kw...))
end

# A Symbol lifts to its tag and a pair to its tag with options. A formula stands, and so does
# none, `()`, which the struct admits only in a slot whose bound includes `Tuple{}`.
function select(
        ::Type{F}, slot::Val, id::Symbol) where {F <: Union{CoaxialFormulation, FEM}}
    return select(F, slot, Val(id))
end
function select(::Type{F}, slot::Val,
        selection::Pair{Symbol, <:NamedTuple}) where {F <: Union{CoaxialFormulation, FEM}}
    return select(F, slot, Val(first(selection)); last(selection)...)
end
function select(::Type{F}, ::Val,
        formula::Union{AbstractFormulation, Tuple{}}) where {F <:
                                                             Union{CoaxialFormulation, FEM}}
    return formula
end
# An identifier lifts through the family of the slot: the formulas that the struct declares
# there.
function select(::Type{F}, ::Val{S}, ::Val{ID};
        kw...) where {F <: Union{CoaxialFormulation, FEM}, S, ID}
    return typeintersect(fieldtype(F, S), AbstractFormulation)(Val(ID); kw...)
end

# The default formula of each slot, the one place it is read and changed.
function select(::Type{CoaxialFormulation}, ::Val{:internal_impedance}, ::Val{:default}; kw...)
    return InternalImpedance.Formula(Val(:schelkunoff1934); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:insulation_impedance}, ::Val{:default}; kw...)
    return InsulationImpedance.Formula(Val(:ametani1980); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:insulation_admittance}, ::Val{:default}; kw...)
    return InsulationAdmittance.Formula(Val(:lossless); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:semicon_admittance}, ::Val{:default}; kw...)
    return SemiconAdmittance.Formula(Val(:lossless); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:earth_impedance}, ::Val{:default}; kw...)
    return select(CoaxialFormulation, Val(:earth_impedance), Val(:martins2026); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:earth_admittance}, ::Val{:default}; kw...)
    return select(CoaxialFormulation, Val(:earth_admittance), Val(:martins2026); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:shunt}, ::Val{:default}; kw...)
    return Shunt.Formula(Val(:series); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:resistivity}, ::Val{:default}; kw...)
    return Resistivity.Formula(Val(:linear); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:earth_properties}, ::Val{:default}; kw...)
    return EarthProperties.Formula(Val(:constant); kw...)
end
function select(::Type{CoaxialFormulation}, ::Val{:equivalent_earth}, ::Val{:default}; kw...)
    return EarthProperties.Formula(Val(:bottommost); kw...)
end

function select(::Type{FEM}, ::Val{:insulation_admittance}, ::Val{:default}; kw...)
    return InsulationAdmittance.Formula(Val(:lossless); kw...)
end
function select(::Type{FEM}, ::Val{:semicon_admittance}, ::Val{:default}; kw...)
    return SemiconAdmittance.Formula(Val(:lossless); kw...)
end
function select(::Type{FEM}, ::Val{:resistivity}, ::Val{:default}; kw...)
    return Resistivity.Formula(Val(:linear); kw...)
end
function select(::Type{FEM}, ::Val{:earth_properties}, ::Val{:default}; kw...)
    return EarthProperties.Formula(Val(:constant); kw...)
end
function select(::Type{FEM}, ::Val{:equivalent_earth}, ::Val{:default}; kw...)
    return EarthProperties.Formula(Val(:bottommost); kw...)
end

# An earth slot stores the formulas of the pairs in the air, in the earth and across the
# interface. One selection fills the three keys. A selection by key leaves the others to the
# default.
function select(::Type{CoaxialFormulation},
        ::Union{Val{:earth_impedance}, Val{:earth_admittance}}, ::Val{ID}; kw...) where {ID}
    formula = EarthReturn.Formula(Val(ID); kw...)
    return (air = formula, earth = formula, mixed = formula)
end
function select(::Type{CoaxialFormulation},
        ::Union{Val{:earth_impedance}, Val{:earth_admittance}}, formula::EarthReturn.Formula)
    return (air = formula, earth = formula, mixed = formula)
end
function select(::Type{CoaxialFormulation},
        slot::Union{Val{:earth_impedance}, Val{:earth_admittance}}, selection::NamedTuple)
    return merge(select(CoaxialFormulation, slot, Val(:default)),
        map(formula -> select(CoaxialFormulation, slot, formula).air, selection))
end

"""
$(TYPEDSIGNATURES)

Check the problem against each formula of the formulation.

# Arguments

- `problem`: line-parameters problem.
- `formulation`: coaxial or finite-element formulation.

# Returns

- `problem`, unchanged.

# Errors

- Throws the errors of
  [`validate(problem, ::EarthReturn.Formula{:martins2026})`](@ref validate).
- Throws `DomainError` when a terminal has no conductor region of finite resistivity. The
  surface impedances of the internal-impedance formula are those of a tube of finite
  resistivity.
- Throws `DomainError` when the factor `1 + α (θ − T0)` of the linear law is not positive
  and finite.
"""
function validate(problem::LineParametersProblem,
        formulation::Union{CoaxialFormulation, FEM})
    map(formula -> validate(problem, formula), formulation.formulas)
    return problem
end

"""
$(TYPEDSIGNATURES)

Check that each formula of the earth slots applies to the pairs of layers of the cables,
before the loop. The formula under `air` applies to the pairs of two conductors in the air,
and the formula under `earth` to the pairs of two conductors below the air. Any other pair
is computed by the formula under `mixed`.

# Arguments

- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `formulation`: coaxial formulation with its earth-return formulas.

# Returns

- `cables`, unchanged.

# Errors

- Throws `DomainError` for a key whose formula does not apply to a pair of the cables.
"""
function validate(cables::Vector{<:NamedTuple}, formulation::CoaxialFormulation)
    present = sort!(unique(cable.earth_layer for cable in cables))
    for slot in (formulation.earth_impedance, formulation.earth_admittance),
        t in present, s in present
        if t == 1 && s == 1
            validate(slot.air, t, s)
        elseif t > 1 && s > 1
            validate(slot.earth, t, s)
        else
            validate(slot.mixed, t, s)
        end
    end
    return cables
end

"""
$(TYPEDSIGNATURES)

Check the interiors of the cables for the recipes of the formulation at the frequencies of
the problem, before the loop. Whether the circles overlap or touch within `tolerance` is
tested on the `nominal` positions and radii, by the predicates `isdisjoint`, `⊆` and
`istangent` of the data model.

The body of a member is its conductors and the layers of its interval out to the last one
whose medium differs from the filler's. A medium differs by its relative permeability, or by
its admittivity at a frequency of the problem. The body of the bore begins at the innermost
interior layer outside the filler whose medium differs, else at the bore's inner radius.
Above order 0, the expansions about the members' axes converge outside these bodies. They
do not converge where the conductor of a member touches that of another member or of the
bore. Above order 0, the method warns once for each member with members of its own. It
computes the interior of such a member as shielded by the conductor of that member.

# Arguments

- `data`: [`CableData`](@ref) of the system.
- `formulation`: coaxial formulation, with its formulas and their orders.
- `problem`: line-parameters problem, with its frequencies and temperature.

# Returns

- `data`, unchanged.

# Errors

- Throws `ArgumentError` above order 0 when the bodies of two members overlap, or a member's
  body overlaps the bore's.
- Throws `ArgumentError` above order 0 when the outermost conductor of a member touches that
  of another member or the bore's conductor.
"""
function validate(data::CableData, formulation::CoaxialFormulation,
        problem::LineParametersProblem)
    # The impedances take the order of the insulation-impedance formula, the potentials that of
    # the shunt.
    orders = (
        formulation.insulation_impedance.options.order, formulation.shunt.options.order)
    θ = problem.temperature
    (; conductors, layers, stacks) = data
    label = [row.label for row in problem.system.terminals]
    for stack in stacks
        (; members) = stack
        (isempty(members) || isempty(stack.conductors)) && continue
        bore = label[first(stack.conductors)]
        all(iszero, orders) && continue
        labels = [label[last(stacks[m].conductors)] for m in members]
        centers = [nominal.(stacks[m].axis) for m in members]
        filler = layers[first(stack.interior)].material
        ŷ_f = [nominal(admittivity(formulation, filler, f, θ)) for f in problem.frequencies]
        distinct = [nominal(medium.mu_r) != nominal(filler.mu_r) ||
                    any(nominal(admittivity(formulation, medium, f, θ)) != ŷ
                    for (f, ŷ) in zip(problem.frequencies, ŷ_f))
                    for medium in (layer.material for layer in layers)]
        radii = [nominal(maximum(
                     (layers[l].r_ex
                     for l in conductors[last(stacks[m].conductors)].layers
                     if distinct[l]);
                     init = conductors[last(stacks[m].conductors)].r_ex)) for m in members]
        c = nominal(minimum(
            (layers[l].r_in
            for l in stack.interior[2:end] if distinct[l]);
            init = conductors[first(stack.conductors)].r_in))
        bodies = [Circular(radius, Placement(center...))
                  for (radius, center) in zip(radii, centers)]
        metal = [Circular(nominal(conductors[last(stacks[m].conductors)].r_ex), Placement(center...))
                 for (m, center) in zip(members, centers)]
        wall = Circular(nominal(conductors[first(stack.conductors)].r_in))
        for j in eachindex(members)
            for i in 1:(j - 1)
                isdisjoint(bodies[i], bodies[j]) ||
                    throw(ArgumentError(
                        "the body of the member $(labels[i]), of radius $(radii[i]) m, reaches the body of the member $(labels[j]), of radius $(radii[j]) m, at $(hypot((centers[i] .- centers[j])...)) m between their axes in the interior of $bore: the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them"))
                istangent(metal[i], metal[j]) &&
                    throw(ArgumentError(
                        "the conductor $(labels[i]), of radius $(metal[i].r) m, touches the conductor $(labels[j]), of radius $(metal[j].r) m, at $(hypot((centers[i] .- centers[j])...)) m between their axes in the interior of $bore: the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them"))
            end
            bodies[j] ⊆ Circular(c) ||
                throw(ArgumentError(
                    "the body of the member $(labels[j]), of radius $(radii[j]) m at $(hypot(centers[j]...)) m from the axis, reaches the body of its bore $bore, of inner radius $c m: the expansions about the axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them"))
            istangent(metal[j], wall) &&
                throw(ArgumentError(
                    "the conductor $(labels[j]), of radius $(metal[j].r) m at $(hypot(centers[j]...)) m from the axis, touches its bore $bore, of inner radius $(wall.r) m: the expansions about the axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them"))
        end
        for m in members
            isempty(stacks[m].members) ||
                @warn("the coaxial formulation computes the $(join(("impedances", "potentials")[collect(orders .> 0)], " and ")) above order 0 of the interior of $(label[first(stacks[m].conductors)]) as shielded by that conductor from the interior around it: the field that crosses that conductor is left out")
        end
    end
    return data
end

# The quantities of a problem are the hull of each one's nominal values, empty where the
# problem has none. The record of options selects the method, which does not read the options.
function domain(problem::LineParametersProblem{T},
        options::FormulationOptions{<:Union{CoaxialFormulation, FEM}}) where {T <: Real}
    N = typeof(nominal(zero(T)))
    (; system, earth, frequencies, temperature) = problem
    materials = (region.source.material for region in system.regions)
    return (
        frequencies = ClosedInterval(nominal(first(frequencies)), nominal(last(frequencies))),
        mu_r_earth = ClosedInterval(extrema(layer -> nominal(layer.mu_r), Base.tail(earth.layers))...),
        Δθ = ClosedInterval(extrema(N[nominal(abs(temperature - material.T0))
                                      for material in materials
                                      if material isa Material{eltype(system), :conductor}])...))
end

# A formula without a declaration holds for every value.
domain(::AbstractFormulation) = (;)

"""
$(TYPEDSIGNATURES)

Warn once for each quantity of a computation outside the domain of a formula of the
formulation.

# Arguments

- `presented`: the closed interval of the values of each quantity in the computation, by its
  key.
- `formulation`: coaxial or finite-element formulation, the formulas of its slots.

# Returns

- `presented`, unchanged.
"""
function validate(presented::NamedTuple, formulation::Union{CoaxialFormulation, FEM})
    map(formulation.formulas) do formula
        map(keys(domain(formula)), values(domain(formula))) do key, bound
            issubset(getfield(presented, key), bound) ||
                @warn("the formula :$(nameof(formula)) holds for $key in $bound; " *
                      "the computation has $key in $(getfield(presented, key))")
        end
    end
    return presented
end

# A formula's identifier, its type's parameter, in every family.
function Base.nameof(::Union{
        InternalImpedance.Formula{ID}, InsulationImpedance.Formula{ID},
        InsulationAdmittance.Formula{ID}, SemiconAdmittance.Formula{ID},
        EarthReturn.Formula{ID}, Shunt.Formula{ID}, Resistivity.Formula{ID},
        EarthProperties.Formula{ID}, Modes.Formula{ID}}) where {ID}
    return ID
end

"""
    @air(selection, rest...)

Select the formula of the pairs in the air, in an earth slot, in a line of
[`@formulation`](@ref). The tags of a chain are merged into one record with one key per tag,
in any order. A key not given has the default formula of the slot.

# Arguments

- `selection`: what the slot accepts, `:id`, `:id => (key = value, ...)` or a formula.
- `rest`: the tags after this one.

# Returns

- A `NamedTuple` with the key `air` and the keys of the tags after it.
"""
macro air(selection, rest...)
    return :(merge((air = $(esc(selection)),), $(map(esc, rest)...)))
end

"""
    @earth(selection, rest...)

Select the formula of the pairs in the earth, in an earth slot, in a chain of tags as
described in [`@air`](@ref).

# Arguments

- `selection`: what the slot accepts, `:id`, `:id => (key = value, ...)` or a formula.
- `rest`: the tags after this one.

# Returns

- A `NamedTuple` with the key `earth` and the keys of the tags after it.
"""
macro earth(selection, rest...)
    return :(merge((earth = $(esc(selection)),), $(map(esc, rest)...)))
end

"""
    @mixed(selection, rest...)

Select the formula of the mixed pairs, in an earth slot, in a chain of tags as described in
[`@air`](@ref).

# Arguments

- `selection`: what the slot accepts, `:id`, `:id => (key = value, ...)` or a formula.
- `rest`: the tags after this one.

# Returns

- A `NamedTuple` with the key `mixed` and the keys of the tags after it.
"""
macro mixed(selection, rest...)
    return :(merge((mixed = $(esc(selection)),), $(map(esc, rest)...)))
end

"""
    @formulation Type begin
        lines...
    end

Build a formulation from the lines of a block. Each line is a keyword of the constructor of
`Type`, or of [`CoaxialFormulation`](@ref) without a type. A selection by key is a chain of
the tags [`@air`](@ref), [`@earth`](@ref) and [`@mixed`](@ref).

# Arguments

- `Type`: formulation type.
- `block`: one line per keyword, a slot or an option of the formulation.

# Returns

- The formulation built by the constructor from the keywords.

# Errors

- The constructor throws `ArgumentError` for a slot or option that the formulation lacks.
- A line that is not an assignment is refused by Julia when the call is lowered.

# Examples

```jldoctest
formulation = @formulation begin
    earth_impedance = @air :gary1976 @earth :saad1996 @mixed :lucca1994
    earth_admittance = :ideal
    transposition = true
end
@assert formulation === CoaxialFormulation(;
    earth_impedance = (air = :gary1976, earth = :saad1996, mixed = :lucca1994),
    earth_admittance = :ideal, transposition = true)
# output
```
"""
macro formulation(block)
    lines = [line for line in block.args if !(line isa LineNumberNode)]
    return Expr(:call, CoaxialFormulation, Expr(:parameters, map(esc, lines)...))
end
macro formulation(type, block)
    lines = [line for line in block.args if !(line isa LineNumberNode)]
    return Expr(:call, esc(type), Expr(:parameters, map(esc, lines)...))
end
