# An earth-return identifier that the test declares, whose formula gives neither quantity.
function LineCableModels.defaults(::Type{LineCableModels.Engine.EarthReturn.Formula{:declared}})
    (;)
end

@testset "the computing page lists every formulation option" begin
    page = read(joinpath(pkgdir(LineCableModels), "docs", "src", "computing.md"), String)
    table = split(split(page, "| Option | Default | Meaning |"; limit = 2)[2],
        "\n\n"; limit = 2)[1]
    options = [strip(split(row, '|')[2])
               for row in split(table, '\n') if startswith(row, "|")]
    for key in keys(LineCableModels.defaults(CoaxialFormulation))
        @testset "$key" begin
            @test "`$key`" in options
        end
    end
end

@testset "the architecture page lists every formula call" begin
    page = readlines(joinpath(pkgdir(LineCableModels), "docs", "src", "developers",
        "architecture.md"))
    for Family in (LineCableModels.Engine.InternalImpedance,
        LineCableModels.Engine.InsulationImpedance, LineCableModels.Engine.Shunt)
        row = only(filter(line -> startswith(line, "| `$(nameof(Family))` |"), page))
        for id in Family.FORMULAS, method in methods(Family.Formula(Val(id)))

            call = "formula(" * join(Base.method_argnames(method)[2:(method.nargs)], ", ") *
                   ")"
            @testset "$(nameof(Family)) :$id $call" begin
                @test occursin(call, row)
            end
        end
    end
end

@testset "Engine formulations" begin
    Engine = LineCableModels.Engine
    backend = LineCableModels.backend

    @testset "every formula slot accepts its three forms" begin
        for (constructor, slots) in (
            (CoaxialFormulation,
                (
                    (:internal_impedance, Engine.InternalImpedance,
                        (:schelkunoff1934, :wedepohl1973)),
                    (:insulation_impedance, Engine.InsulationImpedance, (:ametani1980,)),
                    (:insulation_admittance,
                        Engine.InsulationAdmittance, (:lossless, :lossy)),
                    (:semicon_admittance, Engine.SemiconAdmittance, (:lossless, :lossy)),
                    (:earth_impedance, Engine.EarthReturn,
                        (:martins2026, :gary1976, :wedepohl1973,
                            :saad1996, :lucca1994, :martins2024, :pettersson1999,
                            :ametani2009, :carson1926, :pollaczek1926, :papadopoulos2010,
                            :wise1934, :xue2018)),
                    (:earth_admittance, Engine.EarthReturn,
                        (:martins2026, :ideal, :martins2024, :pettersson1999,
                            :papadopoulos2010, :wise1948, :xue2018)),
                    (:shunt, Engine.Shunt, (:series,)),
                    (:resistivity, Engine.Resistivity, (:linear,)),
                    (:earth_properties, Engine.EarthProperties,
                        (:constant, :alipio2014, :cigre2019, :datsios2019, :longmire1975,
                            :messier1985, :portela1999, :scott1967, :visacro1987, :visacro2012)),
                    (:equivalent_earth, Engine.EarthProperties,
                        (:bottommost, :martins2020, :xue2021)))),
            (FEM,
                (
                    (:insulation_admittance,
                        Engine.InsulationAdmittance, (:lossless, :lossy)),
                    (:semicon_admittance, Engine.SemiconAdmittance, (:lossless, :lossy)),
                    (:resistivity, Engine.Resistivity, (:linear,)),
                    (:earth_properties, Engine.EarthProperties,
                        (:constant, :alipio2014, :cigre2019, :datsios2019, :longmire1975,
                            :messier1985, :portela1999, :scott1967, :visacro1987, :visacro2012)),
                    (:equivalent_earth, Engine.EarthProperties,
                        (:bottommost, :martins2020, :xue2021)))))
            for (slot, Family, identifiers) in slots, id in identifiers

                expected = constructor(; slot => id)
                @test constructor(; slot => (id => (;))) == expected
                @test constructor(; slot => Family.Formula(Val(id))) == expected
                if slot in (:earth_impedance, :earth_admittance)
                    record = constructor(; slot => (earth = id,))
                    @test getproperty(record, slot).earth ==
                          getproperty(expected, slot).earth
                end
            end
        end
        section = (integral = (rtol = 1e-10,),)
        law = Engine.EarthReturn.Formula(Val(:martins2026); section...)
        formulation = CoaxialFormulation(; earth_impedance = :martins2026 => section,
            earth_admittance = :martins2026 => section)
        @test formulation == CoaxialFormulation(; earth_impedance = law,
            earth_admittance = law)
        @test formulation.earth_impedance.earth.options.integral.rtol == 1e-10
        @test formulation.earth_admittance.earth.options.integral.rtol == 1e-10
    end

    @testset "unknown formula identifiers name the available formulas" begin
        for (constructor, slot, Family) in (
            (CoaxialFormulation, :internal_impedance, Engine.InternalImpedance),
            (CoaxialFormulation, :insulation_impedance, Engine.InsulationImpedance),
            (CoaxialFormulation, :insulation_admittance, Engine.InsulationAdmittance),
            (CoaxialFormulation, :semicon_admittance, Engine.SemiconAdmittance),
            (CoaxialFormulation, :shunt, Engine.Shunt),
            (CoaxialFormulation, :earth_properties, Engine.EarthProperties),
            (FEM, :insulation_admittance, Engine.InsulationAdmittance))
            @test_throws ArgumentError LineCableModels.select(constructor, Val(slot), :unknown)
            @test_throws "formula :unknown; the formulas are $(Family.FORMULAS)" LineCableModels.select(
                constructor, Val(slot), :unknown)
        end
    end

    @testset "a backend runs each formulation type" begin
        @test backend(CoaxialFormulation) === LineCableModels.LCMBackend()
        @test backend(typeof(FEM())) === LineCableModels.GmshBackend()
    end

    @testset "the coaxial formulation and its earth slots" begin
        formulation = CoaxialFormulation()
        @test (formulation.internal_impedance, formulation.insulation_impedance,
            formulation.insulation_admittance, formulation.semicon_admittance,
            formulation.earth_impedance.air, formulation.shunt, formulation.resistivity,
            formulation.earth_properties) ===
              (Engine.InternalImpedance.Formula(Val(:schelkunoff1934)),
            Engine.InsulationImpedance.Formula(Val(:ametani1980)),
            Engine.InsulationAdmittance.Formula(Val(:lossless)),
            Engine.SemiconAdmittance.Formula(Val(:lossless)),
            Engine.EarthReturn.Formula(Val(:martins2026)), Engine.Shunt.Formula(Val(:series)),
            Engine.Resistivity.Formula(Val(:linear)),
            Engine.EarthProperties.Formula(Val(:constant)))
        @test (formulation.options.bundle, formulation.options.kron,
            formulation.options.transposition) === (true, true, false)
        @test formulation.earth_impedance.air.options.Γ === ()
        # A formula of one identifier in both earth slots is one formula.
        section = (integral = (rtol = 1e-10,),)
        shared = CoaxialFormulation(; earth_impedance = :martins2026 => section,
            earth_admittance = :martins2026 => section)
        @test length(CoaxialFormulation().formulas) == 9 &&
              count(==(formulation.earth_impedance.air), CoaxialFormulation().formulas) == 1
        other = Engine.EarthReturn.Formula(Val(:martins2026); section...)
        @test_throws ArgumentError(
            "the earth slots hold two different :martins2026 formulas; a formula that gives Z and P " *
            "together is one formula in both slots") CoaxialFormulation(
            formulation.internal_impedance, formulation.insulation_impedance,
            formulation.insulation_admittance, formulation.semicon_admittance,
            formulation.earth_impedance,
            (air = other, earth = other, mixed = other), formulation.shunt,
            formulation.resistivity, formulation.earth_properties, formulation.equivalent_earth,
            formulation.modes, formulation.options)
        @test_throws "two different :martins2026 formulas" CoaxialFormulation(;
            earth_impedance = :martins2026 => section)
        @test_throws DomainError CoaxialFormulation(; earth_impedance = :declared)
        # The default of each slot, by omission and by name, is the formula the slot names.
        explicit = CoaxialFormulation(; internal_impedance = :schelkunoff1934,
            insulation_impedance = :ametani1980, insulation_admittance = :lossless,
            semicon_admittance = :lossless, earth_impedance = :martins2026,
            earth_admittance = :martins2026, shunt = :series, resistivity = :linear,
            earth_properties = :constant, equivalent_earth = :bottommost)
        routed = CoaxialFormulation(; internal_impedance = :default,
            insulation_impedance = :default, insulation_admittance = :default,
            semicon_admittance = :default, earth_impedance = :default, earth_admittance = :default,
            shunt = :default, resistivity = :default, earth_properties = :default,
            equivalent_earth = :default)
        @test CoaxialFormulation() === explicit
        @test CoaxialFormulation() === routed
        beside = CoaxialFormulation(; earth_impedance = :default, earth_admittance = :ideal)
        martins = Engine.EarthReturn.Formula(Val(:martins2026))
        ideal = Engine.EarthReturn.Formula(Val(:ideal))
        @test beside.earth_impedance === (air = martins, earth = martins, mixed = martins)
        @test beside.earth_admittance === (air = ideal, earth = ideal, mixed = ideal)
        # A selection per domain leaves the other domains to the default. The default takes
        # options too.
        @test CoaxialFormulation(; earth_impedance = (air = :martins2026,)) ===
              CoaxialFormulation(; earth_impedance = :martins2026)
        @test CoaxialFormulation(; earth_impedance = :default => section,
            earth_admittance = :default => section) === shared
        @test CoaxialFormulation(; earth_admittance = ideal) === beside
        # A law describes a layer, and a model reduces a stack.
        @test_throws "describes no layer" CoaxialFormulation(;
            earth_properties = :bottommost)
        @test_throws "reduces no earth model" CoaxialFormulation(;
            equivalent_earth = :constant)
        # A formula that reads the longitudinal wavenumber takes the prescribed one as its
        # option: none, one value, or a medium as an earth layer.
        prescribed(Γ) = CoaxialFormulation(; earth_impedance = :martins2026 => (; Γ),
            earth_admittance = :martins2026 => (; Γ))
        @test prescribed(1.0e-3im).earth_impedance.air.options.Γ === complex(0.0, 1.0e-3)
        @test prescribed(1).earth_admittance.earth.options.Γ === complex(1.0)
        @test prescribed(EarthLayer(Inf, 1, 1)).earth_admittance.mixed.options.Γ ===
              EarthLayer(Inf, 1.0, 1.0)
        @test prescribed(1.0e-3im) === prescribed(1.0e-3im)
        @test prescribed(EarthLayer(100, 10, 1)) ===
              prescribed(EarthLayer(100.0, 10.0, 1.0))
        @test_throws DomainError prescribed(complex(Inf))
        @test_throws MethodError prescribed((Inf, 1.0, 1.0))
        @test_throws MethodError prescribed([0.1im])
        # `source_wavenumber` gives the prescription of each formula and formulation. A formula that does not
        # read the longitudinal wavenumber prescribes none, and the prescription of a
        # formulation is that of its earth formulas.
        @test Engine.source_wavenumber(prescribed(1.0e-3im).earth_impedance.air) ===
              complex(0.0, 1.0e-3)
        @test Engine.source_wavenumber(prescribed(1.0e-3im)) === complex(0.0, 1.0e-3)
        @test Engine.source_wavenumber(prescribed(EarthLayer(Inf, 1, 1))) ===
              EarthLayer(Inf, 1.0, 1.0)
        @test Engine.source_wavenumber(CoaxialFormulation()) === ()
        @test Engine.source_wavenumber(CoaxialFormulation().earth_impedance.air) === ()
        # A formula that does not read the longitudinal wavenumber, here the ideal earth of the
        # admittance, takes part in no prescription.
        @test Engine.source_wavenumber(CoaxialFormulation(;
            earth_impedance = :xue2018 => (Γ = 2.0e-3im,), earth_admittance = :ideal)) ===
              complex(0.0, 2.0e-3)
        @test Engine.source_wavenumber(FEM(; Γ = 1.0e-3im)) === complex(0.0, 1.0e-3)
        @test Engine.source_wavenumber(FEM()) === ()
        # The order of each formula that has the option is a nonnegative integer.
        @testset "the order of :$id" for (slot, id) in
                                         ((:internal_impedance, :schelkunoff1934),
            (:insulation_impedance, :ametani1980), (:shunt, :series))
            @test_throws "the option order must be a nonnegative integer" CoaxialFormulation(;
                slot => id => (order = -1,))
        end
        # A formulation called in the form of a formula has no method: it is no formula.
        @test_throws MethodError Engine.to_buffer!(CoaxialFormulation(), (;), nothing,
            nothing, 0.0im)
        @test_throws MethodError Engine.initialize_buffers(FEM(), nothing, (;))
        # The formulation has no wavenumber of its own, and neither has a formula that reads
        # none.
        @test_throws "unknown options (:Γ,)" CoaxialFormulation(; Γ = 1.0e-3im)
        @test_throws "unknown options (:Γ,)" CoaxialFormulation(;
            earth_admittance = :ideal => (Γ = 1.0e-3im,))
        # The earth formulas of one formulation prescribe the same wavenumber.
        @test_throws "prescribe different Γ" CoaxialFormulation(;
            earth_impedance = :xue2018 => (Γ = 1.0e-3im,),
            earth_admittance = :pettersson1999 => (Γ = 2.0e-3im,))
        @test_throws "prescribe different Γ" CoaxialFormulation(;
            earth_impedance = :xue2018 => (Γ = 1.0e-3im,), earth_admittance = :pettersson1999)
        @test_throws "two different :martins2026 formulas" CoaxialFormulation(;
            earth_impedance = :martins2026 => (Γ = 1.0e-3im,))
    end

    @testset "the finite-element formulation and its options" begin
        fem = FEM()
        @test fem.formulas === (fem.insulation_admittance, fem.semicon_admittance,
            fem.resistivity, fem.earth_properties, fem.equivalent_earth)
        for selection in ((internal_impedance = :schelkunoff1934,),
            (insulation_impedance = :ametani1980,),
            (earth_impedance = :martins2026,), (earth_admittance = :martins2026,), (shunt = :series,))
            @test CoaxialFormulation(; selection...) isa CoaxialFormulation
            @test_throws "unknown options" FEM(; selection...)
        end
        @test (fem.insulation_admittance, fem.semicon_admittance, fem.resistivity,
            fem.earth_properties) === (Engine.InsulationAdmittance.Formula(Val(:lossless)),
            Engine.SemiconAdmittance.Formula(Val(:lossless)),
            Engine.Resistivity.Formula(Val(:linear)),
            Engine.EarthProperties.Formula(Val(:constant)))
        @test FEM(; insulation_admittance = :default, semicon_admittance = :default,
            resistivity = :default, earth_properties = :default,
            equivalent_earth = :default) === fem
        @test_throws "describes no layer" FEM(; earth_properties = :bottommost)
        @test FEM(; equivalent_earth = :bottommost) === fem
        @test_throws "reduces no earth model" FEM(; equivalent_earth = :constant)
        for material in
            (Material(:insulator, 1.0e14, 2.3), Material(:semicon, 1000.0, 1000.0),
            Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393))
            @test Engine.admittivity(FEM(), material, 50.0, 70.0) ==
                  Engine.admittivity(CoaxialFormulation(), material, 50.0, 70.0)
        end
        # The option Γ is none by default, as that of the earth formulas. It takes one value
        # or a medium, as theirs does.
        @test fem.options.Γ === ()
        @test FEM(; Γ = 1.0e-3im).options.Γ === complex(0.0, 1.0e-3)
        @test FEM(; Γ = EarthLayer(Inf, 1, 1)).options.Γ === EarthLayer(Inf, 1, 1)
        @test_throws MethodError FEM(; Γ = [0.1im])
        # The slot `modes` is none by default. A formula there enters the formulas.
        @test fem.modes === ()
        modal = FEM(; modes = :fan2009)
        @test modal.modes === Engine.Modes.Formula(Val(:fan2009))
        @test modal.formulas === (fem.formulas..., modal.modes)
        @test modal === FEM(; modes = Engine.Modes.Formula(Val(:fan2009)))
        @test_throws "unknown formula of the modes :nope" FEM(; modes = :nope)
        @test_throws DomainError FEM(; Γ = complex(NaN))
    end

    @testset "the admittivity of a medium in one home" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, 1.0e14, 2.3; tan_delta = 1.0e-3)
        semicon = Material(:semicon, 1000.0, 1000.0)
        s = complex(0.0, 2π * 50.0)
        # The air, an earth layer, an equivalent earth of negative permittivity and a metal.
        for (rho, eps_r) in
            ((Inf, 1.0), (100.0, 10.0), (62.05, -48961.76), (1.7241e-8, 1.0))
            @test Engine.admittivity(rho, eps_r, s) === inv(rho) + s * (Engine.ε₀ * eps_r)
        end
        layer = EarthLayer(100.0, 10.0, 1.0, 5.0)
        @test Engine.admittivity(layer, s) === Engine.admittivity(layer.rho, layer.eps_r, s)
        for formulation in (CoaxialFormulation(), FEM())
            ρ = formulation.resistivity(copper, 70.0)
            for f in (0.0, 50.0, 1.0e6)
                κ = Engine.admittivity(formulation, copper, f, 70.0)
                @test κ === Engine.admittivity(ρ, copper.eps_r, complex(0.0, 2π * f))
                @test real(κ) === inv(ρ)
                for θ in (20.0, 90.0)
                    @test Engine.admittivity(formulation, polymer, f, θ) ===
                          formulation.insulation_admittance(polymer, f)
                    @test Engine.admittivity(formulation, semicon, f, θ) ===
                          formulation.semicon_admittance(semicon, f)
                end
            end
            @test Engine.admittivity(formulation, copper, 0.0, 70.0) === complex(inv(ρ))
            @test real(Engine.admittivity(formulation, copper, 50.0, 20.0)) >
                  real(Engine.admittivity(formulation, copper, 50.0, 70.0))
        end
        @test @inferred(Engine.admittivity(100.0, 10.0, s)) isa ComplexF64
        @test @inferred(Engine.admittivity(layer, s)) isa ComplexF64
        @test @inferred(Engine.admittivity(FEM(), copper, 50.0, 70.0)) isa ComplexF64
        @test only(map((g, l, z) -> @allocated(g(l, z)), (Engine.admittivity,), (layer,), (s,))) ==
              0
        @test only(map((g, m, c, f, θ) -> @allocated(g(m, c, f, θ)),
            (Engine.admittivity,), (FEM(),), (copper,), (50.0,), (70.0,))) == 0
    end

    @testset "a block lowers to the constructor" begin
        domains = (air = :gary1976, earth = :saad1996, mixed = :lucca1994)
        @test (@formulation begin
            earth_impedance = @air :gary1976 @earth :saad1996 @mixed :lucca1994
            earth_admittance = :ideal
            transposition = true
        end) === CoaxialFormulation(;
            earth_impedance = domains, earth_admittance = :ideal, transposition = true)
        @test (@formulation begin
            earth_impedance = @mixed :lucca1994 @air :gary1976 @earth :saad1996
        end) === CoaxialFormulation(; earth_impedance = domains)
        @test (@formulation begin
            earth_admittance = @air :ideal
        end) === CoaxialFormulation(; earth_admittance = (air = :ideal,))
        section = (integral = (rtol = 1e-6,),)
        @test (@formulation begin
            earth_impedance = @air :martins2026 => section @earth :martins2026 => section @mixed :martins2026 => section
            earth_admittance = :martins2026 => section
        end) === CoaxialFormulation(; earth_impedance = :martins2026 => section,
            earth_admittance = :martins2026 => section)
        saad = Engine.EarthReturn.Formula(Val(:saad1996))
        @test (@formulation begin
            earth_impedance = @earth saad
        end) === CoaxialFormulation(; earth_impedance = (earth = saad,))
        @test (@formulation FEM begin
            earth_properties = :alipio2014
            Γ = 1e-3im
        end) === FEM(; earth_properties = :alipio2014, Γ = 1e-3im)
        @test (@formulation begin end) === CoaxialFormulation()

        @test_throws "unknown options (:pipe,)" @formulation begin
            pipe = :none
        end
        @test_throws "unknown options (:earth_impedance,)" @formulation FEM begin
            earth_impedance = :saad1996
        end
        @test (@formulation begin
            earth_impedance = @air :gary1976 @earth :saad1996 @mixed :lucca1994
            earth_admittance = :ideal
            transposition = true
        end) === CoaxialFormulation(;
            earth_impedance = (air = :gary1976, earth = :saad1996, mixed = :lucca1994),
            earth_admittance = :ideal, transposition = true)
        @test_throws "the earth slots hold two different :martins2026 formulas" @formulation begin
            earth_impedance = @air :martins2026 => section
        end
        @test_throws "invalid keyword argument syntax" eval(:(@formulation begin
            earth_admittance:ideal
        end))
    end

    @testset "two terminals in contact are refused before computation" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, 1.0e14, 2.3)
        design = build(CableDesign, "contact",
            Terminal(:core, Region(:core_metal, Circular(10.0e-3), copper)),
            Terminal(:screen, Region(:screen_metal, Tubular(10.0e-3, 11.0e-3), copper)),
            Region(:insulation, Offset(2.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 2]], id = "contact", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
        @test_throws ArgumentError compute(problem, CoaxialFormulation())
        @test_throws "the terminals :core and :screen are in contact with no dielectric between them" compute(
            problem, CoaxialFormulation())
    end

    @testset "two terminals with a dielectric between them compute" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, 1.0e14, 2.3)
        design = build(CableDesign, "gap",
            Terminal(:core, Region(:core_metal, Circular(10.0e-3), copper)),
            Region(:core_insulation, Tubular(10.0e-3, 10.0e-3 + 1.0e-6), polymer),
            Terminal(:screen,
                Region(:screen_metal, Tubular(10.0e-3 + 1.0e-6, 11.0e-3 + 1.0e-6), copper)),
            Region(:insulation, Offset(2.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 2]], id = "gap", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
        result = compute(problem, CoaxialFormulation())
        @test all(isfinite, result.Z)
        @test all(isfinite, result.Y)
    end

    @testset "the finite-element computation needs the Gmsh extension" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        wire = build(CableDesign, "bare_wire",
            Terminal(:core, Region(:core_metal, Circular(0.0425), copper)))
        system = build(
            CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "two_wires", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
        @test_throws "using Gmsh, GetDP_jll" compute(problem, FEM())
    end
end
