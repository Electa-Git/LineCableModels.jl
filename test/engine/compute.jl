using LinearAlgebra: norm
using JET

# An earth-return identifier that the test declares for the mixed pairs, so that one slot
# contains three distinct formulas.
function LineCableModels.defaults(::Type{LineCableModels.Engine.EarthReturn.Formula{:crossing}})
    (;)
end
function LineCableModels.validate(
        formula::LineCableModels.Engine.EarthReturn.Formula{:crossing},
        ::typeof(LineCableModels.Engine.potential!))
    return formula
end
function (::LineCableModels.Engine.EarthReturn.Formula{:crossing})(
        ::Val{:P}, i, j, buffers, input, sample, s)
    return complex(1.0e10)
end

@testset "Engine coaxial computation" begin
    Engine = LineCableModels.Engine
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    core = Terminal(:core, Solid(:core_metal, Circular(10e-3), copper))
    sheath = Terminal(:sheath, Solid(:sheath_copper, Tubular(20e-3, 21e-3), copper))
    design = build(CableDesign, "coaxial", core,
        Solid(:core_insulation, offset(core, 10e-3), polymer), sheath,
        Solid(:sheath_jacket, offset(sheath, 3e-3), polymer))
    system = build(CableSystem, [design, design],
        [Placement(0.0, -1.0), Placement(1.0, -1.0)];
        connections = [[:core => 1, :sheath => 0], [:core => 1, :sheath => 2]],
        id = "two_cables", line_length = 1.0)
    earth = homogeneous(rho = 100)
    problem = LineParametersProblem(system, earth; frequencies = [50.0, 1e4, 1e6])
    formulation = CoaxialFormulation()
    result = compute(problem, formulation; trace = true)
    unreduced = compute(problem, CoaxialFormulation(; bundle = false, kron = false))
    @test size(result.Z) == (2, 2, 3) && size(result.Y) == (2, 2, 3) &&
          result.terminals == ["cable:1:core+cable:2:core", "cable:2:sheath"]
    # The rows of C follow the conductor order of the unreduced result.
    C = [label in ("cable:1:core", "cable:2:core") ? 1.0 : 0.0
         for label in unreduced.terminals]
    C = hcat(C, Float64.(unreduced.terminals .== "cable:2:sheath"))
    @test all(norm(result.Y[:, :, k] - transpose(C) * unreduced.Y[:, :, k] * C) <=
              1e-12 * norm(result.Y[:, :, k]) for k in eachindex(problem.frequencies))
    @test all(norm(result.Z[:, :, k] -
                   inv(transpose(C) * inv(unreduced.Z[:, :, k]) * C)) <=
              1e-12 * norm(result.Z[:, :, k]) for k in eachindex(problem.frequencies))

    transposed = compute(problem,
        CoaxialFormulation(; bundle = false, kron = false, transposition = true))
    for (computed, original) in ((transposed.Z, unreduced.Z), (transposed.Y, unreduced.Y))
        @test all(norm(computed[:, :, k] -
                       sum(original[circshift(1:4, j), circshift(1:4, j), k]
                  for j in 0:3) / 4) <= 1e-14 * norm(original[:, :, k])
        for k in eachindex(problem.frequencies))
    end

    # The traced Z and P are the conductor matrices before the reductions. In the order of
    # its rows, they are those of the computation without reductions, with Y = s P⁻¹. They
    # are also the sum of the matrices inside the cables and of the earth return.
    @test keys(result.trace) == (:Z, :P, :Zin, :Pin, :Zg, :Pg)
    input = coaxial_input(problem)
    rows = Engine.initialize_buffers(
        Float64, problem.system, unreduced.formulation.options).bundle.kron.kept
    @test result.trace.Z[rows, rows, :] == unreduced.Z
    for (k, f) in enumerate(problem.frequencies)
        @test norm(unreduced.Y[:, :, k] -
                   im * 2π * f * inv(result.trace.P[rows, rows, k])) <=
              1e-12 * norm(unreduced.Y[:, :, k])
    end
    (; cable) = input
    @test result.trace.Z == result.trace.Zin .+ result.trace.Zg[cable, cable, :]
    @test result.trace.P == result.trace.Pin .+ result.trace.Pg[cable, cable, :]

    untraced = compute(problem, formulation; trace = false)
    @test all(size(matrix) == (0, 0, 0) for matrix in untraced.trace) &&
          reinterpret(UInt64, vec(untraced.Z)) == reinterpret(UInt64, vec(result.Z)) &&
          reinterpret(UInt64, vec(untraced.Y)) == reinterpret(UInt64, vec(result.Y))
    @test (@inferred compute(problem, CoaxialFormulation())).Z == result.Z

    options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = true)
    JET.@test_opt target_modules=(LineCableModels,) Engine.solve!(
        Engine.init(problem, formulation, options))

    # After a first computation, the loop of the steps does not allocate: each LU
    # decomposition writes its row interchanges into the pivots of the buffers. The pipe at
    # order 20 solves the image matrices of its interior in its buffers.
    pipe = Dict(REFERENCES)["three_cores_steel_pipe"]
    for (system, earth, formulation) in (
            (pipe.system, pipe.earth,
                CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 20,),
                    shunt = :series => (order = 20,))),
            (system, earth, formulation)),
        nf in (11, 101)

        problem = LineParametersProblem(system, earth;
            frequencies = 10.0 .^ range(1, 6; length = nf))
        options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = false)
        state = Engine.init(problem, formulation, options)
        Engine.solve!(state)
        state.k = 0
        # The state passes through an anonymous function, where its type is concrete.
        @test only(map(s -> @allocated(while s.k < nf
                LineCableModels.Engine.step!(s)
            end), (state,))) == 0
    end
    # So does the loop of each formula of each slot, on a reference case with the pairs, the
    # regions or the earth that the formula treats.
    @testset "the loop of $variant on $case does not allocate" for (case, variants) in (
            "overhead_bare_wires" => [
                (:earth_impedance => id
                for id in (:carson1926, :gary1976, :pettersson1999, :wise1934))...,
                (:earth_admittance => id for id in (:pettersson1999, :wise1948))...],
            "two_insulated_wires" => [
                (:earth_impedance => id
                for id in (:martins2026, :papadopoulos2010, :pollaczek1926, :saad1996,
                    :wedepohl1973, :xue2018))...,
                (:earth_admittance => id
                for id in (:ideal, :martins2026, :papadopoulos2010, :xue2018))...,
                (:earth_properties => id
                for id in
                    (:alipio2014, :cigre2019, :constant, :datsios2019, :longmire1975,
                    :messier1985, :portela1999, :scott1967, :visacro1987, :visacro2012))...,
                (:equivalent_earth => id
                for id in (:bottommost, :martins2020, :xue2021))...],
            "coaxial_circular_strands" => [
                (:internal_impedance => id for id in (:schelkunoff1934, :wedepohl1973))...,
                (:insulation_admittance => id for id in (:lossless, :lossy))...,
                (:semicon_admittance => id for id in (:lossless, :lossy))...],
            "mixed_bare_wires" => [
                (:earth_impedance => (air = :gary1976, earth = :saad1996, mixed = id)
                for id in (:ametani2009, :martins2024, :martins2026, :pollaczek1926))...,
                :earth_admittance => (air = :martins2026, earth = :martins2026,
                    mixed = :martins2024)]),
        variant in variants

        reference = Dict(REFERENCES)[case]
        nf = 11
        problem = LineParametersProblem(reference.system, reference.earth;
            frequencies = 10.0 .^ range(1, 6; length = nf))
        formulation = CoaxialFormulation(; (variant,)...)
        options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = false)
        state = Engine.init(problem, formulation, options)
        Engine.solve!(state)
        state.k = 0
        @test only(map(s -> @allocated(while s.k < nf
                LineCableModels.Engine.step!(s)
            end), (state,))) == 0
    end

    @test_throws ArgumentError("LCMBackend does not implement FEM") compute(
        Engine.LCMBackend(), problem, FEM())

    # Without the Gmsh extension, the options of the Gmsh backend refuse the computation.
    @testset "the Gmsh backend refused in a process without Gmsh" begin
        script = "using LineCableModels; " *
                 "copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393); " *
                 "wire = build(CableDesign, \"wire\", " *
                 "Terminal(:core, Solid(:core_metal, Circular(0.01), copper))); " *
                 "system = build(CableSystem, [wire], [Placement(0.0, 10.0)]; " *
                 "connections = [[:core => 1]], id = \"wire\", line_length = 1.0); " *
                 "problem = LineParametersProblem(system, homogeneous(rho = 100.0); " *
                 "frequencies = [50.0]); " *
                 "try compute(problem, FEM()) catch err; println(sprint(showerror, err)) end"
        command = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script`
        message = "ArgumentError: the Gmsh backend runs in the Gmsh extension, " *
                  "which `using Gmsh, GetDP_jll` loads"
        @test readlines(command) == [message]
    end

    @testset "a layered earth under the bottommost model" begin
        reference = Dict(REFERENCES)["two_bare_wires"]
        air, bottom = reference.earth.layers
        layered = LineParametersProblem(reference.system,
            EarthModel((air, EarthLayer(100.0, 1.0, 1.0, 5.0), bottom));
            temperature = reference.temperature, frequencies = reference.frequencies)
        result = compute(layered, CoaxialFormulation())
        expected = compute(reference, CoaxialFormulation())
        @test reinterpret(UInt64, result.Z) == reinterpret(UInt64, expected.Z)
        @test reinterpret(UInt64, result.Y) == reinterpret(UInt64, expected.Y)
    end

    @testset "a layered earth under the equivalent earth of Xue, against its FEM row" begin
        reference = Dict(REFERENCES)["two_bare_wires"]
        earth = EarthModel((EarthLayer(Inf, 1.0, 1.0), EarthLayer(100.0, 10.0, 1.0, 5.0),
            EarthLayer(500.0, 20.0, 1.0, 10.0), EarthLayer(50.0, 5.0, 1.0)))
        problem = LineParametersProblem(reference.system, earth;
            temperature = reference.temperature, frequencies = [1000.0])
        result = compute(problem, CoaxialFormulation(equivalent_earth = :xue2021))
        rows = Dict((source, quantity) => zeros(ComplexF64, 2, 2)
        for source in ("analytical", "fem"), quantity in ("Z", "Y"))
        path = joinpath(@__DIR__, "..", "references", "two_bare_wires", "xue2021.csv")
        for line in eachline(path)
            fields = split(line, ',')
            haskey(rows, (fields[1], get(fields, 3, ""))) || continue
            row = parse(Int, fields[4])
            column = parse(Int, fields[5])
            value = complex(parse(Float64, fields[6]), parse(Float64, fields[7]))
            rows[(fields[1], fields[3])][row, column] = value
        end
        # The FEM deviations are the README's status of the file, at its printed precision.
        for (quantity, computed, status) in
            (("Z", result.Z, 0.000208), ("Y", result.Y, 0.00072))
            analytical = rows[("analytical", quantity)]
            scale = maximum(abs(analytical[i, i]) for i in 1:2)
            @test maximum(abs, computed[:, :, 1] - analytical) <= 1e-9 * scale
            @test round(maximum(abs, rows[("fem", quantity)] - analytical) / scale;
                sigdigits = 3) == status
        end
    end

    @testset "the layer map and the media terms" begin
        mixed = Dict(REFERENCES)["mixed_bare_wires"]
        @test getproperty.(coaxial_input(mixed).cables, :earth_layer) == [1, 2]
        reference = Dict(REFERENCES)["two_bare_wires"]
        air, bottom = reference.earth.layers
        design = first(reference.system.designs)
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -6.0)];
            connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
        problem = LineParametersProblem(system,
            EarthModel((air, EarthLayer(100.0, 1.0, 1.0, 5.0), bottom));
            frequencies = [50.0, 1.0e4])
        formulation = CoaxialFormulation()
        @test getproperty.(coaxial_input(problem).cables, :earth_layer) == [2, 3]
        result = compute(problem, formulation)
        expected = compute(
            LineParametersProblem(system, EarthModel((air, bottom));
                frequencies = [50.0, 1.0e4]),
            formulation)
        @test isequal(result.Z, expected.Z)
        @test isequal(result.Y, expected.Y)
        problem = LineParametersProblem(
            reference.system, homogeneous(rho = 0.1, mu_r = 2.0);
            frequencies = [50.0])
        state = Engine.init(problem, formulation,
            LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation)))
        s = im * (2π * 50.0)
        Engine.stepfrequency!(state, 50.0, state.media)
        ε₀ = 8.8541878128e-12
        μ₀ = 4π * 1e-7
        @test isapprox([medium.ŷ for medium in state.media], [s * ε₀, 1 / 0.1 + s * ε₀]; rtol = 1.0e-15) &&
              isapprox([medium.ẑ for medium in state.media], s * [μ₀, 2μ₀]; rtol = 1.0e-15)
    end

    @testset "the three arms of a slot" begin
        mixed = Dict(REFERENCES)["mixed_bare_wires"]
        arms = CoaxialFormulation(;
            earth_admittance = (air = :ideal, earth = :martins2026, mixed = :crossing))
        @test length(unique(map(typeof, Tuple(arms.earth_admittance)))) == 3
        input = coaxial_input(mixed)
        (; cables) = input
        buffers = Engine.initialize_buffers(arms, mixed, input)
        # The computation refuses this formulation below, so the state is built without its
        # checks.
        state = Engine.Computation(mixed, input, arms, buffers,
            LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(arms)))
        (; media) = state
        f = first(mixed.frequencies)
        s = complex(0.0, 2π * f)
        Engine.stepfrequency!(state, f, media)
        γ² = map(medium -> medium.γ², media)
        sample = (; f, media, Γ = zero(s), κ = (sqrt(γ²[1]), sqrt(γ²[2])))
        Engine.evaluate!(arms, buffers, cables, sample, s)
        Pg = zeros(ComplexF64, 2, 2)
        Engine.potential!(arms, Pg, buffers, cables, sample, s)
        @test Pg[1, 1] ==
              arms.earth_admittance.air(Val(:P), 1, 1, buffers, cables, sample, s)
        @test Pg[2, 2] == buffers.martins2026.Pg[2, 2]
        @test Pg[1, 2] == Pg[2, 1] == complex(1.0e10)
        JET.@test_opt target_modules=(LineCableModels,) Engine.potential!(
            arms, Pg, buffers, cables, sample, s)

        @test_throws "treats no pair of a target conductor in the air and a source in the earth" compute(
            mixed, arms)
        closed = CoaxialFormulation(earth_impedance = (air = :gary1976, earth = :saad1996))
        places = CoaxialFormulation(earth_impedance = (
            air = :gary1976, earth = :saad1996, mixed = :lucca1994))
        @test compute(mixed, closed) isa Engine.LineParameters
        # The loop of the steps of each does not allocate after a first computation.
        for formulation in (CoaxialFormulation(), closed, places)
            nf = length(mixed.frequencies)
            options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = false)
            state = Engine.init(mixed, formulation, options)
            Engine.solve!(state)
            state.k = 0
            @test only(map(
                s -> @allocated(while s.k < nf
                    LineCableModels.Engine.step!(s)
                end), (state,))) == 0
        end
    end

    @testset "one frequency at a point" begin
        insulated = Dict(REFERENCES)["two_insulated_wires"]
        k = lastindex(insulated.frequencies)
        f = insulated.frequencies[k]
        s = complex(0.0, 2π * f)
        Γ = 1.01im * 2π * f / 299792458
        formulation = CoaxialFormulation()
        options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation))
        scan = compute(insulated, formulation)
        prescribed = compute(insulated,
            CoaxialFormulation(; earth_impedance = :martins2026 => (; Γ),
                earth_admittance = :martins2026 => (; Γ)))
        state = Engine.init(insulated, formulation, options)
        (; buffers) = state
        (; cables) = state.input
        media = formulation.equivalent_earth(
            insulated.earth, formulation.earth_properties, f)
        m = length(buffers.kron.kept)
        Z = Matrix{ComplexF64}(undef, m, m)
        Y = similar(Z)
        # At the sample of the prescribed wave, the matrices are the slice of the scan. The
        # sample of another frequency than that of the state computes the frequency first.
        principal = (; f, media, Γ = zero(s), κ = ())
        state(Z, Y, principal)
        @test state.f == f
        @test Z == scan.Z[:, :, k] && Y == scan.Y[:, :, k]
        # A second sample of the frequency, with the principal roots at its Γx.
        γ² = map(medium -> medium.γ², media)
        point = (sqrt(γ²[1] - Γ^2), sqrt(γ²[2] - Γ^2))
        sample = (; f, media, Γ, κ = point)
        state(Z, Y, sample)
        @test Z == prescribed.Z[:, :, k] && Y == prescribed.Y[:, :, k]
        @test Z != scan.Z[:, :, k]
        # At that sample, the modal matrix of a line without reductions under one earth formula
        # is the cable-internal term plus the formula's earth-return term. It equals
        # `Z − Γx² Y⁻¹` of the pair, and a second call allocates 0 bytes.
        M = similar(Z)
        Engine.modal!(state, M, sample)
        @test isapprox(M, Z - Γ^2 * inv(Y); rtol = 1e-12)
        @test only(map((c, m, x) -> @allocated(LineCableModels.Engine.modal!(c, m, x)),
            (state,), (M,), (sample,))) == 0
        # The method with two destinations writes the same matrix and its derivative in Γx. A
        # central difference of step Γx/10³ gives the same derivative, to the square of that
        # step.
        ∂M = similar(M)
        # It reads `rtol` of the options of a formulation with modes. Its state is at no
        # frequency before the call.
        modes = CoaxialFormulation(; modes = :fan2009)
        modal = Engine.init(insulated, modes,
            LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(modes)))
        @test Engine.modal!(modal, similar(M), ∂M, sample) == M
        # Each evaluation allocates 0 bytes: the frequency, the sample at a point, and the
        # modal matrix with its derivative.
        @test only(map(
            (c, f, m) -> @allocated(LineCableModels.Engine.stepfrequency!(c, f, m)),
            (modal,), (f,), (media,))) == 0
        @test only(map((c, w, κ) -> @allocated(LineCableModels.Engine.atsheet(c, w, κ)),
            (modal,), (Γ^2,), (point,))) == 0
        @test only(map(
            (c, m, d, x) -> @allocated(LineCableModels.Engine.modal!(c, m, d, x)),
            (modal,), (similar(M),), (similar(∂M),), (sample,))) == 0
        wide = map((Γ + Γ / 1000, Γ - Γ / 1000)) do at
            return Engine.modal!(state, similar(M),
                (; f, media, Γ = at, κ = (sqrt(γ²[1] - at^2), sqrt(γ²[2] - at^2))))
        end
        @test isapprox(∂M, (wide[1] - wide[2]) / (Γ / 500); rtol = 1e-5)
        # The term of `:martins2026` is `K̃ T⁻¹`. Its entries give the same as `Z − (Γx²/s) P`.
        formula = formulation.earth_impedance.air
        term = Engine.modal!(formula, similar(buffers.Zg), buffers, cables, sample, s)
        Engine.evaluate!(formula, buffers, cables, sample, s)
        entries = [formula(Val(:Z), i, j, buffers, cables, sample, s) -
                   Γ^2 / s * formula(Val(:P), i, j, buffers, cables, sample, s)
                   for i in axes(term, 1), j in axes(term, 2)]
        @test isapprox(term, entries; rtol = 1e-12)
        # Another formula in every earth slot gives its term from its two entries, and a line
        # with formulas of several identifiers or with the ideal transposition takes the pair.
        # A second call allocates 0 bytes on each.
        for other in (
            CoaxialFormulation(; earth_impedance = :xue2018 => (; Γ),
                earth_admittance = :xue2018 => (; Γ)),
            CoaxialFormulation(; earth_impedance = :xue2018 => (; Γ),
                earth_admittance = :papadopoulos2010),
            CoaxialFormulation(; transposition = true))
            other_state = Engine.init(insulated, other, options)
            other_state(Z, Y, sample)
            Engine.modal!(other_state, M, sample)
            @test isapprox(M, Z - Γ^2 * inv(Y); rtol = 1e-12)
            @test only(map((c, m, x) -> @allocated(LineCableModels.Engine.modal!(c, m, x)),
                (other_state,), (M,), (sample,))) == 0
        end
        # The matrices inside the cables are as the frequency has them, and the first sample
        # gives the first matrices again.
        state(Z, Y, principal)
        @test Z == scan.Z[:, :, k] && Y == scan.Y[:, :, k]
        # The arguments pass through an anonymous function, where their types are concrete.
        @test only(map((c, z, y, x) -> @allocated(c(z, y, x)),
            (state,), (Z,), (Y,), (principal,))) == 0
        @test only(map((c, z, y, x) -> @allocated(c(z, y, x)),
            (state,), (Z,), (Y,), (sample,))) == 0
        JET.@test_opt target_modules=(LineCableModels,) state(Z, Y, principal)
        JET.@test_opt target_modules=(LineCableModels,) state(Z, Y, sample)
    end

    # What it guards: `integrate` skips a term of the integrand whose geometric weight is zero.
    #
    # How it fails: `computing.md` shows a prescribed Γ that is one number at every frequency.
    # Such a Γ puts a breakpoint of the potential integrals at |Γ| σ / (ω ε₀), with σ the
    # conductivity of the earth. Here that is 1.8e8 1/m. The quadrature then evaluates J₀(r λ) at
    # |r λ| = 3.6e9, where the weight is zero, and SpecialFunctions refuses an argument above
    # about 1e9. Without the skip, a bare wire in the air stops at 3 Hz and below with
    # "AmosException with id 4: input argument magnitude too large". It does not stop with Γ = 0
    # or with the Γ of the air.
    #
    # History: no commit had the fault. The skip came with the first integrals of this form, in
    # 7eb4ed19b. A review of 053a53ea0 took it out, and every other test of the engine passed.
    #
    # The targets come from 256-bit arithmetic without the code of the package. It integrates the
    # equations of `:martins2026` for one wire on the real axis. Z loses digits: its two terms in
    # Γ are 1e9 times larger than their sum.
    @testset "a prescribed wavenumber at a low frequency" begin
        bare = Dict(REFERENCES)["one_bare_wire"]
        earth = :martins2026 => (Γ = 1e-3im,)
        result = compute(
            LineParametersProblem(bare.system, bare.earth; frequencies = [1.0]),
            CoaxialFormulation(; earth_impedance = earth, earth_admittance = earth))
        @test isapprox(only(result.Z),
            complex(3.972221966599642e-6, 1.1104157055219582e-5); rtol = 1e-5)
        @test isapprox(only(result.Y),
            complex(1.843642721416306e-22, 5.6805138527898983e-11); rtol = 1e-10)
    end
end

# Two cables 1 m apart at the height y, of one design, over an earth of 10 Ω·m, scanned from 10 Hz
# to 1 MHz.
function bounded_pair(design, y, connections; id, mu_r = 1.0, temperature = 20.0)
    system = build(CableSystem, [design, design], [Placement(0.0, y), Placement(1.0, y)];
        connections, id, line_length = 1.0)
    return LineParametersProblem(system, homogeneous(; rho = 10.0, mu_r); temperature,
        frequencies = 10.0 .^ range(1, 6; length = 11))
end

@testset "the domain of each formula and the check that reads it" begin
    Engine = LineCableModels.Engine
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    wire = build(CableDesign, "cable",
        Terminal(:core, Solid(:core_metal, Circular(0.01), copper)))
    core = Terminal(:core, Solid(:core_metal, Circular(5.0e-3), copper))
    sheath = Terminal(:sheath, Solid(:sheath_copper, Tubular(10.0e-3, 20.0e-3), copper))
    tube = build(CableDesign, "coaxial", core,
        Solid(:core_insulation, offset(core, 5.0e-3), polymer), sheath,
        Solid(:sheath_jacket, offset(sheath, 3.0e-3), polymer))
    wires = [[:core => 1], [:core => 2]]
    sheathed = [[:core => 1, :sheath => 0], [:core => 2, :sheath => 0]]

    @testset "one warning for each quantity outside a formula's domain" begin
        @test_logs (:warn,
            "the formula :alipio2014 holds for frequencies in 100.0 .. 4.0e6; " *
            "the computation has frequencies in 10.0 .. 1.0e6") compute(
            bounded_pair(wire, 1.0, wires; id = "overhead"),
            CoaxialFormulation(earth_properties = :alipio2014))
        carson = CoaxialFormulation(
            earth_impedance = :carson1926, earth_admittance = :ideal)
        @test_logs (:warn,
            "the formula :carson1926 holds for mu_r_earth in 1.0 .. 1.0; " *
            "the computation has mu_r_earth in 300.0 .. 300.0") compute(
            bounded_pair(wire, 1.0, wires; id = "overhead", mu_r = 300.0), carson)
        @test_logs (:warn,
            r"^the formula :wedepohl1973 holds for mD in 0\.0 \.\. 0\.25; the computation has mD in 2\.8099\d*e-5 \.\. 0\.8885\d*$") compute(
            bounded_pair(wire, -1.0, wires; id = "buried"),
            CoaxialFormulation(earth_impedance = (earth = :wedepohl1973,)))
        @test_logs (:warn,
            "the formula :wedepohl1973 holds for wall in 0.0 .. 0.125; " *
            "the computation has wall in 0.33333333333333337 .. 0.33333333333333337") compute(
            bounded_pair(tube, 1.0, sheathed; id = "tube"),
            CoaxialFormulation(internal_impedance = :wedepohl1973))
        @test_logs (:warn,
            "the formula :linear holds for Δθ in 0.0 .. 150.0; " *
            "the computation has Δθ in 180.0 .. 180.0") compute(
            bounded_pair(wire, 1.0, wires; id = "hot", temperature = 200.0), CoaxialFormulation())
        hot = bounded_pair(wire, 1.0, wires; id = "hot", temperature = 200.0)
        finite = FEM(earth_properties = :alipio2014)
        @test_logs (:warn,
            "the formula :linear holds for Δθ in 0.0 .. 150.0; " *
            "the computation has Δθ in 180.0 .. 180.0") (:warn,
            "the formula :alipio2014 holds for frequencies in 100.0 .. 4.0e6; " *
            "the computation has frequencies in 10.0 .. 1.0e6") LineCableModels.validate(
            Engine.domain(hot, finite.options), finite)
    end

    @testset "the domain of a sector cable takes its tube radius" begin
        problem = Dict(REFERENCES)["one_insulated_sector"]
        input = coaxial_input(problem)
        presented = Engine.domain(input, problem).mD
        deepest = last(problem.earth.layers)
        m_low,
        m_high = map(f -> sqrt(2π * f * LineCableModels.μ₀ * deepest.mu_r / deepest.rho),
            (first(problem.frequencies), last(problem.frequencies)))
        @test isapprox(minimum(presented), m_low * input.cables[1].radius; rtol = 1.0e-12)
        @test isapprox(maximum(presented), m_high * input.cables[1].radius; rtol = 1.0e-12)
        radius = LineCableModels.far(boundary(first(problem.system.designs)))
        @test minimum(presented) < m_low * radius
        @test maximum(presented) < m_high * radius
    end

    # No reference is outside the range of a default formula. The three sector cores have circles in their place for
    # the impedances, and that is the one warning.
    @testset "no warning on the references with the default formulations" begin
        for (case, problem) in REFERENCES
            warned = case == "three_insulated_sectors" ?
                     ((:warn,
                r"computes the impedances of the cable .* with circles in the place of :a, :b, :c$"),) :
                     ()
            @test_logs warned... compute(problem, CoaxialFormulation())
            @test_logs LineCableModels.validate(Engine.domain(problem, FEM().options), FEM())
        end
    end

    @testset "a negative equivalent resistivity warns once and computes" begin
        reference = Dict(REFERENCES)["two_insulated_wires"]
        air = first(reference.earth.layers)
        stratifications = (
            (EarthLayer(100.0, 10.0, 1.0, 5.0), EarthLayer(500.0, 20.0, 1.0, 10.0),
                EarthLayer(50.0, 5.0, 1.0)),
            (EarthLayer(1000.0, 5.0, 1.0, 2.0), EarthLayer(100.0, 15.0, 1.0)),
            (EarthLayer(50.0, 4.0, 1.0, 1.0), EarthLayer(2000.0, 30.0, 1.0, 20.0),
                EarthLayer(10.0, 60.0, 1.0, 3.0), EarthLayer(300.0, 8.0, 1.0)))
        formulation = CoaxialFormulation(equivalent_earth = :xue2021)
        problems = [LineParametersProblem(reference.system, EarthModel((air, layers...));
                        frequencies = [1.0e6]) for layers in stratifications]
        @test_logs compute(problems[1], formulation)
        @test_logs compute(problems[2], formulation)
        # The scan frequencies about 1 MHz where the equivalent resistivity is negative.
        buried = LineParametersProblem(reference.system,
            EarthModel((air, stratifications[3]...));
            frequencies = [912010.8393559096, 1.0e6, 1.096478196143185e6])
        result = @test_logs (:warn,
            r"the equivalent earth of :xue2021 has a resistivity that is not positive at 3 of 3 frequencies") compute(
            buried, formulation)
        @test all(isfinite, result.Z)
        @test all(isfinite, result.Y)
    end

    @testset "every declared key is a quantity that the computations present" begin
        reference = Dict(REFERENCES)["coaxial_circular_strands"]
        coaxial = CoaxialFormulation()
        presented = keys(merge(Engine.domain(reference, coaxial.options),
            Engine.domain(coaxial_input(reference), reference)))
        # The families of the slots, read from the formulas of the formulation.
        for family in unique(map(parentmodule ∘ typeof, coaxial.formulas)),
            id in family.FORMULAS

            @test keys(Engine.domain(family.Formula(Val(id)))) ⊆ presented
        end
        fem = FEM()
        presented = keys(Engine.domain(reference, fem.options))
        for family in unique(map(parentmodule ∘ typeof, fem.formulas)),
            id in family.FORMULAS

            @test keys(Engine.domain(family.Formula(Val(id)))) ⊆ presented
        end
    end

    @testset "the check and its readers are inferred, with no runtime dispatch" begin
        problem = Dict(REFERENCES)["coaxial_circular_strands"]
        formulation = CoaxialFormulation()
        input = coaxial_input(problem)
        given = @inferred Engine.domain(problem, formulation.options)
        tubes = @inferred Engine.domain(input, problem)
        presented = merge(given, tubes)
        @test (@inferred LineCableModels.validate(presented, formulation)) === presented
        JET.@test_opt target_modules=(LineCableModels,) Engine.domain(problem, formulation.options)
        JET.@test_opt target_modules=(LineCableModels,) Engine.domain(input, problem)
        JET.@test_opt target_modules=(LineCableModels,) LineCableModels.validate(presented, formulation)
        finite = FEM()
        given = @inferred Engine.domain(problem, finite.options)
        @test (@inferred LineCableModels.validate(given, finite)) === given
        JET.@test_opt target_modules=(LineCableModels,) Engine.domain(problem, finite.options)
        JET.@test_opt target_modules=(LineCableModels,) LineCableModels.validate(given, finite)
    end
end
