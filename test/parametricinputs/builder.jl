@testset "Inputs declared in a block" begin
    (; ParametricBuilder, points) = LineCableModels.ParametricInputs
    computed(study) = map(study.build, points(study.inputs, Combinatorial()))

    # An assignment in an inner function sets the variable of the outer one. A variable changed
    # at one point of a study then had the changed value at the next points.
    @testset "variables of the block" begin
        a = 1
        @test 3 == @parametric begin
            a = 2
            a + 1
        end
        @test a == 1
        for line in
            ("a = n", "a += n", "a::Int = n", "(a, b) = (n, n)", "(; a) = (; a = n)",
            "a(x) = x + n", "function a(x); x + n; end", "if n > 1; a = n; end",
            "for k in 1:n; a = k; end", "foreach(k -> a = k, 1:n)", "n > 1 && (a = n)",
            "try; a = n; catch; end", "let; a = n; end", "@views a = n")
            unchanged = @eval let a = 1
                study = @parametric begin
                    n in [1, 2]
                    $(Meta.parse(line))
                    n
                end
                try
                    $computed(study)
                catch error
                    # Where the line reads `a` first, as `a += n`.
                    error isa UndefVarError && error.var === :a || rethrow()
                end
                a
            end
            @test unchanged === 1
        end
        # A field, a keyword and the variable of a loop leave the outer variable readable.
        study = @parametric begin
            n in [1, 2]
            pair = (a = 5, b = n)
            range(0, 1; length = 2)
            sum(a for a in 1:3)
            for a in 1:3
            end
            a + pair.b
        end
        @test computed(study) == [2, 3]
    end

    @testset "places of a declaration" begin
        study = @parametric begin
            a in [1, 2]
            b = 3.0 in limits(2, 4)
            pair = (; c = 5.0 in percent(-10, 10))
            range(0, 10; length in (3, 5)) => (; a, b, pair...)
        end
        @test study isa ParametricBuilder
        @test keys(study.inputs) == (:a, :b, :c, :length)
        @test study.build((a = 1, b = 3.0, c = 5.0, length = 3)) ==
              (range(0, 10; length = 3) => (a = 1, b = 3.0, c = 5.0))
        # The call of a function, where `in` gives a keyword without the semicolon too.
        case(scale; x, y) = scale * (x + y)
        study = @parametric case(10, x in 1:3, y = 2.0 in limits(1, 3))
        @test computed(study) == [30, 40, 50]
        # An argument of a macro.
        study = @parametric begin
            design = @design "wire" begin
                @terminal :core begin
                    core(Material(:conductor; electric = (; rho = 1.7241e-8)); r = 1.0e-2)
                end
            end
            @trefoil design (0.0, -1.0) spacing in [0.1, 0.2] core = 1:3
        end
        placed = study.build((spacing = 0.2,))
        @test hypot(placed[1].first.first.x - placed[2].first.first.x,
            placed[1].first.first.y - placed[2].first.first.y) ≈ 0.2
    end

    # Each of these tests was read as an input: the study then stopped with a `TypeError` or a
    # `MethodError`, and the one of `@show` returned two results without a message.
    @testset "a test of membership" begin
        layout, grounded = :flat, (1, 3)
        @test (false, [0, 2, 0]) == @parametric begin
            @assert layout in (:flat, :trefoil)
            (!(layout in (:flat, :trefoil)), [ifelse(k in grounded, 0, k) for k in 1:3])
        end
        @test 3 == @parametric begin
            phase = 3
            @views phase in (1, 2)
            phase
        end
        formulation = @formulation begin
            modes = layout in (:bipole, :single) ? :fan2009 : ()
        end
        @test formulation === CoaxialFormulation()
        # A function of the package takes the input, here by the name of its module.
        study = @parametric begin
            layer = LineCableModels.EarthLayer(electric = (; rho = 100.0), thickness in [
                1.0, 2.0])
            layer.thickness
        end
        @test computed(study) == [1.0, 2.0]
    end

    # The names in parentheses declared nothing, and the values set before the block were taken.
    @testset "inputs that change together" begin
        spacing, depth = 5.0, 5.0
        study = @parametric begin
            (spacing, depth) in [(0.1, 1.0), (0.2, 1.5)]
            n in (1, 2, 3)
            electric = (; (rho, eps_r) in zip([10.0, 100.0], [30.0, 10.0]))
            (spacing, depth, n, electric)
        end
        @test keys(study.inputs) == (:spacing, :depth, :n, :rho, :eps_r)
        results = computed(study)
        @test size(results) == (2, 3, 2)
        @test results[2, 3, 1] == (0.2, 1.5, 3, (rho = 10.0, eps_r = 30.0))
        @test sprint(show, MIME"text/plain"(), study) == """
        ParametricBuilder with 5 inputs
          (spacing, depth) in [(0.1, 1.0), (0.2, 1.5)]
          n                in [1, 2, 3]
          (rho, eps_r)     in [(10.0, 30.0), (100.0, 10.0)]"""
        case(; rho, depth) = rho * depth
        study = @parametric case((rho, depth) in [(10.0, 1.0), (100.0, 1.5)])
        @test computed(study) == [10.0, 150.0]
        # The list of each input in place of the tuple of each point.
        @test_throws "one tuple of 2 values at each point" @parametric begin
            (rho, depth) in ([10.0, 100.0], [1.0, 1.5])
            rho * depth
        end
    end

    @testset "values from outside the block" begin
        rho = 50.0
        study = @parametric begin
            rho = rho in percent(-10, 10)
            2rho
        end
        @test only(points(study.inputs, Combinatorial())) == (rho = 50.0,)
        study.build((rho = 1.0,))
        @test rho == 50.0
        # The list is evaluated once, so a study has the same values at each point.
        count = Ref(0)
        study = @parametric begin
            n in [count[] += 1]
            n
        end
        @test (study.build((n = 1,)), study.build((n = 1,)), count[]) == (1, 1, 1)
        message = "use `a`, which is set in the block"
        @test_throws message @macroexpand @parametric begin
            a = 1
            b = 2 in limits(a, 3)
        end
        @test_throws message @macroexpand @parametric begin
            a in [1, 2]
            b in [a, 3]
        end
        @test_throws message @macroexpand @parametric begin
            (a, c) = (1, 2)
            f(; b in [a, 3])
        end
        @test_throws message @macroexpand @parametric begin
            a = 1
            f(a = a in limits(0, 3))
        end
    end

    # HarmonicPowerModels exports a function `limits` too. With both packages loaded, a block with
    # limits stopped with an `UndefVarError`. In a list, the two names are those of the user.
    @testset "names that another package exports" begin
        inputs = include_string(Module(), """
            module Other
            export limits, percent
            limits(network) = network
            percent(network) = network
            end
            using LineCableModels, .Other
            study = @parametric begin
                t = 8.0 in percent(-5, 10)
                sqrt(rho = 100.0 in limits(10, 1000))
            end
            study.inputs
            """)
        t, rho = (grid.values for grid in inputs.grids)
        @test (t.lower, t.upper, rho.lower, rho.upper) == (7.6, 8.8, 10.0, 1000.0)
        percent(x) = x / 100
        limits = (10.0, 1000.0)
        study = @parametric begin
            t in 8.0 .* (1 .+ percent.([-5, 10]))
            rho in limits
            (t, rho)
        end
        @test computed(study) == [(7.6, 10.0) (7.6, 1000.0); (8.8, 10.0) (8.8, 1000.0)]
    end

    @testset "mistakes in a declaration" begin
        @test_throws "two inputs have the name `t`" @macroexpand @parametric f(
            g(; t in [1, 2]), g(t = 1 in limits(0, 2)))
        @test_throws "needs its nominal value" @parametric begin
            t in limits(1, 2)
            t
        end
        @test_throws "takes limits after `in`" @parametric begin
            t = 1.0 in [1, 2]
            t
        end
        # Without `@parametric`, and where an input has no name.
        @test_throws "to an input with a name" (t = 1.0 in limits(1, 2);)
        @test_throws "to an input with a name" @parametric sqrt(1.0 in limits(1, 2))
        @test_throws "must lie between its limits" @parametric sqrt(-1.0 in limits(1, 2))
    end

    @testset "display of the inputs" begin
        study = @parametric begin
            rho = 100.0 in limits(10, 1000; scale = :log)
            n in [6, 12]
            rho * n
        end
        @test sprint(show, MIME"text/plain"(), study) == """
        ParametricBuilder with 2 inputs
          rho = 100.0 in limits(10.0, 1000.0; scale = :log)
          n   in [6, 12]"""
    end
end
