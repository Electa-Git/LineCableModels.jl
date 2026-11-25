@testset "Engine spectral tools" begin
    Engine = LineCableModels.Engine
    integrate = Engine.integrate
    select = LineCableModels.select
    section = select(integrate => :quad, integrate => :quad)
    @test section == (method = Val(:quad), rtol = 1e-8, atol = 0.0, maxevals = 10^7)
    @test select(integrate => :quad, (method = :quad, rtol = 1e-10)) ==
          (method = Val(:quad), rtol = 1e-10, atol = 0.0, maxevals = 10^7)
    @test_throws ArgumentError select(integrate => :quad, (method = :simpson,))
    @test_throws ArgumentError select(integrate => :quad, (tolerance = 1e-6,))
    # The lift checks the section it builds: two zero tolerances target nothing.
    @test_throws ArgumentError("at least one integration tolerance must be positive") select(
        integrate => :quad, (rtol = 0.0,))
    untargeted = (method = Val(:quad), rtol = 0.0, atol = 0.0, maxevals = 10^7)
    @test_throws ArgumentError LineCableModels.validate(untargeted, integrate, Val(:quad))
    # A formula with an integration section has no check of its own: its lift checks it.
    @testset "the integration section of $id" for id in (:carson1926, :pollaczek1926,
        :papadopoulos2010, :wise1934, :wise1948, :xue2018, :martins2026)
        @test_throws ArgumentError("at least one integration tolerance must be positive") Engine.EarthReturn.Formula(
            Val(id); integral = (rtol = 0.0,))
    end
    buffers = Engine.initialize_buffers(Engine.SommerfeldIntegral, Val(:quad), Float64, (;))
    # On the real axis the path is the identity, and the test gives the breakpoints. With zero
    # wavenumbers the term a₁ / a₁ over a unit height is exp(-λ).
    still = (complex(0.0), complex(0.0))
    unit = ((n = (1, 0), d = ((1, 0),), h = (1.0, 0.0)),)
    axis = (complex(0.0), complex(1.0))
    decay = Engine.SommerfeldIntegral(still, 0.0, unit, axis, (), (), (0.5, 2.0))
    points = buffers.integral.points
    value, estimate = integrate(decay, section.method, section, buffers)
    @test isapprox(value, 1; rtol = 1e-8)
    @test estimate <= 1e-8 * abs(value)
    @test_logs (:warn, r"estimated error above the requested target") integrate(
        Engine.SommerfeldIntegral(still, 0.0, unit, axis, (), (), ()),
        section.method, select(integrate => :quad, (rtol = 1e-15, maxevals = 10)), buffers)
    @test_throws DomainError integrate(
        Engine.SommerfeldIntegral(still, 0.0, unit, axis, (), (), (-1.0,)),
        section.method, section, buffers)

    # Along the path, the geometric factor of a buried and of an overhead pair integrates to
    # h / (h² + y²), the value on the real axis. The wavenumbers of air and of the earth are
    # those of 0.1 Ω·m at 1 kHz. They lay the path, and zero wavenumbers leave the factor alone.
    wavenumbers = (complex(0.0, 2.0958450213811722e-5),
        complex(0.198691764763236, 0.19869176586860801))
    tight = select(integrate => :quad, (rtol = 1e-13,))
    for (height, separation) in ((2.0, 1.0), (11.0, 1.0))
        laid = Engine.SommerfeldIntegral(
            wavenumbers, separation, (n = (1, 0), d = ((1, 0),), h = (height, 0.0)))
        factor = Engine.SommerfeldIntegral(still, separation, laid.terms, laid.path,
            laid.branch_points, laid.poles, laid.breakpoints)
        @test 0 < angle(last(factor.path)) <= π / 6
        @test height * cos(angle(last(factor.path))) -
              separation * sin(angle(last(factor.path))) > 0
        @test isapprox(first(integrate(factor, tight.method, tight, buffers)),
            height / (height^2 + separation^2); rtol = 1e-12)
        @test issorted(points) && allunique(points) && first(points) >= 0 && 1.0 in points
    end
    # The path passes below a pole in the first quadrant: the factor a₂(p) a₁ - a₁(p) a₂
    # vanishes at p. A zero pole is no pole.
    roots = map(k -> sqrt(complex(2.0, 0.5)^2 + k^2), wavenumbers)
    below = Engine.SommerfeldIntegral(
        wavenumbers, 1.0, (d = ((roots[2], -roots[1]),), h = (2.0, 0.0)))
    pole = first(below.poles)
    @test angle(last(below.path)) <= angle(pole) / 2
    path = last(Engine.SommerfeldIntegral(
        wavenumbers, 1.0, (d = (), h = (2.0, 0.0))).path)
    zeroed = Engine.SommerfeldIntegral(
        wavenumbers, 1.0, (d = ((1, 1),), h = (2.0, 0.0)))
    integrate(
        Engine.SommerfeldIntegral(wavenumbers, 1.0, zeroed.terms, zeroed.path,
            zeroed.branch_points, (), zeroed.breakpoints),
        section.method, section, buffers)
    written = copy(points)
    @test last(zeroed.path) == path
    integrate(zeroed, section.method, section, buffers)
    @test points == written
    @test_throws DomainError Engine.SommerfeldIntegral(
        wavenumbers, 1.0, (d = ((1, 1),), h = (0.0, 0.0)))
    # After the first calls above, the constructor and the quadrature do not allocate.
    @test (@allocated LineCableModels.SommerfeldIntegral(
        wavenumbers, 1.0, (d = ((1, 1),), h = (2.0, 0.0)))) == 0
    @test (@allocated LineCableModels.integrate(decay, section.method, section, buffers)) ==
          0
end
