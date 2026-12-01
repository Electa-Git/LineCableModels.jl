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
        # So does a path with a knee: straight from the origin to λ₀, then along ζ. The knee is
        # a point of the quadrature.
        knee, step = cis(1.1) / height, cis(0.2) / height
        @test isapprox(
            first(integrate(
                Engine.SommerfeldIntegral(still, separation, laid.terms, (knee, step),
                    laid.branch_points, laid.poles, laid.breakpoints),
                tight.method, tight, buffers)),
            height / (height^2 + separation^2); rtol = 1e-12)
        @test issorted(points) && allunique(points) && 1.0 in points
        @test abs(knee) / abs(step) in points
    end
    # The term 1 / (a₁ + a₂) over a unit distance in each medium has the roots of both media.
    # The branch point jκ₁ lies in the first quadrant, far from the origin.
    κ₁ = 40.0 * cis(-π / 4)
    sum_of_roots = (c = exp(κ₁), d = ((1, 1),), h = (1.0, 1.0))
    # With both wavenumbers on their principal roots the path is a ray. A path with a knee
    # gives the same value, with each root in its other form.
    principal = 0.7 * cis(deg2rad(30.0))
    ray = Engine.SommerfeldIntegral((κ₁, principal), 1.0, sum_of_roots)
    @test iszero(first(ray.path))
    @test angle(-im * principal) < angle(last(ray.path)) < angle(im * κ₁)
    straight = first(integrate(ray, tight.method, tight, buffers))
    bent = Engine.SommerfeldIntegral((κ₁, principal), 1.0, ray.terms,
        (5.0 * cis(deg2rad(68.0)), 40.0 * cis(deg2rad(20.0))),
        ray.branch_points, ray.poles, ray.breakpoints)
    @test isapprox(first(integrate(bent, tight.method, tight, buffers)), straight; rtol = 1e-10)
    # A wavenumber of the second medium off its principal root brings −jκ₂ into the first
    # quadrant. While jκ₁ lies above −jκ₂ a ray passes between them, and a path with a knee
    # gives the same value.
    κ₂ = 0.7 * cis(deg2rad(120.0))
    between = Engine.SommerfeldIntegral((κ₁, κ₂), 1.0, sum_of_roots)
    @test iszero(first(between.path))
    @test angle(-im * κ₂) < angle(last(between.path)) < angle(im * κ₁)
    @test isapprox(
        first(integrate(
            Engine.SommerfeldIntegral((κ₁, κ₂), 1.0, between.terms,
                (5.0 * cis(deg2rad(68.0)), 40.0 * cis(deg2rad(20.0))),
                between.branch_points, between.poles, between.breakpoints),
            tight.method, tight, buffers)),
        first(integrate(between, tight.method, tight, buffers)); rtol = 1e-10)
    # Once −jκ₂ lies above the direction of jκ₁ no ray does, and the path has a knee. It
    # leaves the origin above −jκ₂, turns between the two branch points and runs below jκ₁.
    # Another path of that kind gives the same value.
    above = 0.7 * cis(deg2rad(137.0))
    kneed = Engine.SommerfeldIntegral((κ₁, above), 1.0, sum_of_roots)
    knee, step = kneed.path
    @test angle(knee) > angle(-im * above) > angle(im * κ₁)
    @test abs(above) < abs(knee) < abs(κ₁)
    @test angle(step) < angle(im * κ₁ - knee)
    @test 2.0 * cos(angle(step)) - 1.0 * abs(sin(angle(step))) > 0
    value = first(integrate(kneed, tight.method, tight, buffers))
    @test abs(knee) / abs(step) in points
    other = Engine.SommerfeldIntegral((κ₁, above), 1.0, kneed.terms,
        (3.0 * cis(deg2rad(75.0)), 40.0 * cis(deg2rad(10.0))),
        kneed.branch_points, kneed.poles, kneed.breakpoints)
    @test isapprox(first(integrate(other, tight.method, tight, buffers)), value; rtol = 1e-10)
    # The integral has two media, and a third wavenumber has no place in it.
    @test_throws MethodError Engine.SommerfeldIntegral((κ₁, κ₂, κ₂), 1.0, sum_of_roots)
    # Neither a ray nor a path with a knee lies between the limits. Here the path has no point
    # to pass above.
    @test_throws "no spectral ray lies between the branch points" Engine.SommerfeldIntegral(
        (cis(deg2rad(-170.0)), cis(deg2rad(-30.0))), 1.0, sum_of_roots)
    # The point to pass below lies nearer the origin than the point to pass above.
    @test_throws "no knee of the spectral path lies between the branch points" Engine.SommerfeldIntegral(
        (0.5 * cis(-π / 4), above), 1.0, sum_of_roots)
    # The point to pass below lies under the limit of the geometric weight from the knee.
    @test_throws "no spectral path with a knee lies below the branch points" Engine.SommerfeldIntegral(
        (40.0 * cis(deg2rad(-85.0)), above), 1.0, (d = ((1, 1),), h = (0.05, 0.05)))
    # The larger wavenumber off its principal root. The leg to the knee passes above −jκ₁ at
    # 85°, out to 160. Along it the geometric weight grows by e^131.
    @test_throws "grows along the leg to the knee" integrate(
        Engine.SommerfeldIntegral((40.0 * cis(deg2rad(170.0)), principal), 1.0, sum_of_roots),
        tight.method, tight, buffers)
    # With wavenumbers of nearly one modulus, the path with a knee crosses the circle of the
    # smaller. There the roots of the disk and of the far end differ.
    @test_throws "crosses the circle" Engine.SommerfeldIntegral(
        (0.75 * cis(deg2rad(-40.0)), 0.7 * cis(deg2rad(150.0))), 1.0, sum_of_roots)
    # Off the principal roots a pole is a zero of a factor on the roots that `integrate` writes.
    # There the factor a₂(p) a₁ - a₁(p) a₂ vanishes at p and not at -p. The path with a knee
    # passes below p.
    p = 20.0 * cis(deg2rad(10.0))
    at_p = (κ₁ * sqrt(1 + p^2 / κ₁^2), p * sqrt(1 + above^2 / p^2))
    poled = Engine.SommerfeldIntegral(
        (κ₁, above), 1.0, (d = ((at_p[2], -at_p[1]),), h = (1.0, 1.0)))
    @test isapprox(first(poled.poles), p; rtol = 1e-12)
    @test iszero(last(poled.poles))
    @test !iszero(first(poled.path))
    @test angle(last(poled.path)) < angle(p - first(poled.path))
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
