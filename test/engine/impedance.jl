# The targets come from the schelkunoff1934 and ametani1980 formulas of commit 989af96c of
# this repository, with s = j 2π f. They are the equivalent tubes
# and the dielectric layers of the coaxial references.
using SpecialFunctions: besseli, besselk, besselkx
using IntervalArithmetic: interval, in_interval, inf, sup

@testset "Engine impedances" begin
    Engine = LineCableModels.Engine
    schelkunoff = Engine.InternalImpedance.Formula(Val(:schelkunoff1934))
    ametani = Engine.InsulationImpedance.Formula(Val(:ametani1980))
    μ₀ = Engine.μ₀
    # The radii in m, the resistivity in Ω·m and the relative permeability of each tube, and the
    # radii and the relative permeability of each layer.
    tubes = Dict("core" => (0.0, 10.5e-3, 2.3580693965940444e-8, 1.0588802203492307),
        "sheath" => (20.5e-3, 21.5e-3, 1.7241e-8, 1.0),
        "armour" => (24.5e-3, 28.5e-3, 2.4270115498150639e-7, 5.8715848278702119))
    layers = Dict("insulation" => (10.5e-3, 20.5e-3, 1.416791518882097),
        "bedding" => (21.5e-3, 24.5e-3, 1.0),
        "jacket" => (28.5e-3, 32.5e-3, 1.1305521523424971))
    # Each row gives the tube, the frequency in Hz and the three impedances in Ω/m.
    surfaces = [
        ("core", 0.1, complex(0.0, 0.0),
            complex(6.808134793446447e-05, 3.3265701889145045e-08),
            complex(0.0, 0.0)),
        ("sheath", 0.1, complex(0.00013066620828468208, 2.0428433857038906e-09),
            complex(0.00013066620828439208, 1.947837934674311e-09),
            complex(0.00013066620827311955, -9.972179159207138e-10)),
        ("armour", 0.1, complex(0.00036440649618594623, 4.005977752554661e-08),
            complex(0.0003644064960718631, 3.444329799040416e-08),
            complex(0.0003644064947117064, -1.8540977975289263e-08)),
        ("core", 1000.0, complex(0.0, 0.0),
            complex(0.00016894965120533065, 0.000148661054855278),
            complex(0.0, 0.0)),
        ("sheath", 1000.0, complex(0.00013128849692723698, 2.0401301171856737e-05),
            complex(0.00013125955784695488, 1.9452508437422897e-05),
            complex(0.0001301346871555814, -9.946514884520603e-06)),
        ("armour", 1000.0, complex(0.0004392255487740415, 0.0003789784108287536),
            complex(0.00042874041454241986, 0.0003258431022972495),
            complex(0.00030444609800333043, -0.00016604709179759828)),
        ("core", 10000000.0, complex(0.0, 0.0),
            complex(0.015066199980529618, 0.01504915073770315),
            complex(0.0, 0.0)),
        ("sheath", 10000000.0, complex(0.006401857925416989, 0.006405120142563304),
            complex(0.006110177928862835, 0.006107207683649767),
            complex(-2.9188975931127455e-23, -1.6789477584050798e-24)),
        ("armour", 10000000.0, complex(0.048692353093421445, 0.04872449707673149),
            complex(0.041909772808230696, 0.04188597471717819),
            complex(-2.503604924833728e-55, 8.031441151984553e-56))
    ]
    # Each row gives the layer, the frequency in Hz and the magnetic term in Ω/m.
    terms = [
        ("insulation", 0.1, complex(0.0, 1.1911710960859268e-07)),
        ("bedding", 0.1, complex(0.0, 1.6414216219680304e-08)),
        ("jacket", 0.1, complex(0.0, 1.865882352450562e-08)),
        ("insulation", 1000.0, complex(0.0, 0.0011911710960859265)),
        ("bedding", 1000.0, complex(0.0, 0.00016414216219680301)),
        ("jacket", 1000.0, complex(0.0, 0.00018658823524505614)),
        ("insulation", 10000000.0, complex(0.0, 11.911710960859267)),
        ("bedding", 10000000.0, complex(0.0, 1.6414216219680304)),
        ("jacket", 10000000.0, complex(0.0, 1.8658823524505617))
    ]

    @testset "the surfaces of the tubes, and of the solid core" begin
        for (part, f, inner, outer, transfer) in surfaces
            r_in, r_ex, ρ, μ_r = tubes[part]
            s = im * (2π * f)
            surface = schelkunoff(ring(r_in, r_ex), complex(inv(ρ)), s * (μ₀ * μ_r))
            @test isapprox(surface.inner, inner; rtol = 1.0e-13)
            @test isapprox(surface.outer, outer; rtol = 1.0e-13)
            @test isapprox(surface.transfer, transfer; rtol = 1.0e-13)
        end
    end

    @testset "the magnetic term across the layers" begin
        for (part, f, term) in terms
            r_in, r_ex, μ_r = layers[part]
            s = im * (2π * f)
            @test isapprox(ametani(ring(r_in, r_ex), 1.0e-9 + s, s * (μ₀ * μ_r), s), term;
                rtol = 1.0e-13)
        end
        s = im * (2π * 50.0)
        @test iszero(ametani(ring(10.5e-3, 10.5e-3), 1.0e-9 + s, s * μ₀, s))
    end

    @testset "the impedances are inferred" begin
        s = im * (2π * 50.0)
        r_in, r_ex, ρ, μ_r = tubes["sheath"]
        ŷ, ẑ = complex(inv(ρ)), s * (μ₀ * μ_r)
        @test @inferred(schelkunoff(ring(r_in, r_ex), ŷ, ẑ)).outer isa ComplexF64
        r_in, r_ex, μ_r = layers["insulation"]
        @test @inferred(ametani(ring(r_in, r_ex), ŷ, s * (μ₀ * μ_r), s)) isa ComplexF64
    end

    # With SpecialFunctions 2.9.1 on Julia 1.12.7, the bounds below hold against the surfaces at
    # an order in Arb at 256 bits. Each wall gives its radii in m, its resistivity
    # in Ω·m and its relative permeability. The walls are a steel pipe of μ_r 10, the shield of
    # Table I of Kane 1995 and a steel pipe of μ_r 300. A lead sheath, an aluminum foil and a
    # thick copper tube follow. Each solid gives its radius, its resistivity and its
    # permeability.
    walls = ((62.0e-3, 65.0e-3, 7.0e-8, 10.0), (26.8e-3, 28.8e-3, 1 / 4.76e6, 1.0),
        (62.0e-3, 65.0e-3, 1.7e-7, 300.0), (30.0e-3, 31.0e-3, 2.14e-7, 1.0),
        (40.0e-3, 40.2e-3, 2.8e-8, 1.0), (20.0e-3, 60.0e-3, 1.7e-8, 1.0))
    solids = ((19.5e-3, 3.365e-8, 1.0), (7.0e-3, 1 / 3.33e7, 1.0), (10.0e-3, 1.7e-7, 300.0))

    @testset "the surfaces at order 0 are those of a net current" begin
        for part in ("core", "sheath"), f in (50.0, 1.0e6)

            s = im * (2π * f)
            r_in, r_ex, ρ, μ_r = tubes[part]
            ŷ, ẑ = complex(inv(ρ)), s * (μ₀ * μ_r)
            @test schelkunoff(0, ring(r_in, r_ex), ŷ, ẑ) ==
                  schelkunoff(ring(r_in, r_ex), ŷ, ẑ)
        end
    end

    @testset "the surfaces of a wall that conducts nothing, at an order" begin
        # At 1e-6 Hz the field of the order n in the metal is the sum of the powers n and -n of
        # the radius. Measured: 5.6e-5 for a tube and 3.5e-7 for a solid.
        s = im * (2π * 1.0e-6)
        for (r_in, r_ex, ρ, μ_r) in walls, n in (1, 2, 3, 5, 10, 20, 40)

            surface = schelkunoff(n, ring(r_in, r_ex), complex(inv(ρ)), s * (μ₀ * μ_r))
            ϱ = (r_in / r_ex)^n
            z = s * μ₀ * μ_r / (2π * n)
            @test isapprox(surface.inner, z * (1 + ϱ^2) / (1 - ϱ^2); rtol = 1.0e-4)
            @test isapprox(surface.outer, z * (1 + ϱ^2) / (1 - ϱ^2); rtol = 1.0e-4)
            @test isapprox(surface.transfer, z * 2ϱ / (1 - ϱ^2); rtol = 1.0e-4)
        end
        for (r_ex, ρ, μ_r) in solids, n in (1, 2, 3, 5, 10, 20, 40)

            @test isapprox(
                schelkunoff(n, ring(0.0, r_ex), complex(inv(ρ)), s * (μ₀ * μ_r)).outer,
                s * μ₀ * μ_r / (2π * n); rtol = 1.0e-6)
        end
    end

    @testset "the inner surface of a thick tube is that of a wall without end" begin
        # A copper tube of 20 to 600 mm, at 1 kHz to 1 MHz. Measured: 5.2e-16.
        for f in (1.0e3, 1.0e5, 1.0e6), n in (1, 2, 3, 5, 10)

            s = im * (2π * f)
            w = 20.0e-3 * sqrt(s * μ₀ / 1.7e-8)
            @test isapprox(
                schelkunoff(n, ring(20.0e-3, 600.0e-3), complex(inv(1.7e-8)), s * μ₀).inner,
                s * μ₀ / 2π * besselkx(n, w) /
                (w * besselkx(n - 1, w) + n * besselkx(n, w));
                rtol = 1.0e-13)
        end
    end

    @testset "the terms of Kane, Ahmad and Auriol from the surfaces at an order" begin
        # The shield of their Table I, 26.8 to 28.8 mm, and its 7 mm core. The order n of their
        # (4) and (14), from their (5), (6) and Δ, is the wall's answer Z in parallel with the
        # medium z. The term n of their (10) is the core's outer surface in parallel with z.
        # Measured: 5.7e-15 and 2.7e-15.
        c₁, c₂, σ, μ_r = 26.8e-3, 28.8e-3, 4.76e6, 1.0
        b_i, b_j, θ = 12.0e-3, 13.0e-3, 2π / 3
        a, d, σ_k = 7.0e-3, 21.65e-3, 3.33e7
        for f in (1.0, 1.0e2, 1.0e3, 1.0e4, 1.0e5), n in (1, 2, 3, 5, 8)

            s = im * (2π * f)
            z = s * μ₀ / (2π * n)
            m = sqrt(s * μ₀ * μ_r * σ)
            u, v = c₁ * m, c₂ * m
            dI_u = besseli(n - 1, u) - n / u * besseli(n, u)
            dI_v = besseli(n - 1, v) - n / v * besseli(n, v)
            dK_u = -besselk(n - 1, u) - n / u * besselk(n, u)
            dK_v = -besselk(n - 1, v) - n / v * besselk(n, v)
            Δ = (μ_r * n / u * besseli(n, u) - dI_u) *
                (μ_r * n / v * besselk(n, v) + dK_v) -
                (μ_r * n / v * besseli(n, v) + dI_v) * (μ_r * n / u * besselk(n, u) - dK_u)
            P_n = Q_n = (b_i / c₁)^n / c₁
            A_n = m / (2π * Δ) * (P_n + Q_n) * (μ_r * n / v * besselk(n, v) + dK_v)
            B_n = -m / (2π * Δ) * (P_n + Q_n) * (μ_r * n / v * besseli(n, v) + dI_v)
            printed = (b_j / c₁)^n * cos(n * θ) *
                      (A_n * besseli(n, u) + B_n * besselk(n, u)) / σ
            wall = schelkunoff(n, ring(c₁, c₂), complex(σ), s * (μ₀ * μ_r))
            Z = wall.inner - wall.transfer^2 / (wall.outer + z)
            @test isapprox(
                2 * (b_i * b_j / c₁^2)^n * cos(n * θ) * Z * z / (Z + z), printed;
                rtol = 1.0e-12)
            m_k = sqrt(s * μ₀ * σ_k)
            dI_k = besseli(n - 1, a * m_k) - n / (a * m_k) * besseli(n, a * m_k)
            printed = (s * μ₀ * σ_k * a^(n - 1) / π) * (a / d)^n * (1 / d)^n *
                      besseli(n, a * m_k) / (n / a * besseli(n, a * m_k) + m_k * dI_k) / σ_k
            core = schelkunoff(n, ring(0.0, a), complex(σ_k), s * μ₀).outer
            @test isapprox(2 * (a / d)^(2n) * core * z / (core + z), printed; rtol = 1.0e-12)
        end
    end

    @testset "the surfaces at an order against their values in Arb" begin
        # Each row gives the radii, the resistivity, the relative permeability, the order, the
        # frequency in Hz and the three surfaces in Ω/m. Measured: 2.4e-14.
        values = [
            (62.0e-3, 65.0e-3, 7.0e-8, 10.0, 1, 50.0,
                complex(5.8821735037835256e-5, 1.0371099434188047e-5),
                complex(5.8808016218177365e-5, 9.904296433585952e-6),
                complex(5.81890343540421e-5, -4.672717825311791e-6)),
            (62.0e-3, 65.0e-3, 7.0e-8, 10.0, 5, 50.0,
                complex(5.809610929418076e-5, 1.6429650074515897e-5),
                complex(5.8131210964069594e-5, 1.596841785890669e-5),
                complex(5.749445229625907e-5, 1.4540664775631747e-6)),
            (62.0e-3, 65.0e-3, 7.0e-8, 10.0, 20, 1.0e6,
                complex(0.004265695218963713, 0.004267537014144765),
                complex(0.004071534562008365, 0.0040705573459651175),
                complex(3.065047929249126e-34, -1.310271962151012e-33)),
            (40.0e-3, 40.2e-3, 2.8e-8, 1.0, 1, 50.0,
                complex(0.0005545742617887872, 2.4565491139060058e-5),
                complex(0.0005545742847041231, 2.4564971158796086e-5),
                complex(0.0005545742658824611, 2.4408543236448823e-5)),
            (62.0e-3, 65.0e-3, 1.7e-7, 300.0, 3, 1.0e7,
                complex(0.11518080931048041, 0.11518433037961189),
                complex(0.10987133083380493, 0.10986813043983522),
                complex(0.0, 0.0)),
            (0.0, 19.5e-3, 3.365e-8, 1.0, 1, 50.0, complex(0.0, 0.0),
                complex(2.61923294994256e-5, 2.9381241181415082e-5), complex(0.0, 0.0)),
            (0.0, 19.5e-3, 3.365e-8, 1.0, 5, 1.0e6, complex(0.0, 0.0),
                complex(0.0029814388526867193, 0.002975209109192979), complex(0.0, 0.0)),
            (0.0, 10.0e-3, 1.7e-7, 300.0, 2, 1.0e7, complex(0.0, 0.0),
                complex(0.7142780412690753, 0.714142926211519), complex(0.0, 0.0))
        ]
        for (r_in, r_ex, ρ, μ_r, n, f, inner, outer, transfer) in values
            s = im * (2π * f)
            surface = schelkunoff(n, ring(r_in, r_ex), complex(inv(ρ)), s * (μ₀ * μ_r))
            @test isapprox(surface.inner, inner; rtol = 1.0e-12)
            @test isapprox(surface.outer, outer; rtol = 1.0e-12)
            @test isapprox(surface.transfer, transfer; rtol = 1.0e-12)
        end
    end

    @testset "the surfaces of a tube at an order are inferred" begin
        s = im * (2π * 50.0)
        r_in, r_ex, ρ, μ_r = walls[1]
        ŷ, ẑ = complex(inv(ρ)), s * (μ₀ * μ_r)
        @test @inferred(schelkunoff(20, ring(r_in, r_ex), ŷ, ẑ)).transfer isa ComplexF64
    end

    # A dielectric layer at an order is a line of the harmonic field. Layers in a row join as
    # the layer between the outer radii of the row.
    # Measured on Julia 1.12.7 with Float64 for both families at 50 Hz and orders 1, 2, 5, 20, 40.
    # Maximum relative differences: 3.05e-16 for composition and 1.35e-16 at zero width.
    # The bound is 2.0e-15 for both.
    @testset "the layers at an order join as one layer" begin
        series = Engine.Shunt.Formula(Val(:series))
        s = im * (2π * 50.0)
        κ = 1.0e-14 + s * LineCableModels.ε₀ * 2.3
        for n in (1, 2, 5, 20, 40)
            core = schelkunoff(n, ring(0.0, 5.0e-3), complex(inv(1.7241e-8)), s * μ₀).outer
            for (formula, z, load) in ((ametani, s * μ₀ * 2.0 / (2π * n), core),
                (series, s / (2π * n * κ), zero(s)))
                inner = first(formula(n, ring(5.0e-3, 8.0e-3), z, load))
                outer = first(formula(n, ring(8.0e-3, 12.0e-3), z, inner))
                whole = first(formula(n, ring(5.0e-3, 12.0e-3), z, load))
                @test isapprox(outer, whole; rtol = 2.0e-15)
                @test isapprox(first(formula(n, ring(8.0e-3, 8.0e-3), z, load)), load; rtol = 2.0e-15)
            end
        end
    end

    # Measured on Julia 1.12.7 at 256-bit precision: relative value error at most 2.71e-16,
    # and relative outer-radius slope error at most 2.47e-16. The bound is 3e-16 for both.
    # Radii and widths are in m. The medium impedances represent magnetic and electric
    # fields, in Ω/m and m/F, respectively. Each family inherits the same line.
    @testset "the line at zero width and at rounding widths" begin
        series = Engine.Shunt.Formula(Val(:series))
        for formula in (ametani, series),
            z in (complex(0.0, 3.0e-4), complex(2.0e9, -3.0e8)),
            n in (1, 5, 20), c in (0.0, 0.5, 2.0, 1.0 + im),
            width in (0.0, -6.94e-18, 1.0e-17)
            r = 0.01
            r_ex = r + width
            Z = c * z
            references = map((prevfloat(r_ex), r_ex, nextfloat(r_ex))) do radius
                setprecision(BigFloat, 256) do
                    τ = tanh(n * log(big(radius) / big(r)))
                    big(z) * (big(Z) + big(z) * τ) / (big(z) + big(Z) * τ)
                end
            end
            reference = references[2]
            scale = iszero(reference) ? abs(big(z)) : abs(reference)
            result = first(formula(n, ring(r, r_ex), z, Z))
            @test isfinite(result)
            @test abs(result - reference) <= 3.0e-16 * scale

            d = ForwardDiff.Dual(r_ex, 1.0)
            T = typeof(d)
            dual = first(formula(n, ring(T(r), d), Complex{T}(z), Complex{T}(Z)))
            value = complex(ForwardDiff.value(real(dual)), ForwardDiff.value(imag(dual)))
            @test isfinite(value)
            @test abs(value - reference) <= 3.0e-16 * scale

            m = measurement(r_ex, 1.0e-6)
            T = typeof(m)
            measured = first(formula(n, ring(T(r), m), Complex{T}(z), Complex{T}(Z)))
            value = complex(Measurements.value(real(measured)), Measurements.value(imag(measured)))
            @test isfinite(value)
            @test abs(value - reference) <= 3.0e-16 * scale

            enclosed,
            _ = formula(
                n, ring(interval(r), interval(prevfloat(r_ex), nextfloat(r_ex))),
                complex(interval(real(z)), interval(imag(z))),
                complex(interval(real(Z)), interval(imag(Z))))
            @test all(isfinite,
                (inf(real(enclosed)), sup(real(enclosed)),
                    inf(imag(enclosed)), sup(imag(enclosed))))
            @test all(in_interval(real(q), real(enclosed)) &&
                      in_interval(imag(q), imag(enclosed)) for q in references)

            if iszero(width)
                slope = n * (z^2 - Z^2) / (z * r)
                derivative = complex(ForwardDiff.partials(real(dual))[1],
                    ForwardDiff.partials(imag(dual))[1])
                @test isapprox(derivative, slope; rtol = 3.0e-16)
                derivative = complex(Measurements.derivative(real(measured), m),
                    Measurements.derivative(imag(measured), m))
                @test isapprox(derivative, slope; rtol = 3.0e-16)
            end
        end
    end

    # Loaded comparisons against the layer's line at 50 Hz peak at 1.4654e-10
    # (1e2 Ω·m) and 2.20e-15 (1e8 Ω·m, n = 1).
    # The latter deviation comes from Float64 roundoff in the wall's own surfaces
    # (1.92e-15 against the exact value at 512 bits).
    @testset "the surfaces of a wall tend to its layer as its resistivity grows" begin
        s = im * (2π * 50.0)
        for n in (1, 2, 5, 20)
            z = s * μ₀ * 2.0 / (2π * n)
            load = schelkunoff(n, ring(0.0, 5.0e-3), complex(inv(1.7241e-8)), s * μ₀).outer
            layer, _ = ametani(n, ring(8.0e-3, 12.0e-3), z, load)
            for (ρ, bound) in ((1.0e2, 1.0e-9), (1.0e8, 3.0e-15))
                ẑ = s * (μ₀ * 2.0)
                wall = schelkunoff(n, ring(8.0e-3, 12.0e-3), complex(inv(ρ)), ẑ)
                @test isapprox(wall.outer - wall.transfer^2 / (wall.inner + load), layer;
                    rtol = bound)
                @test isapprox(wall.inner - wall.transfer^2 / (wall.outer + load), layer;
                    rtol = bound)
            end
        end
    end
end

@testset "Wedepohl and Wilcox internal approximation" begin
    wedepohl = LineCableModels.Engine.InternalImpedance.Formula(Val(:wedepohl1973))
    μ₀ = LineCableModels.μ₀
    ρ, μ_r = 1.7241e-8, 1.0
    for (r2, r3) in ((20.0e-3, 21.0e-3), (10.0e-3, 21.0e-3))
        Δ = r3 - r2
        for f in (50.0, 1.0e4, 1.0e6)
            s = im * 2π * f
            m = sqrt(s * 4π * 1e-7 * μ_r / ρ)
            x = m * Δ
            inner = (ρ * m / (2π * r2)) * (cosh(x) / sinh(x)) -
                    ρ / (2π * r2 * (r2 + r3))
            transfer = (ρ * m / (π * (r2 + r3))) * (1 / sinh(x))
            outer = (ρ * m / (2π * r3)) * (cosh(x) / sinh(x)) +
                    ρ / (2π * r3 * (r2 + r3))
            surface = wedepohl(ring(r2, r3), complex(inv(ρ)), s * (μ₀ * μ_r))
            @test isapprox(surface.inner, inner; rtol = 1.0e-12)
            @test isapprox(surface.outer, outer; rtol = 1.0e-12)
            @test isapprox(surface.transfer, transfer; rtol = 1.0e-12)
        end
        resistance = ρ / (π * Δ * (r2 + r3))
        surface = wedepohl(ring(r2, r3), complex(inv(ρ)), im * 2π * 1.0e-6 * (μ₀ * μ_r))
        @test isapprox(surface.inner, resistance; rtol = 1.0e-6)
        @test isapprox(surface.outer, resistance; rtol = 1.0e-6)
        @test isapprox(surface.transfer, resistance; rtol = 1.0e-6)
    end
    r_ex = 10.5e-3
    for f in (50.0, 1.0e4, 1.0e6)
        s = im * 2π * f
        m = sqrt(s * 4π * 1e-7 * μ_r / ρ)
        x = 0.777 * m * r_ex
        outer = (ρ * m / (2π * r_ex)) * (cosh(x) / sinh(x)) +
                0.356 * ρ / (π * r_ex^2)
        surface = wedepohl(ring(0.0, r_ex), complex(inv(ρ)), s * (μ₀ * μ_r))
        @test isapprox(surface.outer, outer; rtol = 1.0e-12)
        @test iszero(surface.inner)
        @test iszero(surface.transfer)
    end

    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    core = Terminal(:core, Solid(:core_metal, Circular(9.0e-3), copper))
    thick = build(CableDesign, "thick_tube", core,
        Solid(:core_insulation, offset(core, 1.0e-3), polymer),
        Terminal(:sheath, Solid(:sheath_copper, Tubular(10.0e-3, 21.0e-3), copper)))
    system = build(CableSystem, [thick], [Placement(0.0, -1.0)];
        connections = [[:core => 1, :sheath => 2]], id = "thick_tube", line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100));
        frequencies = [50.0, 1.0e4, 1.0e6])
    formulation = CoaxialFormulation(internal_impedance = :wedepohl1973)
    result = @test_logs (:warn,
        r"^the formula :wedepohl1973 holds for wall in 0\.0 \.\. 0\.125; the computation has wall in 0\.35") compute(
        problem, formulation)
    @test result isa LineParameters

    core = Terminal(:core, Solid(:core_metal, Circular(19.0e-3), copper))
    thin = build(CableDesign, "thin_tube", core,
        Solid(:core_insulation, offset(core, 1.0e-3), polymer),
        Terminal(:sheath, Solid(:sheath_copper, Tubular(20.0e-3, 21.0e-3), copper)))
    system = build(CableSystem, [thin], [Placement(0.0, -1.0)];
        connections = [[:core => 1, :sheath => 2]], id = "thin_tube", line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100));
        frequencies = [50.0, 1.0e4, 1.0e6])
    @test_logs compute(problem, formulation)

    solid = build(CableDesign, "solid_conductor",
        Terminal(:core, Solid(:core_metal, Circular(10.5e-3), copper)))
    system = build(CableSystem, [solid], [Placement(0.0, -1.0)];
        connections = [[:core => 1]], id = "solid_conductor", line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100));
        frequencies = [50.0, 1.0e4, 1.0e6])
    result = @test_logs compute(problem, formulation)
    @test result isa LineParameters

    s = im * 2π * 50.0
    @test @inferred(wedepohl(ring(20.0e-3, 21.0e-3), complex(inv(ρ)), s * (μ₀ * μ_r))) isa
          NamedTuple
    @test @inferred(wedepohl(ring(0.0, 10.5e-3), complex(inv(ρ)), s * (μ₀ * μ_r))) isa
          NamedTuple
end

# `impedance!` adds the loops of a cable of n conductors by a recursion. In (8) to (13) of his
# paper of 1980, Ametani writes the matrices entry by entry: of a core, of a core and a sheath,
# and of a core, a sheath and an armour. The list (1) to (10) after them gives the terms of the
# entries. The names and the expressions below are his, and none is from the package.
@testset "the recursion over the loops gives the matrices of Ametani" begin
    μ₀ = LineCableModels.Engine.μ₀
    # The radii r₁ to r₇ of his Fig. 1 in m: a hollow core, a sheath and an armour, each with
    # the insulation around it.
    r = (5.0e-3, 19.5e-3, 37.5e-3, 40.0e-3, 44.0e-3, 50.0e-3, 55.0e-3)
    names = (:core, :sheath, :armour)
    metals = (Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393)),
        Material(:conductor; electric = (; rho = 2.14e-7, alpha = 0.004)),
        Material(:conductor; electric = (; rho = 1.38e-7, mu_r = 100, alpha = 0.0045)))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    frequencies = [50.0, 1.0e3, 1.0e4]
    computed = map(1:3) do n
        layers = mapreduce(vcat, 1:n) do k
            [Terminal(names[k], Solid(names[k], Tubular(r[2k - 1], r[2k]), metals[k])),
                Solid(Symbol(names[k], :_insulation), Tubular(r[2k], r[2k + 1]), polymer)]
        end
        design = build(
            CableDesign, "loops_$n", Solid(:bore, Circular(r[1]), polymer), layers...)
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[names[k] => k for k in 1:n]], id = design.id, line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); frequencies)
        compute(problem, CoaxialFormulation(); trace = true).trace.Zin
    end
    for (k, f) in enumerate(frequencies)
        s = im * 2π * f
        # The impedances of the inner surface, between the surfaces and of the outer surface.
        function tube(r_in, r_ex, (; ρ, μᵣ))
            a, b = (r_in, r_ex) .* sqrt(s * μ₀ * μᵣ / ρ)
            D = besseli(1, b) * besselk(1, a) - besseli(1, a) * besselk(1, b)
            inner = besseli(0, a) * besselk(1, b) + besselk(0, a) * besseli(1, b)
            outer = besseli(0, b) * besselk(1, a) + besselk(0, b) * besseli(1, a)
            z = s * μ₀ * μᵣ / 2π
            return z / (a * D) * inner, ρ / (2π * r_in * r_ex * D), z / (b * D) * outer
        end
        _, _, z11 = tube(r[1], r[2], metals[1].electric)
        z2i, z2m, z20 = tube(r[3], r[4], metals[2].electric)
        z3i, z3m, z30 = tube(r[5], r[6], metals[3].electric)
        z12, z23, z34 = (s * μ₀ / 2π) .* log.((r[3] / r[2], r[5] / r[4], r[7] / r[6]))
        zcs, zsa, za4 = z11 + z12 + z2i, z20 + z23 + z3i, z30 + z34 # (10)
        zs3 = z20 + z23 # (12)
        Zcc = zcs + zsa + za4 - 2z2m - 2z3m # (9)
        Zss = zsa + za4 - 2z3m
        Zaa = za4
        Zcs = zsa + za4 - z2m - 2z3m
        Zca = Zsa = za4 - z3m
        matrices = ([z11 + z12;;], # (13)
            [zcs+zs3-2z2m zs3-z2m; zs3-z2m zs3], # (11), (12)
            [Zcc Zcs Zca; Zcs Zss Zsa; Zca Zsa Zaa]) # (8)
        for (Zin, Z) in zip(computed, matrices)
            @test all(isapprox.(Zin[:, :, k], Z; rtol = 1.0e-12))
        end
    end
end
