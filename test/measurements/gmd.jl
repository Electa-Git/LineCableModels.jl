@testset "Plated bar permeability spread" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1e14, 2.5)
    function μ(width)
        bar = CablePart(:core_bar, Rectangular(width, 5e-3), copper)
        plated = Terminal(:core,
            Stack(bar, CablePart(:core_plating, offset(bar, 0.5e-3), copper)))
        design = build(CableDesign, "plated", plated,
            CablePart(:core_insulation, offset(plated, 1e-3), polymer))
        return only(conductors(CableData(design))).material.mu_r
    end
    w, σ = 10e-3, 1e-5
    mu = μ(Measurements.measurement(w, σ))
    ∂ = only(ForwardDiff.partials(μ(ForwardDiff.Dual(w, 1.0))))
    # The spread is the first-order one, |∂μ/∂w| σ. On Julia 1.12.7, x86_64 Linux, the
    # relative gap was 1.38e-14.
    @test Measurements.uncertainty(mu) ≈ abs(∂) * σ rtol = 1e-12
    # Julia 1.12.7 on x86_64 Linux gave this nominal bound.
    @test Measurements.value(mu) ≈ 2.050 rtol = 1e-3
end
