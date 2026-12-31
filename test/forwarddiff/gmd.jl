@testset "Plated bar permeability derivative" begin
    w, h = 10e-3, 1e-6
    values = map((ForwardDiff.Dual(w, 1.0), w + h, w - h)) do width
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = 1e14, eps_r = 2.5))
        bar = Solid(:core_bar, Rectangular(width, 5e-3), copper)
        plated = Terminal(:core,
            Group(bar, Solid(:core_plating, offset(bar, 0.5e-3), copper)))
        design = build(CableDesign, "plated", plated,
            Solid(:core_insulation, offset(plated, 1e-3), polymer))
        only(conductors(CableData(design))).material.electric.μᵣ
    end
    fine = (values[2] - values[3]) / (2h)
    partial = only(ForwardDiff.partials(values[1]))
    # The bound is that of the central difference. On Julia 1.12.7, x86_64 Linux, the gap
    # was 2.2566e-7 for a partial of 89.6856566913, 2.5e-9 of it.
    @test abs(partial - fine) <= 1e-8 * abs(fine)
    @test ForwardDiff.value(values[1]) ≈ 2.050 rtol = 1e-3
end
