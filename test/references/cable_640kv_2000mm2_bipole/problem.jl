# Two 640 kV cables with a stranded copper core of 2000 mm², 1 m apart at 1 m depth. The
# core has 61 wires, and a circle with a radius of 26.9 mm presses them: the wires fill
# 90 % of it. The core, the lead screen and the aluminum tape under the jacket are
# terminals of each cable. The problem has 101 frequencies from 0.1 Hz to 10 MHz.
let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    lead = Material(:conductor;
        electric = (; rho = 21.4e-8, mu_r = 0.999983, alpha = 0.00400))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0))
    polyacrylate = Material(:semicon; electric = (; rho = 5.3e3, eps_r = 32.3))
    matrix = Material(:insulator; electric = (; rho = Inf))

    r = 0.0032718537481013924 # radius of a core wire [m]
    design = @design "640kV_2000mm2" begin
        @terminal :core begin
            stranded(copper; shape = Circular(r), n = (1, 6, 12, 18, 24),
                lay = LayRatio(13.0), boundary = Circular(26.9e-3), fill = matrix, tag = :core,
                packing = PowerDiagram())
        end
        screen(below, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
        screen(below, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
        insulation(below, xlpe; t = 32.0e-3, tag = :core_insulation)
        screen(below, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
        screen(below, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            sheath(below, lead; t = 3.3e-3, tag = :sheath_lead_screen)
        end
        jacket(below, pe; t = 3.0e-3, tag = :sheath_inner)
        @terminal :jacket begin
            sheath(below, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape)
        end
        jacket(below, pe; t = 6.05e-3, tag = :jacket_insulation)
    end

    system = build(
        CableSystem, fill(design, 2), [Placement(-0.5, -1.0), Placement(0.5, -1.0)];
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:2],
        id = "cable_640kv_2000mm2_bipole", line_length = 1000.0)
    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
        temperature = 20.0, frequencies = 10.0 .^ range(-1, 7; length = 101))
end
