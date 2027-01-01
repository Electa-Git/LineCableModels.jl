# ATPDraw is a program for Windows and does not run here. The tests read each file back. The matrices
# are compared with those of the result. A component is built again as a system from the attributes
# of the file alone, in the units and the order of phases that the manual of ATPDraw 7.8 gives them, and
# its matrices are compared with those of the first system.

# The elements of an XML file, each as its name and its attributes.
function elements(path)
    return [m[1] => Dict(a[1] => a[2] for a in eachmatch(r"(\w+)=\"([^\"]*)\"", m[2]))
            for m in eachmatch(r"<(\w+)([^>]*)>", read(path, String))]
end

# The system of the cables in a file, whose conductors have the index in the names of their nodes.
function component(path; depth = 0.0)
    list = elements(path)
    named(name) = [last(x) for x in list if first(x) == name]
    number(x, key) = parse(Float64, x[key])
    metal(x, mu) = Material(:conductor; electric = (;
        rho = number(x, "rho"), mu_r = number(x, mu)))
    function dielectric(eps_r; mu_r = 1.0)
        return Material(:insulator; electric = (; rho = Inf, eps_r, mu_r))
    end
    cables = Pair{Dict, Vector{Dict}}[]
    for (name, x) in list
        name == "cable" && push!(cables, x => Dict[])
        name == "conductor" && push!(last(last(cables)), x)
    end
    sent = [parse(Int, match(r"^C(\d+)SND$", x["Value"])[1])
            for x in named("node") if startswith(x["Name"], "IN")]
    pipe = named("pipe")
    # The pipe is the last phase, after the cores, the sheaths and the armours.
    phases = [(k, c) for c in 1:3
              for k in eachindex(cables) if c <= length(last(cables[k]))]
    index = Dict(zip(phases, sent))
    function parts(k, at)
        cable, conductors = cables[k]
        found = AbstractCablePart[]
        for (c, x) in enumerate(conductors)
            ri, ro = number(x, "Rin"), number(x, "Rout")
            out = c < length(conductors) ? number(conductors[c + 1], "Rin") :
                  number(cable, "Rout")
            push!(found,
                Terminal(Symbol(:k, k, :c, c),
                    Solid(:metal, iszero(ri) ? Circular(ro, at) : Tubular(ri, ro, at), metal(x, "muC"))))
            out > ro && push!(found,
                Solid(:insulation, Tubular(ro, out, at),
                    dielectric(number(x, "epsI"); mu_r = number(x, "muI"))))
        end
        return found
    end
    links = [[Symbol(:k, k, :c, c) => index[(k, c)] for c in eachindex(last(cables[k]))]
             for k in eachindex(cables)]
    side = parse(Int, only(named("cable_header"))["InAirGrnd"])
    place(x) = (number(x, "PosX"), number(x, "PosY"))
    if isempty(pipe)
        designs = [build(CableDesign, "cable", parts(k, Placement(0.0, 0.0))...)
                   for k in eachindex(cables)]
        placements = [Placement(x, side * y) for (x, y) in place.(first.(cables))]
        return build(CableSystem, designs, placements; connections = links, id = "file")
    end
    x = only(pipe)
    bundle = Enclosure(:filler, Circular(number(x, "RP1")), dielectric(number(x, "eps1")),
        [Group(parts(k, Placement(r * cosd(θ), r * sind(θ)))...)
         for (k, (r, θ)) in enumerate(place.(first.(cables)))])
    design = build(CableDesign, "pipe", bundle,
        Terminal(:pipe, Solid(:pipe, Tubular(number(x, "RP1"), number(x, "RP2")), metal(x, "mu"))),
        Solid(:coating, Tubular(number(x, "RP2"), number(x, "RP3")), dielectric(number(x, "eps2"))))
    return build(CableSystem, [design], [Placement(0.0, side * depth)];
        connections = [[reduce(vcat, links); :pipe => last(sent)]], id = "file")
end

# The matrices of a system at one frequency, by conductor index.
function indexed(system, earth, f)
    line = compute(LineParametersProblem(system, earth; frequencies = [f]), CoaxialFormulation())
    order = sortperm(unique(row.connection for row in system.terminals))
    return line.Z[order, order, 1], line.Y[order, order, 1]
end

@testset "ATPDraw" begin
    references = Dict(REFERENCES)
    directory = mktempdir()
    file(name) = joinpath(directory, name * ".xml")

    @testset "matrices of a result" begin
        problem = flat_problem(; frequencies = [50.0, 1.0e3])
        line = compute(problem, CoaxialFormulation())
        path = ATPDraw.write(file("matrices"), line)
        list = elements(path)
        # `Length` is the unit of the matrices, one meter, and not the length of the line.
        @test last(first(list)) == Dict("NumPhases" => "6", "Length" => "1",
            "ZFmt" => "R+Xi", "YFmt" => "G+Bi")
        @test [name => parse(Float64, x["Freq"]) for (name, x) in list[2:end]] ==
              ["Z" => 50.0, "Z" => 1.0e3, "Y" => 50.0, "Y" => 1.0e3]
        numbers = [parse(ComplexF64, replace(entry, "i" => "im"))
                   for row in eachline(path) if occursin("i,", row)
                   for entry in split(row, ", ")]
        @test permutedims(reshape(numbers, 6, 6, 4), (2, 1, 3)) ==
              cat(line.Z, line.Y; dims = 3)
    end

    @testset "component of $case" for (case, depth) in (
        "two_insulated_wires" => 0.0, "overhead_bare_wires" => 0.0,
        "mixed_bare_wires" => 0.0, "three_cores_steel_pipe" => 1.0)
        (; system, earth) = references[case]
        problem = LineParametersProblem(system, earth; frequencies = [50.0])
        path = ATPDraw.write(file(case), problem, CoaxialFormulation(); line_length = 1.0e3)
        Z, Y = indexed(system, earth, 50.0)
        back = indexed(component(path; depth), earth, 50.0)
        @test first(back)≈Z rtol=1.0e-12
        @test last(back)≈Y rtol=1.0e-12
    end

    # The earth conductor is the first cable, and ATP takes it after the cables with a sheath. One
    # core and the earth conductor have an index with two digits.
    @testset "order of the phases" begin
        (; system, earth) = flat_problem(; frequencies = [50.0])
        wire = build(CableDesign,
            "earth_wire",
            Terminal(:wire,
                Solid(:wire, Circular(5.0e-3),
                    Material(:conductor; electric = (; rho = 1.7241e-8)))))
        system = build(CableSystem, [wire; system.designs],
            [Placement(0.4, -0.8); system.placements];
            connections = [[:wire => 12], [:core => 1, :sheath => 4],
                [:core => 11, :sheath => 5], [:core => 3, :sheath => 6]], id = "with_wire")
        problem = LineParametersProblem(system, earth; temperature = 70.0, frequencies = [50.0])
        path = ATPDraw.write(file("phases"), problem, CoaxialFormulation(); line_length = 1.0e3)
        @test [x["NumCond"] for (name, x) in elements(path) if name == "cable"] ==
              ["2", "2", "2", "1"]
        # The file has the resistivities at the temperature of the problem.
        hot = compute(problem, CoaxialFormulation())
        order = sortperm(unique(row.connection for row in system.terminals))
        Z, Y = indexed(component(path), earth, 50.0)
        @test Z≈hot.Z[order, order, 1] rtol=1.0e-12
        @test Y≈hot.Y[order, order, 1] rtol=1.0e-12
    end

    # The component has one permeability per insulation. The one around the core keeps the impedance
    # of the loop of core and screen, and that of the jacket the mutual impedance of the two.
    @testset "helical screen and lossy layers" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8))
        xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
        conductor = Terminal(:core, core(copper; r = 14.0e-3))
        inner = screen(conductor, semicon; t = 0.8e-3)
        main = insulation(inner, xlpe; t = 8.0e-3)
        shield = Terminal(:sheath,
            wires(main, copper; shape = Circular(0.5e-3), n = 40,
                lay = LayRatio(10), fill = xlpe))
        design = build(CableDesign, "helical", conductor, inner, main, shield,
            jacket(shield, xlpe; t = 2.5e-3))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :sheath => 2]], id = "helical")
        earth = homogeneous(electric = (; rho = 100.0))
        problem = LineParametersProblem(system, earth; frequencies = [1.0e3])
        path = ATPDraw.write(file("helical"), problem, CoaxialFormulation(); line_length = 1.0e3)
        Z, Y = indexed(system, earth, 1.0e3)
        A, B = indexed(component(path), earth, 1.0e3)
        loop(M) = M[1, 1] - 2M[1, 2] + M[2, 2]
        @test loop(A)≈loop(Z) rtol=1.0e-12
        @test A[1, 2]≈Z[1, 2] rtol=1.0e-12
        @test B≈Y rtol=1.0e-12
        # The conductance of the layers in series, with the loss of the semicon.
        lossy = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)
        path = ATPDraw.write(file("lossy"), problem, lossy; line_length = 1.0e3)
        x = first(last(x) for x in elements(path) if first(x) == "conductor")
        ω = 2π * 1.0e3
        ŷ = im * ω * LineCableModels.ε₀ * parse(Float64, x["epsI"]) * 2π /
            log(22.8 / 14.0) +
            parse(Float64, x["Gext"])
        exact = compute(problem, lossy).Y[1, 1, 1]
        @test ŷ≈exact rtol=1.0e-12
    end

    # The 525 kV subsea cable of the examples. Only its armour has an axial field, because the lead
    # sheath is a tube. With a screen of wires in place of the sheath, the axial fields of screen and
    # armour are linked, and the permeability of the outer jacket accounts for this linkage.
    @testset "armour of steel wires" begin
        metal(rho, mu_r) = Material(:conductor; electric = (; rho, mu_r))
        insulator(eps_r) = Material(:insulator; electric = (; rho = 1.0e14, eps_r))
        semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
        lead(part) = sheath(part, metal(2.14e-7, 1.0); t = 3.2e-3)
        copper(part) = wires(part, metal(1.7241e-8, 1.0); shape = Circular(1.6e-3), n = 80,
            lay = LayRatio(12), fill = insulator(2.5))
        function armoured(screening)
            conductor = Terminal(:core, core(metal(2.0358e-8, 1.0); r = 30.0e-3))
            inner = screen(conductor, semicon; t = 2.0e-3)
            main = insulation(inner, insulator(2.4); t = 26.0e-3)
            outer = screen(main, semicon; t = 2.4e-3)
            shield = Terminal(:sheath, screening(outer))
            inside = jacket(shield, insulator(2.5); t = 3.3e-3)
            bed = bedding(inside, insulator(2.8); t = 1.0e-3)
            armour = Terminal(:armour,
                wires(bed, metal(1.38e-7, 10.0); shape = Circular(3.0e-3), n = 68,
                    lay = LayRatio(10), fill = insulator(2.8)))
            return build(
                CableDesign, "armoured", conductor, inner, main, outer, shield, inside,
                bed, armour, jacket(armour, insulator(2.8); t = 6.6e-3))
        end
        earth = homogeneous(electric = (; rho = 100.0))
        loop(M, i, j) = M[i, i] - 2M[i, j] + M[j, j]
        for screening in (lead, copper)
            system = build(CableSystem, [armoured(screening)], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2, :armour => 3]], id = "armoured")
            problem = LineParametersProblem(system, earth; frequencies = [1.0e3])
            path = ATPDraw.write(file("armoured"), problem, CoaxialFormulation(); line_length = 1.0e3)
            Z, Y = indexed(system, earth, 1.0e3)
            A, B = indexed(component(path), earth, 1.0e3)
            @test loop(A, 1, 2)≈loop(Z, 1, 2) rtol=1.0e-12
            @test loop(A, 2, 3)≈loop(Z, 2, 3) rtol=1.0e-12
            @test A[2, 3]≈Z[2, 3] rtol=1.0e-12
            @test B≈Y rtol=1.0e-12
        end
    end

    # The lay of the cores in a pipe gives the cores one axial field in common. It cancels in the
    # difference of the self and the mutual impedance, the impedance of balanced currents.
    @testset "cores laid up in a pipe" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8))
        xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        function phase(name)
            conductor = Terminal(name, Solid(name, Circular(10.0e-3), aluminum))
            return Group(conductor, Solid(:insulation, offset(conductor, 6.0e-3), xlpe))
        end
        r = 2 * 16.0e-3 / sqrt(3) + 1.0e-4
        bundle = Enclosure(:filler, Circular(36.0e-3), xlpe,
            helical.(cores(phase.((:a, :b, :c)); r), LayRatio(8), r))
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), aluminum))
        design = build(CableDesign, "laid", bundle, pipe,
            Solid(:coating, offset(pipe, 2.0e-3), xlpe))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:a => 1, :b => 2, :c => 3, :pipe => 4]], id = "laid")
        earth = homogeneous(electric = (; rho = 100.0))
        problem = LineParametersProblem(system, earth; frequencies = [50.0])
        path = ATPDraw.write(
            file("laid"), problem, CoaxialFormulation(); line_length = 1.0e3)
        Z, Y = indexed(system, earth, 50.0)
        A, B = indexed(component(path; depth = 1.0), earth, 50.0)
        @test A[1, 1] - A[1, 2]≈Z[1, 1] - Z[1, 2] rtol=1.0e-10
        @test B≈Y rtol=1.0e-12
    end

    @testset "nominal values of an uncertain problem" begin
        (; system, earth) = references["two_insulated_wires"]
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 0.1 ± 0.02));
            frequencies = [50.0])
        certain = LineParametersProblem(system, earth; frequencies = [50.0])
        paths = map(("uncertain" => problem, "certain" => certain)) do (name, problem)
            return ATPDraw.write(file(name), problem, CoaxialFormulation(); line_length = 1.0e3)
        end
        @test read(first(paths), String) == read(last(paths), String)
        line = compute(problem, CoaxialFormulation())
        @test occursin("<ZY NumPhases=\"2\"", read(ATPDraw.write(file("line"), line), String))
    end

    # Equivalent circles of three sectors overlap, and ATPDraw has no component for them.
    @test_throws r"Write the matrices of its result" ATPDraw.write(file("sectors"),
        references["three_insulated_sectors"], CoaxialFormulation(); line_length = 1.0e3)
end
