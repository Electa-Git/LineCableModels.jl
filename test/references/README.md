# Reference results

Per-unit-length line parameters of the eleven cable systems of this release, computed with the
earth-return formula `:martins2026` and with FEM. The tests compare the package against them.

A run on the tree of the commit that records them computed the FEM rows of every case. The FEM runs of
the variants below, and the FEM rows of `two_bare_wires/xue2021.csv`, are those of `a440c6f04`.

The analytical rows come from `compute(problem, CoaxialFormulation())` at the 101 frequencies
of the problem, computed at `2cb64e1b9`. Later commits computed these rows of `Z` again:

- `coaxial_circular_strands` and `cable_220kv_milliken_1x2500_252_trefoil`: `4dd7ac684`.
- `one_insulated_sector` and `three_insulated_sectors`: the commit that records the exact curves
  of the outlines with the geometric mean distance of their contours by a fixed rule.
- The other seven cases with a laid conductor, and `Zin` of `coaxial_rectangular_strands`: the
  commit in which each helix of a region keeps the circle on which it winds.

The commit `ff7cebabb` computed these rows of `Y` again: `coaxial_rectangular_strands`,
`milliken_solid_segments`, `cable_18kv_1000mm2_trefoil`, `cable_30kv_na2xs2y_630mm2_trefoil`,
`cable_132kv_630mm2_flathor` and `cable_380kv_2000mm2_flatver`.

The case `three_cores_steel_pipe` computes its interior at order 20, the option `order` of
`:schelkunoff1934`, `:ametani1980` and `:series`. The FEM rows come from the formulation of
the FEM test of the suite, `FEM(; bundle = false, kron = false, transposition = false)`. They
hold 11 of the frequencies.

The build of record is `GetDP_jll` 3.5.2, GetDP's release candidate `getdp_4_0_0_rc2` at its commit
`c6c73876` with its commit `cba70083`, and Gmsh 4.15.2 on x86_64 Linux. The suite compares the FEM rows at 1e-6 on it.
On another build, the suite skips that comparison and warns with both builds.

| Case | System |
|---|---|
| `two_bare_wires` | two copper wires of radius 42.5 mm, 1 m apart, buried 1 m deep in earth of 0.1 Ω·m (εr 1) |
| `two_insulated_wires` | the same wires with 1 mm of insulation (εr 2.3) |
| `coaxial_circular_strands` | one coaxial cable with a core of circular strands, buried 1 m deep in earth of 100 Ω·m (εr 10) |
| `coaxial_rectangular_strands` | the same cable with a core of rectangular strands |
| `overhead_bare_wires` | two bare copper wires of radius 42.5 mm, 1 m apart, 1 m above earth of 0.1 Ω·m (εr 1) |
| `mixed_bare_wires` | the same wires at (0, 1) m and (1, −1) m, one overhead and one buried |
| `one_bare_wire` | one bare copper wire of radius 42.5 mm, 10 m above earth of 0.1 Ω·m (εr 1) |
| `one_insulated_sector` | one aluminum sector core with its PVC insulation and a PVC jacket, buried 1 m deep in earth of 100 Ω·m (εr 10) |
| `milliken_solid_segments` | one 220 kV cable with a core of six solid aluminum segments, buried 1 m deep in earth of 100 Ω·m (εr 10) |
| `three_insulated_sectors` | one 1 kV cable of three aluminum sectors and 30 copper neutral wires, buried 1 m deep in earth of 100 Ω·m (εr 10) |
| `three_cores_steel_pipe` | one 36 kV pipe-type cable of three round aluminum cores in a steel pipe, buried 1 m deep in earth of 100 Ω·m (εr 10) |

The coaxial cable, from the center out:

- The core of `coaxial_circular_strands` is 37 copper wires of 3 mm. It has a straight center
  wire and courses of 6, 12 and 18 wires at lay ratio 12.
- The core of `coaxial_rectangular_strands` is a copper center wire of 3 mm and courses of 6, 12
  and 18 copper strands of 3.0 × 3.0 mm at lay ratio 12. Each strand is bent into an annular
  sector of the same area.
- Both cores lie under 1 mm of semicon, 8 mm of XLPE and another 1 mm of semicon.
- A copper sheath of 1 mm and a PE bedding of 3 mm follow.
- The armor is 40 steel wires of 4 mm at lay ratio 10, with relative permeability 36.6, under
  a PE jacket of 4 mm.

The core of `one_insulated_sector` is one aluminum sector of a 1 kV cable of three cores. Its
outer radius is 10.24 mm and its span 119°, and arcs of 1.02 mm round its three corners. Its sides
meet 1.27 mm from its center. It measures 86.5 mm², against the nominal section of 95 mm² of the
cable's designation. A PVC layer of 1.1 mm follows its outline, and a PVC jacket of 3 mm follows
that layer.

The analytical rows of that case come from the equivalent tube of the sector: 2.585 mm to
5.849 mm, of the same area. Its resistivity gives the sector's conductance, and its
permeability gives the sector's own geometric mean distance from its outline. So the case compares
that equivalent section of a sector with FEM.

The cable of `milliken_solid_segments` has a core of six solid aluminum segments of 60° in a PE
fill of radius 31.15 mm. The sides of each segment are radial, and arcs of 1.25 mm round its outer
corners. Together the segments have 3 037.65 mm² of aluminum. The insulation is XLPE of 20.3 mm
between semicon layers of 1.6 mm and 1.3 mm. A PE binder of 0.5 mm lies under it and a PE layer of
0.3 mm over it.

The screen of that cable is 65 copper wires of 2.22 mm at lay ratio 5.5 in a PE fill. A copper
tape of 0.1 mm lies over the wires, as 24 strips of 14.5 mm side by side at the same lay ratio.
The strips cover 96 % of the circumference. A PE layer of 0.73 mm, an aluminum foil of 0.2 mm and
a PE jacket of 4.8 mm follow. The core, the screen and
the foil are the three terminals of the cable.

The cable of `three_insulated_sectors` has three cores at 0°, 120° and 240°, each the sector of
`one_insulated_sector` with its PVC layer of 1.1 mm. The layers of adjacent cores touch at their
inner ends, inside a PVC filler of radius 13.57 mm. A neutral of 30 copper wires of 1.58 mm in a
PVC fill follows, with the wire centers at 14.36 mm. A PVC jacket follows to 17.25 mm. Each core
and the neutral is a terminal of the cable.

The cable of `three_cores_steel_pipe` is the 36 kV cable of 3 × 1000 mm² in Table 1 of
Høidalen (2013). Its aluminum cores of radius 19.5 mm and 3.365e-8 Ω·m lie 120° apart, each under
XLPE to a radius of 28 mm. Each core center lies 32.33 mm from the center of the cable, the
distance at which the insulations touch. XLPE fills the steel pipe of 62 mm to 65 mm, with 7e-8 Ω·m and relative
permeability 10. A PE jacket of 5 mm follows, and each core and the pipe is a terminal.

## Files

Each case folder holds `matrices.csv`. Its comment lines give the
conductors in row and column order, and the units. Each row is one entry of one matrix:
`source` (`analytical` or `fem`), `frequency_hz`, `quantity` (`Z` in Ω/m or `Y` in S/m), `row`,
`column`, `real`, `imaginary`. The analytical rows hold 101 frequencies from 0.1 Hz to 10 MHz,
evenly spaced on a logarithmic scale. The FEM rows hold 11 of them, one per 0.8 decade.

Each case folder also holds `physical.geo`, the geometry file of the FEM run of its case. The
geometry tests compare against these files.

Computing a case again with OpenBLAS on one thread (`OPENBLAS_NUM_THREADS=1`)
gives analytical values identical to the bit. FEM meshes depend on
incidental state such as the length of the run directory's path.

## Intermediate matrices

The folders of the first six cases also hold `stages.csv`, and the folder of
`two_insulated_wires` holds `stages-gamma.csv`. They give the four matrices from which the analytical computation builds `Z`
and `Y`, at the same 101 frequencies:

- `Zin`, per conductor: the series impedance inside each cable from its conductors to its outer
  surface, in Ω/m.
- `Pin`, per conductor: the potential coefficients inside each cable in m/F.
- `Zg`, per cable: the earth-return impedance of the cables from their outer surfaces in Ω/m.
- `Pg`, per cable: the earth-return potential coefficients of the cables from their outer
  surfaces in m/F.

The reference problems of `problems.jl` computed them at `2cb64e1b9`, with the formulation of
the analytical rows of `matrices.csv`. The rows of `Zin` in the two coaxial cases come from the
commits of their rows of `Z`.
With the keyword `trace = true`, `compute` returns these
four matrices in `result.trace`.

The comment lines give the conductors and the cables in row and column order, and the units. Each
row is one entry of one matrix: `source` (`analytical`), `frequency_hz`, `matrix`, `row`, `column`,
`real`, `imaginary`.

`Z` is `Zin` plus `Zg`, whose entry for two cables adds to every pair of their conductors, and `Y`
is `jω (Pin + Pg)⁻¹`, with `Pg` added in the same way. Rebuilt so, each `stages.csv` gives the
analytical rows of its `matrices.csv` within 6e-15 of the largest diagonal entry.

`stages.csv` uses `Γ = 0`, as `matrices.csv` does. `stages-gamma.csv` prescribes the longitudinal
wavenumber `Γ_k = j·1.01·2π·f_k/c` on both earth matrices, with `c = 299792458` m/s. It changes
`Zg` and `Pg` by up to 7.5e-4 of their values and leaves `Zin` and `Pin` unchanged. A second
computation gives every data row again, byte for byte.

## Status

FEM against the analytical results, per FEM frequency, as e_Z = max|ΔZ_ij| / max|Z_ii| and
e_Y = max|ΔY_ij| / max|Y_ii|. The FEM accuracy level is 1 %.

The maxima over the 11 FEM frequencies:

| Case | e_Z | e_Y |
|---|---|---|
| `two_bare_wires` | 0.0376 % | 0.0732 % |
| `two_insulated_wires` | 0.0374 % | 0.000139 % |
| `coaxial_circular_strands` | 4.59 % | 12.2 % |
| `coaxial_rectangular_strands` | 4.59 % | 12.2 % |
| `overhead_bare_wires` | 0.0555 % | 0.0507 % |
| `mixed_bare_wires` | 0.0143 % | 0.0136 % |
| `one_bare_wire` | 0.00186 % | 0.00187 % |
| `one_insulated_sector` | 0.833 % | 1.78 % |
| `milliken_solid_segments` | 3.39 % | 0.438 % |
| `three_insulated_sectors` | 5.74 % | 40.3 % |
| `three_cores_steel_pipe` | 0.0495 % | 0.0189 % |

In the two coaxial cases, the two models represent the cable differently:

- e_Y, largest in the armor: the analytical model represents the armor wires as a tube. In the
  FEM model, the wires touch the bedding of 3 mm only at their crowns. The wedges between them
  hold a filler of relative permittivity 1.
- e_Z below about 25 Hz: the equivalent conductor of the analytical model includes the lay
  correction of the armor, and the two-dimensional model has none.
- e_Z from 25 Hz to 40 kHz: the magnetic armor wires compared with the equivalent tube.

The analytical rows include the axial fields of the helical core and armor. Above 40 kHz, e_Z is at
most 1.13 % in both cases. Without the axial terms it is at most 1.60 %.

The file `two_bare_wires/xue2021.csv` gives `analytical` and `fem` rows of `Z` and `Y` at 1 kHz
for the wires of `two_bare_wires` on a layered earth. The upper layer is 100 Ω·m and 5 m thick
with εr 10. Below it lie 10 m of 500 Ω·m with εr 20 and a half-space of 50 Ω·m with εr 5. Both
rows use the equivalent earth `:xue2021`, of 62.05 Ω·m and relative permittivity −48 962 at that
frequency.

The FEM row deviates by e_Z 0.0208 % and e_Y 0.0720 %, and the pair by 0.0376 % and 0.0732 % on its
homogeneous earth. So the field solve computes with the negative permittivity of the equivalent
layer within the FEM accuracy level. Both computations ran once.
The test suite repeats the analytical one alone.

For `one_insulated_sector`, e_Z rises from 4.90e-6 % at 0.1 Hz to 0.0947 % at 1 kHz and 0.833 %
at 10 MHz. Its e_Y is 1.78 % up to 6.31 kHz, then falls to 1.71 % at 251 kHz, 1.35 % at 1.58 MHz
and 1.16 % at 10 MHz.

For `milliken_solid_segments`, e_Y is 0.38 % from 0.1 Hz to 39.8 kHz and 0.438 % at 10 MHz, in Y22.
The analytical model treats the screen as a tube, and the copper tape over the 65 wires closes
the screen around the insulation. Its e_Z is 2.36 % at 0.1 Hz in Z22. That is the lay correction
of the screen, which the analytical equivalent conductor includes and a two-dimensional FEM
model does not.

From 158 Hz to 10 MHz, e_Z rises from 1.71 % to 3.39 % in Z22. The axial field of the helical
screen and tape gives that deviation, and a two-dimensional FEM model has no such field. Without
the axial terms, e_Z is at most 0.248 % from 1 kHz to 1.58 MHz, and 1.97 % at 10 MHz in Z11.

For `three_insulated_sectors`, e_Z is 0.00276 % at 0.1 Hz, in the self entry of the neutral, and
0.395 % at 25.1 Hz, in the entries between cores. From 158 Hz it lies in the self entries of the cores. It is 1.09 % at 158 Hz, 3.52 % at 6.31 kHz,
3.60 % at 39.8 kHz and 5.74 % at 10 MHz. At order 0, the
analytical model treats each sector as its equivalent tube. The model places each sector's
current at its centroid for terms between cores and omits the proximity effect.

Its e_Y stays at 11.3 % from 0.1 Hz to 6.31 kHz, then reaches 11.5 % at 39.8 kHz. It rises to
14.2 % at 251 kHz, 28.7 % at 1.58 MHz and 40.3 % at 10 MHz, equal in `Y11`, `Y22` and `Y33`. The largest
difference is in the self-admittance of a core. With `C_ij = Im Y_ij / ω`, FEM gives `C22` of 1096 pF/m
against the analytical 592 pF/m at all 11 frequencies. Most of the difference is between
cores. FEM gives `C21` and `C23` of −309 pF/m, against −122 pF/m analytically at all
11 frequencies.

The analytical model treats the 30 neutral wires as a tube. The insulation, the filler and
the neutral fill are the same PVC. A FEM run draws the neutral as its tube.
It gives e_Y of 11.9 % up to 6.31 kHz and 42.6 % at 10 MHz, in `Y11`.
The variant's analytical rows are those of the case. The sector taken as its tube remains the
difference between the models.

The capacitance difference `|ΔY22| / ω` stays at 504 pF/m at all 11 frequencies, while `|ΔY22|`
grows with ω. The scale of e_Y is the largest magnitude on the analytical diagonal, here `|Y44|`
of the neutral. That scale grows with ω at every frequency, in proportion to ω below 1 kHz.
At high frequency, `|Y44| / ω` falls. This fall raises e_Y.

For `three_cores_steel_pipe` at order 20, e_Z stays below 0.0014 % up to 1.58 MHz and reaches
0.0495 % at 10 MHz, in the self entries of the cores. Its e_Y stays below 0.00075 % up to
39.8 kHz. In Y44 it reaches 0.00372 % at 251 kHz, 0.0130 % at 1.58 MHz and 0.0189 % at 10 MHz. Both deviations lie
within the FEM accuracy level of 1 %.

## Cable systems of the case scripts

The files `<case>/problem.jl` declare seven more cable systems, and the scripts in `test/manual/cases/` compute them.
Each script writes a `matrices.csv` in the columns above, under `.linecablemodels/cases/<case>/<yyyymmdd-HHMMSS>/` in
the current directory. The files `<case>/matrices.csv` hold those rows. Six of them hold `analytical` rows of
`CoaxialFormulation(bundle = false, kron = false, transposition = false)` at the 101 frequencies and `fem` rows of `FEM`
with the same options at 11 of them. Each conductor of a cable is a terminal of its own. The suite compares the
`analytical` rows of the seven systems with the package, at 1e-12 of the largest diagonal entry.

The `fem` rows of `cable_220kv_milliken_1x2500_252_trefoil` stop at the ninth of the 11 frequencies, 251 kHz. The solution
on the mesh of its 1098 pressed wires takes 30 GB there. On the coarser mesh of `a440c6f04` it took 41 GB at 1.58 MHz.

The seventh, `cable_30kv_630mm2_trefoil`, computes the cables of the example `examples/cable_30kv_630mm2_trefoil.jl` at
the 50 multiples of 50 Hz up to 2500 Hz. Both formulations remove its grounded screens by Kron reduction and transpose its phases.
Every system lies in earth of 100 Ω·m (εr 10). The problem and the FEM formulation of each script gave the
FEM rows, with Gmsh 4.15.2 and `GetDP_jll` 3.5.2 on x86_64 Linux. Run each script from the repository
root as `julia --project=docs test/manual/cases/<case>.jl`.

| Case | System |
|---|---|
| `cable_30kv_630mm2_trefoil` | three 18/30 kV cables with a solid aluminum core of 630 mm² and a copper screen 0.3 mm thick, in trefoil with the cables in contact, the lower two at 1 m depth |
| `cable_30kv_na2xs2y_630mm2_trefoil` | three 18/30 kV cables with a stranded aluminum core of 630 mm² and a screen of 60 copper wires under a copper tape, in trefoil with the cables in contact, about 1 m deep |
| `cable_132kv_630mm2_flathor` | three 132 kV cables with a stranded copper core of 630 mm², a screen of 19 copper wires under a copper tape and an aluminum tape under the jacket, 0.5 m apart in a row at 1 m depth |
| `cable_18kv_1000mm2_trefoil` | three 18 kV cables with a stranded aluminum core of 1000 mm², a screen of 49 copper wires under a copper tape and an aluminum tape under the jacket, in trefoil with 1.1 diameters between centers, about 1 m deep |
| `cable_380kv_2000mm2_flatver` | three 380 kV cables with a stranded copper core of 2000 mm², a screen of 14 copper wires under a copper tape and an aluminum tape under the jacket, 0.5 m apart in a column from 1 m to 2 m depth |
| `cable_220kv_milliken_1x2500_252_trefoil` | three 220 kV cables with a segmental aluminum core of 2500 mm², a screen of 65 copper wires and an aluminum foil, in trefoil about 1 m deep |
| `cable_640kv_2000mm2_bipole` | two 640 kV cables with a stranded copper core of 2000 mm², a lead screen and an aluminum tape, 1 m apart, 1 m deep |

Each stranded core has a central wire and courses of 6, 12, 18 and 24 wires. In the core of
`cable_640kv_2000mm2_bipole`, every course starts at the same angle. In the other cores, the courses of 12 and 24 wires
start half a pitch from the others.

The core of `cable_220kv_milliken_1x2500_252_trefoil` is the core of `milliken_solid_segments`
with 61 wires in each of its six segments. The sector of a segment presses its wires, and each wire keeps its area.
The wires run straight and fill 82 % of the circle of the core.

The core of `cable_640kv_2000mm2_bipole` has the 61 wires of the other stranded cores in a circle with a radius of
26.9 mm, which presses them. They fill 90 % of it. That diameter, 53.8 mm, gives the nominal 2000 mm² a fill of 88 %.
Table 20 of the ABB user's guide of XLPE land cable systems (revision 5) gives that fill. Its compacted round
conductors of 630 mm² and 1000 mm² have diameters of 30.2 mm and 37.9 mm. Its conductors of 2000 mm² have a diameter
of 54.4 mm.

FEM against the analytical rows gives these maxima of e_Z and e_Y over the FEM frequencies, with the frequency and the
entry of each maximum and the RMS over the frequencies:

| Case | e_Z | At | RMS | e_Y | At | RMS |
|---|---|---|---|---|---|---|
| `cable_30kv_630mm2_trefoil` | 5.16 % | 400 Hz, (1,1) | 3.32 % | 4.15e-6 % | 50 Hz, (1,1) | 4.15e-6 % |
| `cable_30kv_na2xs2y_630mm2_trefoil` | 9.02 % | 10 MHz, (2,2) | 4.87 % | 18.6 % | 251 kHz, (4,4) | 17.9 % |
| `cable_132kv_630mm2_flathor` | 1.66 % | 1 kHz, (4,4) | 1.10 % | 91.6 % | 10 MHz, (5,5) | 90.8 % |
| `cable_18kv_1000mm2_trefoil` | 7.97 % | 10 MHz, (2,2) | 4.48 % | 87.3 % | 10 MHz, (5,5) | 86.4 % |
| `cable_380kv_2000mm2_flatver` | 2.21 % | 158 Hz, (4,4) | 1.16 % | 95.0 % | 10 MHz, (5,5) | 94.1 % |
| `cable_220kv_milliken_1x2500_252_trefoil` | 8.55 % | 251 kHz, (2,2) | 5.14 % | 37.4 % | 251 kHz, (5,5) | 36.9 % |
| `cable_640kv_2000mm2_bipole` | 0.537 % | 10 MHz, (4,5) | 0.239 % | 0.0410 % | 10 MHz, (2,3) | 0.0168 % |

The coaxial formulation takes a screen of wires with its copper tape as one tube. The tube shields the field between
the wires. The capacitance of the wires surrounded by the tape stays out of the analytical `Y`, while the FEM
keeps it. Up to 1 kHz, this limitation of the coaxial formulation gives e_Y of 17.8 % in
`cable_30kv_na2xs2y_630mm2_trefoil`. In the three cases with an aluminum tape over the screen, it gives 90.6 %, 86.2 %
and 93.9 %.

In the two cases with the cables in contact, the FEM model separates the outlines by a film of earth of 1e-3 of the sum
of their radii, 0.053 mm and 0.058 mm, as [Finite element solver](../../docs/src/fem.md) describes. The analytical rows
take the declared placements.

The analytical rows correct the impedance of the helical core and screen wires for their lays, and the two-dimensional
FEM model has no lay. With every lay straight in the analytical rows (lay ratio 10⁶), the maximum e_Z of the two flat
formations is 1.71 % and 2.18 %. It lies in core entries at 10 MHz. The maximum e_Z of the two
trefoils is 7.28 % for `cable_18kv_1000mm2_trefoil` and 8.62 % for `cable_30kv_na2xs2y_630mm2_trefoil`, at 10 MHz. A FEM run of
`cable_132kv_630mm2_flathor` with straight lays gives its `fem` rows again within 7.5e-10 of the largest diagonal entry,
at 0.1 Hz and 10 MHz.

In an analytical run of `cable_132kv_630mm2_flathor` with straight lays, the 61 core wires become one solid copper core
of their area, inside the same fill. Its e_Z exceeds the stranded core's at every FEM frequency from 0.1 Hz to
39.8 kHz, at most 1.81 % at 158 Hz.

Both trefoils keep their e_Z at 10 MHz from the proximity of the cables. The coaxial formulation distributes the
current of each conductor uniformly around its axis, and the FEM resolves the currents that the neighbors induce. With
the cables five diameters apart and straight lays, e_Z is at most 0.970 % in both, at 10 MHz.

For `cable_220kv_milliken_1x2500_252_trefoil`, e_Y is 37 %. Its screen is the 65 wires of `milliken_solid_segments`
without the copper tape. The analytical model treats the wires as a tube 0.73 mm from the aluminum foil. The round
wires touch the PE layer under the foil only at their crowns.

The e_Z of that case, 2.69 % at 0.1 Hz, is the lay correction of its screen. From 158 Hz, its e_Z comes from the
proximity of the cables and from the axial field of the screen, which the FEM model does not have. Without the axial
terms, e_Z is at most 5.96 %, at 251 kHz in (3,3). Without them and with the cables five diameters apart, e_Z is at most
0.484 % at 158 Hz, 1 kHz, 39.8 kHz and 251 kHz.

For `cable_640kv_2000mm2_bipole`, e_Z stays below 0.30 % up to 1.58 MHz. With a straight lay in the analytical rows
(lay ratio 10⁶), e_Z is at most 0.780 %, at 10 MHz in the core. Its RMS is 0.240 %.

For `cable_30kv_630mm2_trefoil`, the script also compares the positive-sequence parameters `z1 = zs - zm` and
`y1 = ys - ym`. FEM against the analytical rows, the resistance `R1` deviates by +5.58 % at 50 Hz, -12.6 % at 650 Hz and
-5.63 % at 2500 Hz. The reactance `X1` deviates by -7.83 % at 250 Hz to +1.43 % at 2000 Hz, and the susceptance `B1` by
less than 0.0001 % at every frequency. These deviations come from the proximity of the touching cables. With the cables five
diameters apart, e_Z is at most 0.0549 %, and `R1` and `X1` lie within 0.11 % and 0.094 % of the analytical values.

## Sector core against its equivalent tube

One copper sector core is alone in its cable, 10 m above earth of 100 Ω·m (εr 10):
`SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))`. Its sides meet
1.15 mm from its center, and fillets of 1.5 mm round its three corners. Its area is 83.59 mm² and
its perimeter 35.51 mm.

Ametani's equivalent tube has the same area and perimeter. Its inner radius is 2.311 mm and its
outer radius 5.652 mm, with an insulator in its hole. The table compares the FEM of the core with
the coaxial formulation of the tube. The FEM of the tube against its coaxial formulation is the
control.

| Frequency | Core: e_Z | Core: e_Y | Control: e_Z | Control: e_Y |
|---|---|---|---|---|
| 0.1 Hz | 0.00674 % | 0.448 % | 1.13e-4 % | 5.17e-4 % |
| 1 Hz | 0.0669 % | 0.448 % | 1.23e-4 % | 5.21e-4 % |
| 10 Hz | 0.513 % | 0.448 % | 3.48e-4 % | 5.18e-4 % |
| 100 Hz | 0.907 % | 0.448 % | 4.21e-4 % | 5.13e-4 % |
| 1 kHz | 0.649 % | 0.448 % | 2.70e-4 % | 5.00e-4 % |
| 10 kHz | 0.433 % | 0.448 % | 4.29e-4 % | 4.58e-4 % |
| 100 kHz | 0.432 % | 0.448 % | 0.00136 % | 7.80e-4 % |
| 1 MHz | 0.438 % | 0.443 % | 0.00123 % | 0.00118 % |

The core and the tube agree within the FEM accuracy level at every frequency. The mesh of the core
has the node counts of its curves and the interior size of a conductor, with four-sided patches
along its outline, as [Finite element solver](../../docs/src/fem.md) describes. At 0.1 Hz, the
resistance of the core is 0.0001 % above `ρ/A` plus the earth return resistance `ωμ₀/8`. Each
computation ran once.

## Internal approximation

The formula `:wedepohl1973` approximates the surface impedances of `:schelkunoff1934` by the closed
forms of its paper. The copper sheath of the coaxial cases has inner radius 20.5 mm and outer radius
21.5 mm. Its relative deviation over the 101 frequencies of the analytical rows is:

| Surface | Maximum | At | RMS |
| --- | --- | --- | --- |
| `inner` | 1.55e-4 | 11 kHz | 5.95e-5 |
| `outer` | 1.49e-4 | 11 kHz | 5.68e-5 |
| `transfer` | 2.75e-4 | 10 MHz | 1.39e-4 |

The derivation of the paper takes the curvature of the sheath as constant across its wall.

The formula enters `Z` alone, and `Y` of each reference is unchanged to the bit. With
`internal_impedance = :wedepohl1973`, the largest scaled deviation of `Z` from the reference is:

| Case | Scaled difference in Z | At |
| --- | --- | --- |
| `two_bare_wires` | 1.43e-3 | 14 Hz |
| `two_insulated_wires` | 1.43e-3 | 14 Hz |
| `coaxial_circular_strands` | 1.12e-3 | 275 Hz |
| `coaxial_rectangular_strands` | 1.06e-3 | 229 Hz |
| `overhead_bare_wires` | 1.42e-3 | 14 Hz |
| `mixed_bare_wires` | 1.42e-3 | 14 Hz |

Each maximum lies near `|m r| = 3.5`, in the solid conductor. The paper gives that value for the largest
error of the reactive part of its form for a solid conductor.

## Earth-return formulas

Each earth-return formula of this section has one file in each case folder whose pairs it treats,
named after the formula. The file gives the matrix `Zg` of the formula, and `Pg` where the formula
gives it, in the form of `stages.csv`, at the same 101 frequencies. The reference problem of
`problems.jl` computed it with `trace = true`, at `2cb64e1b9`.

| Files | Formulation |
| --- | --- |
| `gary1976.csv` of `overhead_bare_wires` | `earth_impedance = :gary1976` |
| `wedepohl1973.csv` of `two_bare_wires`, `two_insulated_wires` and the two coaxial cases | `earth_impedance = :wedepohl1973` |
| `saad1996.csv` of those four cases | `earth_impedance = :saad1996` |
| `carson1926.csv` of `overhead_bare_wires` | `earth_impedance = :carson1926` |
| `wise1934.csv` of `overhead_bare_wires` | `earth_impedance = :wise1934` |
| `wise1948.csv` of `overhead_bare_wires` | `earth_admittance = :wise1948` |
| `pollaczek1926.csv` of `two_bare_wires`, `two_insulated_wires` and the two coaxial cases | `earth_impedance = :pollaczek1926` |
| `pollaczek1926.csv` of `mixed_bare_wires` | `earth_impedance = (air = :carson1926, earth = :pollaczek1926, mixed = :pollaczek1926)` |
| `papadopoulos2010.csv` of `two_bare_wires`, `two_insulated_wires` and the two coaxial cases | `earth_impedance = :papadopoulos2010, earth_admittance = :papadopoulos2010` |
| `xue2018.csv` of `two_bare_wires`, `two_insulated_wires` and the two coaxial cases | `earth_impedance = :xue2018, earth_admittance = :xue2018` |
| `xue2018-gamma.csv` of `two_insulated_wires` | those two slots, with the `Γ_k` of `stages-gamma.csv` |
| `lucca1994.csv` of `mixed_bare_wires` | `earth_impedance = (air = :gary1976, earth = :saad1996, mixed = :lucca1994)` |
| `ametani2009.csv` of `mixed_bare_wires` | `earth_impedance = (air = :gary1976, earth = :saad1996, mixed = :ametani2009)` |

These formulas give `Zg` alone, so each `Pg` and `Y` is that of the reference. The table gives the
deviation e_Z of `Z`. Its maximum and RMS over the 101 frequencies compare with the `analytical`
rows of `matrices.csv`. The last column compares with the `fem` rows over the 11 FEM frequencies:

| Formula | Case | Maximum | RMS | Maximum against FEM |
| --- | --- | --- | --- | --- |
| `:gary1976` | `overhead_bare_wires` | 0.0285 | 0.00748 | 0.028 |
| `:wedepohl1973` | `two_bare_wires` | 62.2 | 12 | 62.2 |
| `:wedepohl1973` | `two_insulated_wires` | 61.5 | 11.9 | 61.5 |
| `:wedepohl1973` | `coaxial_circular_strands` | 0.111 | 0.0213 | 0.112 |
| `:wedepohl1973` | `coaxial_rectangular_strands` | 0.111 | 0.0213 | 0.112 |
| `:saad1996` | `two_bare_wires` | 0.568 | 0.126 | 0.568 |
| `:saad1996` | `two_insulated_wires` | 0.565 | 0.126 | 0.565 |
| `:saad1996` | `coaxial_circular_strands` | 0.0613 | 0.0119 | 0.0664 |
| `:saad1996` | `coaxial_rectangular_strands` | 0.0613 | 0.0119 | 0.0664 |
| `:carson1926` | `overhead_bare_wires` | 0.0285 | 0.00422 | 0.028 |
| `:wise1934` | `overhead_bare_wires` | 0.0285 | 0.00422 | 0.028 |
| `:pollaczek1926` | `two_bare_wires` | 0.568 | 0.126 | 0.568 |
| `:pollaczek1926` | `two_insulated_wires` | 0.565 | 0.126 | 0.565 |
| `:pollaczek1926` | `coaxial_circular_strands` | 0.0633 | 0.0116 | 0.0683 |
| `:pollaczek1926` | `coaxial_rectangular_strands` | 0.0633 | 0.0116 | 0.0683 |

Each deviation follows from the approximation of the formula:

- `:gary1976` replaces the interface integral by an image at a complex depth.
- `:wedepohl1973` keeps the low orders of an expansion in `m`, within `|m D| < 0.25` and
  `|m r| < 0.25` by its source.
- `:saad1996` approximates the interface integral in closed form, and it takes each cable as a
  filament of the exterior radius.
- `:carson1926` leaves out the displacement currents of the air and the earth. Its deviation grows
  with frequency.
- `:wise1934` is the integral of `:carson1926` at `eps_r = 1`, so the two share their cause.
- `:pollaczek1926` takes each cable as a filament and leaves out both displacement currents.

The implementation at commit `88f5de54` stops the integral at `λ = 1` 1/m and includes the displacement
current of the air in its root. It differs from `:carson1926` by 0.0105 of the largest diagonal entry
of `Zg` at 13.2 kHz, where the stop of the integral acts. At 10 MHz, where the air acts, it differs by
0.0281.

A mixed formula gives the entries of a pair across the interface, so the air and earth places give
the other entries of `Zg`. The table gives e_Z of `mixed_bare_wires` for each mixed formula, under
two selections of those places. With `:martins2026` in them, e_Z is the deviation of the mixed
entries alone:

| Mixed place | Air and earth places | Maximum | RMS | Maximum against FEM |
| --- | --- | --- | --- | --- |
| `:lucca1994` | `:gary1976`, `:saad1996` | 0.0921 | 0.0502 | 0.0921 |
| `:lucca1994` | `:martins2026` | 0.0907 | 0.0427 | 0.0874 |
| `:ametani2009` | `:gary1976`, `:saad1996` | 0.0921 | 0.0305 | 0.0921 |
| `:ametani2009` | `:martins2026` | 0.0258 | 0.0122 | 0.0238 |
| `:pollaczek1926` | `:carson1926`, `:pollaczek1926` | 0.0921 | 0.0277 | 0.0921 |
| `:pollaczek1926` | `:martins2026` | 0.000341 | 0.000139 | 0.000343 |

At 631 kHz the mixed entry of `Zg` is `-4.61e-4 + 6.80e-4j` Ω/m under `:martins2026`,
`5.98e-2 + 6.35e-2j` under `:lucca1994` and `-3.03e-4 + 5.10e-4j` under `:ametani2009`. `:lucca1994`
and `:ametani2009` differ by at most 0.101 of the largest diagonal entry of `Zg`, at 13.2 kHz.

Each deviation of a mixed formula follows from its approximation:

- `:lucca1994` takes an image at a complex depth and one correction term. Its logarithm does not
  decay with depth.
- `:ametani2009` multiplies that logarithm by the decay `exp(-h_g / p)` over the depth `h_g`.

`:pollaczek1926` in the mixed place is the integral that the two others approximate. Against it,
`:lucca1994` differs by at most 0.0911 of the largest diagonal entry of `Zg`, at 22.9 kHz. `:ametani2009`
differs by at most 0.0258, at 2.51 kHz. At commit `88f5de54` the buried integral stops at `λ = 1` 1/m. On
`two_bare_wires` it differs from `:pollaczek1926` by at most 0.0125 of the largest diagonal entry of `Zg`,
at 9.12 kHz.

`:papadopoulos2010` gives `Zg` and `Pg`, so `Z` and `Y` both follow from it. The table gives e_Z and e_Y.
Their maximum and RMS over the 101 frequencies compare with the `analytical` rows of `matrices.csv`. The
last two columns compare with the `fem` rows over the 11 FEM frequencies:

| Case | e_Z maximum | e_Z RMS | e_Y maximum | e_Y RMS | e_Z against FEM | e_Y against FEM |
| --- | --- | --- | --- | --- | --- | --- |
| `two_bare_wires` | 0.568 | 0.126 | 1.95 | 0.374 | 0.568 | 0.791 |
| `two_insulated_wires` | 0.565 | 0.126 | 0.00202 | 0.000336 | 0.565 | 0.00202 |
| `coaxial_circular_strands` | 0.0822 | 0.017 | 0.0668 | 0.0249 | 0.0871 | 0.124 |
| `coaxial_rectangular_strands` | 0.0822 | 0.017 | 0.0668 | 0.0249 | 0.0871 | 0.124 |

`e_Z` follows from the filament and from the longitudinal constant. `e_Y` follows from the term `G` of
equation (6c) of the source. On `two_bare_wires`, that term of a diagonal entry is 5 to 6 times the rest
of the entry below 1 kHz. On `coaxial_circular_strands` it is 2.0 times the rest at 0.1 Hz. The source
writes the direct and image term as a spectral integral. Its cosine converges only conditionally at
equal depths, so the formula takes that term in closed form.

The logarithm in `G` stops at `|κ₂ ŷ₁/ŷ₂|` or at `k₀ √(ε_r - 1)`, the larger of the two, so `Pg` is
sensitive to `eps_r` near 1 at low frequency. At 0.1 Hz on `two_bare_wires` a diagonal entry moves by
11 % from `eps_r = 1` to `1 + 1e-9`, and by 39 % to `eps_r = 2`.

At commit `88f5de54` the integral of `Zg` stops at `λ = 1` 1/m, and the direct and image term has
`√(s μ₂ ŷ₂)` in place of `√(s μ₂ σ₂)`. The table gives the deviation of its `Zg` and `Pg` from those of
`:papadopoulos2010`, as a fraction of the largest diagonal entry of the matrix:

| Case | `Zg` maximum | At | `Pg` maximum | At |
| --- | --- | --- | --- | --- |
| `two_bare_wires` | 0.0125 | 9.12 kHz | 4.33e-5 | 10 MHz |
| `two_insulated_wires` | 0.0125 | 9.12 kHz | 4.41e-5 | 10 MHz |
| `coaxial_circular_strands` | 0.0539 | 10 MHz | 0.0589 | 10 MHz |
| `coaxial_rectangular_strands` | 0.0539 | 10 MHz | 0.0589 | 10 MHz |

`:wise1948` gives `Pg` alone, so `Z` is that of the reference. The table gives the deviation e_Y of `Y`.
Its maximum and RMS over the 101 frequencies compare with the `analytical` rows of `matrices.csv`. The
last column compares with the `fem` rows over the 11 FEM frequencies:

| Case | Maximum | RMS | Maximum against FEM |
| --- | --- | --- | --- |
| `overhead_bare_wires` | 0.0202 | 0.00297 | 0.0198 |

`:wise1948` is another quantity than `:martins2026`. It is a scalar potential coefficient under a
longitudinal constant fixed at that of the air. `:martins2026` gives the mean of the integrated vertical
field referred to infinite depth at `Γ = 0`.

Each corrects the ideal images. Over 100 Ω·m with `eps_r = 10`, the ratio of the correction of
`:martins2026` to that of `:wise1948` is 0.298 - 0.00284j at 0.1 Hz. At 10 MHz it is 0.0363 - 0.876j. At low
frequency they have the same sign, and that of `:wise1948` is the larger.

`:xue2018` gives `Zg` and `Pg`. The table compares them with `stages.csv`, and on its last row with
`stages-gamma.csv`, as a fraction of the largest diagonal entry of the matrix at each frequency. It gives
the maximum and RMS over the 101 frequencies:

| Case | `Zg` maximum | `Zg` RMS | `Pg` maximum | `Pg` RMS |
| --- | --- | --- | --- | --- |
| `two_bare_wires` | 0.568 | 0.126 | 0.568 | 0.126 |
| `two_insulated_wires` | 0.582 | 0.129 | 0.582 | 0.129 |
| `coaxial_circular_strands` | 0.00201 | 0.000364 | 0.00198 | 0.000361 |
| `coaxial_rectangular_strands` | 0.00201 | 0.000364 | 0.00198 | 0.000361 |
| `two_insulated_wires`, `Γ_k` | 0.582 | 0.129 | 0.582 | 0.129 |

The deviation follows from the finite radius. `:xue2018` takes each cable as a filament, and
`:martins2026` closes the current on its circumference. At low frequency the deviation falls with the
square of the radius times the square of the filament's logarithm, in `Zg` and in `Pg`. So `Pg` refers
to the same infinite depth as `:martins2026`.
