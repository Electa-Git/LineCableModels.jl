# Data of the presentation

The cells of the presentation read these files and compute nothing else. The values are those of the paper
"Robust Harmonic Hosting Capacity Considering Parameter Uncertainty" (Van Acker, Martins-Britto and Ergun) and of
the studies in `examples/rhhc-variants/` of HarmonicPowerModels.jl, which computed them with LineCableModels.jl.

| File | Content | Taken from |
| --- | --- | --- |
| `inputs.tsv` | the 39 physical inputs of the IEEE 30-bus cables and lines, one per row, with the columns described below | the screen of Table II at 50, 650 and 1250 Hz, the register `data/register/inputs.csv`, and `output/ieee30-full-exact-findings.txt` |
| `models.tsv` | the four network models of Fig. 3: nominal and robust hosting capacity, iterations, solve time on 10 threads, parallel resonances at the nominal point, ratio of the two hosting capacities per harmonic | `output/ieee30-{tom,u33,physical,full}-exact.txt` |
| `zero_sequence.dat` | nominal and robust hosting capacity per harmonic, 2 to 50, of the five earthing variants of Fig. 1 | the paper, `data/zero_sequence.dat` |
| `scaling_branch.dat` | resistance and reactance of a 500 mm² cable and a Lion line, physical relative to the rule R√h and Xh, Fig. 4(a) | the paper, `data/scaling_branch.dat` |
| `scaling_z.dat` | driving-point impedance magnitude at bus 3, physical and scaled, in pu, Fig. 4(b) | the paper, `data/scaling_z.dat` |

In `zero_sequence.dat`, the columns `na` to `ne` are the nominal and `ra` to `re` the robust hosting capacity of the
variants: YNyn0 with solidly earthed 33 kV stars, YNyn0 with the 33 kV stars earthed through 19.05 Ω, Dyn11, YNd11,
and YNy0 with every 33 kV star unearthed. The column `seq` gives the sequence of the harmonic, with 1 for
positive, 2 for negative and 0 for zero.

In `inputs.tsv`, `interval` and `basis` give the interval of each input and the source of its bounds. The column
`change` is the largest relative change of the sequence parameter `parameter`, at the frequency `Hz`, when the input
alone moves to an end of its interval. The column `admitted` says whether the input is a coordinate of the box, and
`corner` and `corner_value` give its end at the worst corner of the binding limit.
