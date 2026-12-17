# v0.3-A — reaction-resolved quench budget

Status: verified numerical execution and artifact audit. The existing verified v0.2-B results are unchanged.

## Question
Which individual elementary reactions account for the difference in CO inventory between cooling cases? How do OH abundance, reversible CO chemistry, equilibrium CO and NO/NO2 inventories evolve? Attribution is not a kinetic sensitivity or causal intervention study.

## Method
Reuse the 2 ms actual-inventory PSR, 10 ms PFR, frozen air mixing and constant-pressure wall-cooling model. For each species i and reaction j integrate nu_ij times net reaction progress rate, converted from kmol/m3/s to mol/kg primary products/s using 1000(1+r)/rho. Use the signed product-minus-reactant stoichiometric coefficient; report forward and reverse gross production/destruction separately. For NOx use the molar NO+NO2 sum, not a regulatory mass basis. A reaction that interconverts NO and NO2 has zero net stoichiometry for the sum.

Use logarithmic early-time and linear later-time samples, at 800 and 1600 points per grid segment. At 1, 5 and 20 ms compare integrated reaction sum against independently calculated species inventory difference. Fine closure gate: absolute residual <= 2e-10 mol/kg + 0.003 times max(initial inventory, final inventory, absolute delta, 1e-10). Refinement gate: coarse/fine integrated net differences <= twice that tolerance. These tolerances apply to signed budgets, not every tiny reaction term. Track separate parcel mass, elemental, pressure and energy closure. Re-run the v0.2-B model and compare endpoint T and pollutant inventories. Keep all reaction indices and equations (including duplicates); rank by absolute net contribution, not gross cycling.

Report fixed-T,P equilibrium CO as a thermodynamic reference at checkpoints; this is not the trajectory state or an assumption of equilibration. CO gross-turnover time = inventory / gross destruction rate, not net relaxation time. OH mole fraction is descriptive. CO+OH reaction identification uses reactant/product dictionaries in either direction. A signed contribution fraction may exceed one or be negative when reactions cancel. Do not equate signed attribution with rate sensitivity.

## Cases
Four preselected pairs of fuel/pressure/phi/air ratio: 20 bar, phi .55, air .25, methane and 30% H2; 5 bar, phi .45, air .5, methane and 30% H2. These cover the representative and high-retention cases from v0.2-B, not a random sample. Each has 0/100/500 kW/(kg K) cooling, for 12 trajectories plus 12 refinement trajectories. 180 closure records (5 species x 3 times x 12 cases), 144 endpoint comparisons against the earlier model.

## Reproduce
```sh
python -m pytest -q -W error tests/test_reaction_budget.py
python scripts/run_reaction_budget.py
python scripts/plot_reaction_budget.py
```
Full reaction budgets, ranked contributions, CO+OH budget, refinement, trace, equilibrium snapshots, endpoint checks and manifest go to results/reaction_budget; figures to figures/reaction_budget.

## Verified numerical evidence

Source commit `4205cb8de2ac40a98752fce2262054807b146fe2`. [Successful reaction-budget CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49940026966), [full artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49940026966/artifacts/17064871764), [full regression](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49940026949). Nine new tests passed with warnings treated as errors; 41 tests passed in the full regression. The quench and residence regressions also passed. All 12 primary trajectories and 12 sampling-refinement trajectories completed. Downloaded archive SHA-256: 82b8f325788b71c2fce2f4e0a4e9319efe22c4c6485f43c1a0dd70bc16e4beed.

| Check | Result |
|---|---:|
| Integrated budget closure rows passing | 180/180 |
| Previous-model endpoint checks | 144/144 |
| Reaction contribution records | 8,820 |
| Maximum scaled inventory closure residual | 2.11735e-5 |
| Maximum absolute inventory closure residual (mol/kg primary) | 1.94682e-7 |
| Maximum coarse/fine scaled net-budget difference | 6.43221e-5 |
| Maximum scaled parcel energy residual | 3.89580e-7 |
| Maximum temperature discrepancy from v0.2-B (K) | 8.55882e-6 |

The independently reconstructed sum of stored per-reaction net contributions differs from the stored integrated budget by at most 5.42e-16 mol/kg primary.

### CO oxidation

GRI-Mech reaction index 98 (zero-based), CO + OH <=> CO2 + H, accounts for 99.4337–99.8208% of the net CO inventory reduction across the 36 selected endpoint budgets. This is signed net attribution, not an uncertainty interval or a reaction sensitivity. Other reactions contribute the remainder. For the representative methane case (20 bar, primary phi 0.55, air ratio 0.25, 5 ms):

| Specific conductance (kW/kg/K) | Temperature (K) | OH mole fraction | CO+OH fraction of net CO removal | Equilibrium CO (mol/kg primary) |
|---|---:|---:|---:|---:|
| 0 | 1687.275 | 1.267901e-4 | 0.994387 | 7.712334e-5 |
| 100 | 1375.458 | 1.143948e-5 | 0.994545 | 8.286548e-7 |
| 500 | 832.936 | 3.876864e-7 | 0.995141 | 8.587493e-14 |

The intermediate cooling state has a reduced equilibrium CO reference while retaining some OH. Under strong cooling the OH abundance is much lower and actual CO is far above its fixed-temperature equilibrium reference. These diagnostics are consistent with kinetically inhibited approach to equilibrium. They do not establish that OH abundance alone causes the difference; reaction-rate intervention and alternative mechanisms are distinct tests.

### NO2 pathways

In the selected lean H2 case (5 bar, 30 vol% H2, primary phi 0.45, air ratio 0.5, 500 kW/kg/K, 20 ms), the largest signed integrated NO2 contributions include HO2 + NO <=> NO2 + OH (+2.555705e-5 mol/kg primary), NO + O + M <=> NO2 + M (+8.351552e-6), NO2 + O <=> NO + O2 (-4.378644e-6) and H + NO2 <=> NO + OH (-3.375605e-7). This is one selected trajectory, not a universal ranking. These conversions do not directly change the molar NO+NO2 sum when the reaction simply transfers between NO and NO2.

The full 17-file artifact contains nine output files and eight figures. Rounded summary and provenance are committed under results/verified-v0.3a/. The complete raw output remains in the CI artifact, subject to retention.

## Limits
No mechanism perturbation, flame geometry, finite-rate turbulent mixing, experimental validation, or engine emissions calibration. GRI-Mech 3.0 at 20 bar remains an extrapolative model. Gross fluxes may be large near equilibrium despite small net fluxes. No claim that OH concentration alone explains the CO outcome. Selected trajectories are exploratory post-result diagnostics, not independent validation. The above numerical conclusions apply only to the investigated GRI-Mech trajectories.
