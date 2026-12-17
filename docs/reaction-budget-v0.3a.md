# v0.3-A — reaction-resolved quench budget

Status: implementation pending numerical verification. The existing verified v0.2-B results are unchanged.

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

## Limits
No mechanism perturbation, flame geometry, finite-rate turbulent mixing, experimental validation, or engine emissions calibration. GRI-Mech 3.0 at 20 bar remains an extrapolative model. Gross fluxes may be large near equilibrium despite small net fluxes. No claim that OH concentration alone explains the CO outcome. Selected trajectories are exploratory post-result diagnostics, not independent validation. No numerical conclusions before CI verification.
