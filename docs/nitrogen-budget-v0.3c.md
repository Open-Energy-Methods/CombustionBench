# v0.3-C — stage-resolved nitrogen chemistry

Status: verified numerical execution, including the corrected PSR residual reporting.

## Question
Where does net NO+NO2 form across the PSR, PFR and post-mix cooling parcel, and how much of the NO2 change is redistribution rather than net creation of the combined inventory? Compare the two accepted mechanisms at four selected v0.3-A operating conditions.

## Definitions and method
All inventories are mol N atoms/kg original primary products. N2 and N2O carry two N atoms per molecule; NO and NO2 one each. The disjoint pools N2, NO, NO2, N2O and all other nitrogen-containing species exhaust the mechanism's nitrogen atoms. NOx is the separate derived sum NO+NO2; total_N is the separate derived sum of disjoint pools. No N2O or HCN is counted in NOx. Do not equate this molar basis with measured regulatory NOx.

For the steady open PSR, the integrated-equivalent reaction source is the steady net progress rate times the actual mass residence time, converted with 1000/rho; compare against fresh-to-PSR inventory change. This is a steady control-volume balance, not a time history of a startup. For the closed adiabatic PFR parcel and post-mixing cooled parcel integrate signed progress rates along the simulated trajectory using 1000 times mixed/primary mass ratio divided by density. Compute nitrogen-atom stoichiometric contributions from the mechanism itself. Compare independently calculated final inventory against the integrated budget. Frozen mixing is a separate balance that explicitly counts nitrogen added by dilution air. Both mechanisms generate their own fresh and hot states, without artificial species mapping.

Assign mutually exclusive reaction families using exact reversible net stoichiometric signatures (common spectator species cancel). The named extended Zeldovich reactions are N2+O <=> N+NO, N+O2 <=> NO+O, N+OH <=> NO+H. Separate NO+HO2, NO+O association, NO2+O and NO2+H exchange; classify remaining net NO/NO2 interconversion and other NOx transfer by stoichiometry. Unassigned reactions fall into other_N_chemistry. Named groups are reaction sets, not exclusive atom-traced thermal/prompt pathways; do not identify their signed budgets with kinetic sensitivities or causal fractions. Duplicates retain distinct reaction indices.

## Campaign and acceptance
GRI30 and CRECK159; 20 bar primary phi .55 and air .25, 5 bar primary phi .45 and air .5; methane and 30 vol% H2 at both conditions. Eight PSR balances and eight 10 ms PFR trajectories; 24 quench trajectories at 0/100/500 kW/(kg K), evaluated at 1/5/20 ms. 88 stage checkpoints, 616 inventory closure checks, 320 prior-model endpoint field comparisons, 56 frozen mixing checks. Repeat PFR and quench trajectories at 800/1600 sampling points per segment with logarithmic early time. Verify every family contribution against the refinement tolerance, inventory closure and independent parcel heat integration. Inventory tolerance 2e-8 mol/kg plus 0.003 times the inventory scale (use the actual change rather than bulk inventory for N2 and total N); family refinement tolerance 4e-8 + .006 times max absolute contribution. Endpoint comparison tolerance 0.001 K or 1e-9 mol/kg + .001 relative. No unverified rows are accepted. Numerical and mechanism provenance are recorded.

## Verified numerical evidence

[Successful corrected workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49954061322), source commit `3f25ddd264a60f667d946c84bfbbb547c0e46ddb`, [complete artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49954061322/artifacts/17071266204). The first run also passed. Downloaded corrected archive CRC passed. All 616 nitrogen inventory closures, 320 prior endpoint comparisons, 56 mixing checks and 4480 family refinement checks passed; 88 stage checkpoints and 29392 individual reaction records. Measured PSR mass and flow residuals both zero in these cases. Maximum absolute inventory residual 1.501391e-9 mol N/kg, maximum scaled energy residual 3.792172e-7, maximum family partition discrepancy 5.963112e-19 mol/kg; max error/tolerance 0.0070693 for inventory and 0.0175135 for refinement. 

At 20 ms and 500 kW/(kg K), changes from the initial post-mix NO+NO2 inventory (micro-mol N/kg primary):

| Case | GRI | CRECK |
|---|---:|---:|
| representative_CH4 | +0.404805 | -52.30759 |
| representative_H2 | +0.520996 | -58.74705 |
| lean_CH4 | +0.012752 | -28.95795 |
| lean_H2 | +0.015811 | -37.04428 |

This is a different comparator from the matched adiabatic endpoint in v0.3-B. GRI retains almost the same combined inventory (small positive net change); CRECK predicts net transfer out of NO+NO2. Both show NO-to-NO2 redistribution. In the first verified lean H2 strong-cooling case, NO+HO2 exchange contributes +2.556e-5 (GRI) and +2.572e-5 (CRECK) mol N/kg to NO2; NO+O association contributes +8.352e-6 and +1.147e-5. Signed contributions do not establish causal sensitivity. See the [rate perturbation protocol](rate-sensitivity-v0.3d.md). Raw data and figures are in the artifact, subject to retention.

## Limits
No mechanism perturbations or atom tracing are performed in this phase. A later rate-multiplier sensitivity study can test the effect of selected reaction families on outcomes; signed contributions alone do not measure that sensitivity. No engine geometry, turbulent mixing, experimental validation or calibration. The 20 bar condition remains extrapolative for GRI; CRECK's experimental application domain also requires separate assessment. Results concern selected cases, not the whole parameter space.

## Reproduce
```sh
python scripts/fetch_alternative_mechanism.py
python -m pytest -q -W error tests/test_nitrogen_budget.py
python scripts/run_nitrogen_budget.py
python scripts/plot_nitrogen_budget.py
```
Outputs are separate under results/nitrogen_budget and figures/nitrogen_budget.
