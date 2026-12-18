# CombustionBench

Cantera-based reference calculations for hydrogen-enriched methane in idealised lean-premixed gas-turbine combustion. Independent research, AI-assisted implementation. Companion to [ThermoTwin-F](https://github.com/abhijith-sivaprasadan/thermotwin) and [TurbineEmissionsBench](https://github.com/Open-Energy-Methods/TurbineEmissionsBench).

## Studies
- HP equilibrium: 700 K, 20 bar, equivalence ratio 0.35–0.65, 0/10/20/30 vol% H2.
- Freely propagating flames: 32 cases, mixture-averaged transport, 700 K, 1 and 5 bar.
- Adiabatic PSR followed by constant-pressure Lagrangian PFR; inlet-density-defined nominal PSR time 2 ms, PFR 5/10/20 ms.
- Hot-start PSR lean extinction screening; 1/2/5 ms nominal PSR time.
- Comparison with a Python transcription of ThermoTwin-F screening equations.

## Verified v0.1 findings (nominal PSR time)
The supplied original package reported 32 converged flames and 16 passing tests. At 30 vol% H2 it reported +14–20 K equilibrium temperature at fixed phi, approximately +30% flame speed at phi 0.50, and a reduction of 0.024–0.029 in the idealised hot-start extinction phi. Its reference comparison found ThermoTwin's +37.5 K temperature assumption larger than these calculations support. NO ratios at equal exit temperature were 1.05–1.19 versus the screening factor 1.36; the CO ratio was approximately 0.91 versus 0.895.

The reconstructed baseline has passed the full GitHub Actions pipeline (16 tests); see the [verified baseline record](docs/baseline-v0.1.md) for numerical comparison and the original CI result artifact. The separate [v0.2 residence-time audit](docs/residence-audit-v0.2.md) has also passed CI; the original baseline is unchanged.

## Verified v0.2: residence-time definition audit

[Audit CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49929927970): 6 tests passed, 144 network cases and 24 extinction brackets. [Full regression CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49929927909): 22 tests passed.

At 20 bar, nominal 2 ms corresponds to actual inventory residence times of 0.709–0.820 ms in the burning audit cases. At matched actual 2 ms, hot-start extinction bracket midpoints are 0.3560 (CH4) and 0.3323 (30 vol% H2), versus 0.4000 and 0.3736 at nominal 2 ms in the audit. Across the matched actual-time study, H2 lowers the extinction midpoint by 0.0193–0.0272 in phi. The H2/CH4 NO ratio at fixed phi is 1.240–1.339 at 5 bar and 1.323–1.376 at 20 bar; these ranges are specifically for the actual-inventory basis, not pooled across both definitions. The direction of the trend is consistent at both pressures; this is mechanism-based sensitivity evidence, not experimental validation. See [verified numerical results](docs/residence-audit-v0.2.md) for definitions, full brackets and evidence provenance.

## Verified v0.2-B: dilution and quenching

A separate [dilution and finite-rate cooling study](docs/quench-v0.2b.md) introduces frozen air mixing, a constant-pressure reacting parcel with wall heat loss, and paired adiabatic controls. Pollutant inventory per kg primary products is tracked separately from concentration. [Quench CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49933714611) passed 10 tests with warnings treated as errors; [full regression CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49933714758) passed 32 tests. All 324 output rows, 216 matched cooling comparisons and nine refinement rows were inspected. The maximum scaled parcel-energy residual was 2.14e-5. Relative to matched adiabatic controls, 134 cooled observations retained less CO and 82 retained more; all retained less CO than their own initial mixed inventory. The cooling effect is therefore not universally monotonic. See the [verified results report](docs/quench-v0.2b.md#verified-results) and [machine-readable summary](results/verified-v0.2b/co_ratio_summary.csv). The previous adiabatic studies remain unchanged.

## Verified v0.3-A: reaction-resolved quench budget

The [reaction-budget study](docs/reaction-budget-v0.3a.md) integrates signed reaction contributions for CO, NO, NO2, OH and molar NO+NO2, with separate gross production/destruction, inventory closure, quadrature refinement and endpoint reproduction. It traces 12 selected v0.2-B trajectories and identifies the CO+OH pathway. [Reaction-budget CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49940026966) passed 9 tests and the [full regression](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49940026949) passed 41. All 180 inventory closure checks and 144 previous-model endpoint checks passed. GRI-Mech reaction CO + OH <=> CO2 + H accounts for 99.43–99.82% of net CO removal across the 36 selected checkpoints. This is signed reaction attribution, not causal sensitivity. See the [verified evidence](docs/reaction-budget-v0.3a.md#verified-numerical-evidence).

## Verified v0.3-B: alternative kinetic mechanisms

The [matched mechanism-comparison study](docs/mechanism-compare-v0.3b.md) initially attempted a Glarborg 2018 third-party YAML conversion, which failed Cantera PLOG validation. The [source audit](docs/mechanism-source-audit.md) preserves the failed run and exact source identity. The explicitly revised comparator is the author-distributed CRECK159 mechanism, pinned to an immutable upstream commit and checked against both original CHEMKIN blob hashes before strict conversion. No rates were changed. The [revised CRECK workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49952865498) passed strict conversion, nine tests, 288 numerical observations and 720 baseline checks. Both mechanisms agree in sign for all 72 hydrogen and 96 cooling comparisons of molar NO+NO2, but the median CRECK/GRI NO2 inventory ratios are 1.332 at 5 bar and 1.275 at 20 bar. See the verified comparison for scope and provenance.

## Verified v0.3-C: stage-resolved nitrogen chemistry

The [nitrogen budget](docs/nitrogen-budget-v0.3c.md) separates PSR, PFR and post-dilution cooling contributions, accounting for nitrogen atoms in N2, NO, NO2, N2O and all other nitrogen-bearing species. Named reaction families distinguish NO/NO2 exchange from net transfer across the combined NO+NO2 boundary. The [corrected CI run](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49954061322) passed all 616 nitrogen closure checks, 320 endpoint checks and 4480 family refinement checks. At strong cooling and 20 ms GRI predicts nearly unchanged NO+NO2 from the post-mix initial state, while CRECK predicts net transfer out of that inventory. See the verified nitrogen report.

## Verified v0.3-D: reaction-rate perturbations

The [finite perturbation study](docs/rate-sensitivity-v0.3d.md) applies reciprocal in-memory rate multipliers to five selected reaction groups after frozen mixing, holding primary products fixed. It compares 344 trajectories with matched unperturbed controls and records absolute and normalized finite secants, including wider-step diagnostics. These are model interventions, not calibrated rate uncertainties. The [verified sensitivity run](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49954792149) completed all 344 trajectories and 360 baseline checks. For the selected lean H2 strong-cooling case the normalized CO–OH CO secant is -0.832 (GRI) and -0.830 (CRECK), whereas the NO+HO2 NO2 secants differ (0.448 vs 0.197). See the verified report for scope.

## Verified v0.4-A: experimental methane flame-speed assessment

The [experimental protocol](docs/experimental-assessment-v0.4a.md) acquires the exact pinned NIST SHCDB workbook and compares all 56 Gu et al. methane-air measurements against unmodified GRI-Mech 3.0 at matched source conditions. Grid and selected domain checks are separated from measurement errors; no fitting was performed. The [completed workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50034575824) passed all 56 cases (47 distinct operating conditions), with pooled MAPE 6.92% and RMSE 2.04 cm/s. All eight workflows for this source commit passed. This assesses only the methane laminar flame-speed submodel, not NOx, hydrogen blends or engine performance.

The [experimental source audit](docs/experimental-source-audit-v0.4.md) reviews the next three published studies and identifies the required data supplements for H2/air flame speed and CO/speciation. The later sections record the resulting staged benchmarks and still-open inputs.

## v0.4-B1: provisional hydrogen flame-speed and transport assessment

The [secondary-table study](docs/experimental-hydrogen-v0.4b.md) uses nine experimental values attributed to Dirrenberger (2011), as tabulated by Gerasimov (2023). Exact original temperature and pressure convention are unresolved; nominal 298 K / 1 atm and separate input brackets are explicit assumptions. Compare mixture-averaged, multicomponent and multicomponent with thermal diffusion at 30/50/67 vol% H2. The [completed workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50046476463) passed all 45 simulations and 12 wider-domain checks. Provisional MAPE is 6.48%, 6.54% and 7.91% for the three transport modes respectively. Soret decreases speed by 0.94–2.88% relative to multicomponent alone. Exact source conditions remain unresolved; this is not definitive matched-condition validation. The larger Eckart supplement remains open; Gerasimov Table S1 was subsequently recovered in D3.

## Verified v0.4-C1: transport-enabled mechanism comparison

The [new comparison](docs/experimental-mechanisms-v0.4c1.md) pins the original CRECK transport file alongside the accepted kinetics and thermo, verifies strict conversion and sampled chemistry consistency, and compares GRI and CRECK on six Gu anchors and nine provisional hydrogen observations. The first GRI job passed 24 cases, but strict CRECK transport conversion rejected duplicate records. The pinned source has 21 required species with conflicting transport definitions. The revised explicit first/last record variants preserve published coefficients and run strict conversion independently, with 72 planned simulations in total. Neither policy is author-certified. Both variants passed strict conversion and preflight; [workflow 50051739885](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50051739885) completed all 72 simulations and 24 matched comparisons. [Archived evidence](results/verified-v0.4c1) reproduces the nine aggregate RMSE/MAPE groups. The first/last maximum flame-speed difference was 0.184% on these cases. No source-policy ranking or claim about pollutant chemistry; hydrogen inlet conditions remain provisional, CRECK at 298 K is outside its reported thermo lower bound, and independent CRECK domain checks remain open.

## v0.4-D2: burner-stabilized species-profile solver and source catalog

The [profile protocol](docs/burner-profiles-v0.4d.md) prepares a measured-temperature BurnerFlame formulation for the 18 Gerasimov CH4/H2/O2/Ar experiments. It includes a hash-checked source normalization contract, fixed mass flux and temperature checks, no spatial extrapolation, unsupported-species reporting, grid and temperature-input sensitivity, and per-species residual metrics. D1 passed six tests in [workflow 50053020825](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50053020825). D2 locks all 18 operating conditions to the paper's [Table 1 catalog](data/benchmarks/gerasimov_table1_cases.csv), adds a 25% outlet-extension check and Table 2 descriptive accuracy bands, and isolates each campaign output directory. Expanded tests use artificial smoke cases only. At the D2 milestone the measured Table S1 input was unavailable; D3 subsequently recovered it.

## v0.4-D3: recovered measured data and incomplete GRI profile campaign

The original Table S1 workbook is now pinned and normalized: 18 conditions, 246 temperature entries (18 assigned inlet boundaries), and 3475 usable species observations (328 CO). The [numerical verification workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50186139168) passed 13 tests. The [measured campaign](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50186138962) returned all 72 statuses: 64 solver failures, 3 numerical-gate rejections, and 5 passes. All 18 case manifests returned. Only one case passed all four configurations; the overall campaign is incomplete. See the [archived aggregate summary](results/evidence-v0.4d4/d3_aggregate_summary.json). No general measured-profile validation claim.

## v0.4-D4: reduced-mechanism preflight verified; numerical pilot incomplete

The [D4 protocol](docs/burner-mechanism-pilot-v0.4d4.md) pins the original author's RMech1 and RMech2 inputs (30 species/70 reactions and 19 species/31 reactions from the actual source; the paper reports 21 species for RMech2). Both passed strict Cantera 3.2.0 conversion and 12-state preflight without Cantera warnings or elemental stoichiometric residuals. Five source and artificial numerical smoke tests passed. The [D4 workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133) runs 30 nominal comparison slots across six predeclared experimental conditions, five mechanism/transport labels and original/extended domains. Temperature-aligned, non-species-fitted initialization and optional temporary rate continuation address convergence, with rates restored and D3 acceptance limits unchanged. Check the [archived preflight evidence](results/evidence-v0.4d4/README.md). The completed pilot returned 21/30 manifests: 4 passes, 16 solver failures, 1 numerical rejection, 9 missing outcomes. See the [final D4 archive](results/evidence-v0.4d6/README.md); no mechanism accuracy ranking is established.

## v0.4-D5: numerical recovery and grid-domain sensitivity

The [D5 protocol](docs/burner-numerical-recovery-v0.4d5.md) is driven by actual D4 results: five GRI timestep failures and one H2O2 grid rejection, while both CRECK policies passed the shared low-pressure lean anchor. The [partial D4 evidence snapshot](results/evidence-v0.4d5/README.md) preserves numerical outcomes and profile metrics; it is not the final campaign result. D5 runs ten predeclared slots (six GRI cases plus all five labels at the common anchor), three domains and three grid refinements per domain. Bounded zero-rate initialization with rollback and warm-domain continuation are exclusively numerical; exact original kinetics, measured source cells, prescribed temperature and 3% change gates remain intact. A D5 pass additionally requires all three fine-grid and pairwise outlet checks. No aggregate ranking is asserted until matched data and numerical acceptance support it. The [first D5 GRI anchor](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50282693739/job/155093144660) passed all 12 supported profiles (maximum fine-grid H2O2 change 1.5342%); the original D5 workflow passed 10 tests. Three failed-rate attempts exposed a Cantera internal steady-state cache failure. D5.1 replaces that cache with exact explicit component-field checkpoints and a fresh solver on rollback; the targeted five-GRI retry is kept separate from the original multi-mechanism D5 run.

## v0.4-D6: full-rate operating-condition continuation

The completed D5 campaign returned all ten slots: all five labels passed 12 matched species at the common anchor (875 prediction rows), while five GRI retries failed. The subsequent D5.1 checkpoint repair passed 11 tests and all recorded rollbacks, but none of the five measured recovery attempts reached unit reaction-rate multiplier. The [complete archived evidence](results/evidence-v0.4d6/README.md) contains the original aggregate artifacts, 60 matched profile metrics and the rate-path attempt audit. At the single anchor RMech1 CO RMSE is approximately 26% lower than GRI30, but it is not uniformly superior across species. The [D6 protocol](docs/burner-condition-continuation-v0.4d6.md) instead starts with a converged full-rate flame and continues the pressure, mass flux, inlet composition and temperature to the actual target. All reaction multipliers stay unity, exact target boundaries and source knots are enforced, and the D5 3x3 numerical ladder remains unchanged. [D6 run 50333234359](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50333234359) passed 15 tests. All 25 condition trials and all five exact target solves succeeded; four cases passed every numerical gate, 67/69 profiles passed, and 981 matched predictions were returned. The 1 atm rich case was rejected because H and OH were sensitive to outlet extension (6.32% and 5.42%). It remains a numerical rejection and the D6 aggregate is incomplete. Together with the separately accepted D5 anchor, five of the six balanced GRI conditions passed. No broad mechanism ranking or complete experimental validation is established.

## Scope and limitations
GRI-Mech 3.0 at 20 bar exceeds its commonly stated pressure range. Treat trends as indicative rather than validated engine predictions. The original studies report NO only; v0.2-B additionally tracks NO2 and the molar NO+NO2 sum as exploratory diagnostics. Dry concentrations and reference-O2 corrections are numerical outputs, not regulatory measurements; the original v0.1/v0.2-A model has no dilution/quench zone or heat loss; no detailed mixing, thermoacoustics, or engine measurements. The PSR nominal residence time uses inlet density, not the actual hot reactor mass divided by mass flow. Extinction is an idealised hot-start temperature criterion and not an engine blowout limit. The Fortran transcription is not cross-executed against the Fortran build. No industrial test or tuning claims.

## Reproduce
```sh
python -m pip install -r requirements.txt
python scripts/run_studies.py
python scripts/run_flame_speed.py
python scripts/make_figures.py
python scripts/run_residence_audit.py
python scripts/run_quench.py
python scripts/plot_quench.py
python scripts/run_reaction_budget.py
python scripts/plot_reaction_budget.py
python scripts/fetch_alternative_mechanism.py
python scripts/run_mechanism_compare.py
python scripts/plot_mechanism_compare.py
python scripts/run_nitrogen_budget.py
python scripts/plot_nitrogen_budget.py
python scripts/run_rate_sensitivity.py
python scripts/plot_rate_sensitivity.py
python scripts/run_experimental_flame.py
python scripts/plot_experimental_flame.py
python scripts/run_hydrogen_experiment.py
python scripts/plot_hydrogen_experiment.py
python -m pytest -q
```

## D7 — matched mechanism matrix and outlet sensitivity (campaign)

D7 extends the verified full-rate D6 operating-condition path to RMech1, RMech2 and both CRECK159 transport policies at the same five targets. An independent downstream-boundary diagnostic investigates the rejected rich 1 atm GRI case without relaxing its original gate. The matrix combines pinned D5/D6 archives and new D7 runs; only exact-source, numerically admissible five-way profiles are compared. See the [D7 study protocol](docs/burner-d7-mechanism-matrix-v0.4d7.md). New physical results remain pending until CI artifacts are inspected.
