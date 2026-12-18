# v0.4-D6 — full-rate operating-condition continuation

## Completed D5/D5.1 evidence

The complete [D5 run 50282693739](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50282693739) returned all ten slots: five numerically accepted common-anchor solutions and five unsuccessful GRI recoveries. All five mechanism labels passed all 12 supported measured species at G2023_P1_H25_PHI08. The [archived aggregate](../results/evidence-v0.4d6/README.md) contains 875 matched predictions (175 source cells per mechanism), 60 species/label metrics, and all ten statuses. Independent reassessment with the later, stricter aggregate script agreed with the original CI output (pandas numeric comparisons at rtol 1e-10, atol 1e-13; exact summary equality).

At the anchor the CO RMSE (wet mole fraction) is 0.003891 for GRI30, 0.003831 for CRECK first, 0.003829 for CRECK last, 0.002869 for RMech1 and 0.003381 for RMech2. RMech1's CO RMSE is approximately 26% lower than GRI's only at this condition. This is not an overall ranking: e.g. GRI has substantially lower HO2 peak-normalized RMSE than either reduced mechanism here. The reduced mechanisms' source scope and alternative CRECK transport-record policies remain unchanged.

The [D5.1 retry run 50283767003](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50283767003) passed all 11 software tests, but every measured retry failed. All recorded rollbacks succeeded, so this is no longer the internal-checkpoint API failure. The rate path exhausted its minimum increment after reaching maximum accepted multipliers 0.0425366211 (1 atm rich), 0.00578125 (3 atm lean), 0.0101269531 (3 atm rich), 0.0021875 (5 atm lean), and 0.0025 (5 atm rich). No state reached unit rate multiplier and no prediction was eligible. The complete trial and rollback history is archived. These are numerical outcomes and do not prove nonexistence of a physical solution.

## New path

D6 challenges the same five predeclared GRI30 targets, with the 1 atm, H2=25%, phi=0.8 case as a known convergent anchor. A fresh, full-rate anchor is solved at each job, using the temperature-aligned initialization and a checked coarse refinement. All reaction multipliers remain exactly one throughout; intermediate conditions are artificial numerical starting points only.

For continuation fraction alpha between zero and one:

- pressure is log-interpolated between endpoints;
- mass flux, inlet composition and physical domain length are linearly interpolated;
- temperature is linearly blended between the endpoint piecewise-linear profiles at a union of normalized burner coordinates. Near-duplicate intermediate knots are merged within a small normalized-coordinate tolerance; neither original endpoint is modified;
- each proposed step uses a fresh solver with only the previous computed composition profile as a seed, mapped by normalized burner coordinate. The original measured species are never used for initialization. All prescribed temperature knots of the current intermediate or endpoint are included in its grid. At each trial the target inlet composition, pressure and mass flux are imposed, not inferred from the seed.

At alpha=1, the exact measured target arrays and original boundary values are used, not reconstructed interpolation. The adaptive step begins at 0.125, enlarges by 1.5 up to 0.25 on success and halves on failure (28 trial maximum, minimum 0.005). A failure discards the entire trial solver; accepted seed arrays remain independent of it. Accepted states undergo raw physical closure and boundary identity checks. No intermediate state is compared against experimental species values.

## Numerical ladder and interpretation

Once the actual full-rate target is reached, run the same three grid levels and three domains as D5: 1.0, 1.25 and 1.50 times measured temperature extent. The extended domains warm-start from the prior computed coarse solution on physical coordinates, with constant terminal seed and isothermal numerical tail; original measured coordinates and evidence remain intact. The three fine/extra-fine grid and three pairwise extra-fine outlet change limits remain 3%. Original-domain extra-fine predictions alone are scored against exact source cell identifiers; unsupported species, numerical rejection and unavailable evidence remain distinct. Raw mass-flux, temperature, composition and specifically imposed inlet/boundary values are checked; original reaction multipliers are checked at initialization and each accepted solution.

The initial condition path is a numerical strategy, not a model of an experiment traversing these conditions. Even a successful path cannot prove uniqueness of a steady branch. Independent paths or reverse-continuation checks would remain necessary to test branch sensitivity, and temperature-offset/transport-mode validation is still open. Do not combine D5.1 and D6 outputs into one solver-version aggregate. The full 18-condition comparison is not authorized by the successful common anchor alone.

## Execution

```sh
python -m pip install -r requirements.txt
python scripts/normalize_gerasimov.py --source data/experiments/gerasimov/Table_S1.xlsx --output results/gerasimov_source
python -m pytest -q -W error tests/test_burner_condition_continuation.py
python scripts/run_burner_condition_continuation.py --dataset results/gerasimov_source --case-id G2023_P1_H75_PHI12 --output results/GRI30__G2023_P1_H75_PHI12
```

The dedicated workflow uses isolated jobs, bounded wall times, saved attempt histories and exact-source aggregate acceptance checks. It tests endpoint identity, failure isolation, exact knot retention and an artificial full-rate Cantera path before allowing measured jobs.

## Executed numerical recovery

[Workflow 50333234359](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50333234359) passed 15 tests in 17.25 s. All 25 continuation steps succeeded on the five measured targets, with the exact target state reached for all five and no reaction multipliers changed. Four of five targets passed every numerical gate. The 1 atm rich H2=75% case completed all nine grid/domain snapshots but H and OH failed the outlet gate (maximum pairwise outlet changes 6.3243% and 5.4222%; no fine-grid rejection). All 13 other measured profiles of that case passed. This identifies an actual downstream boundary sensitivity rather than a remaining failure to solve the equations.

Across the five D6 targets, 67/69 profiles passed and 981 matched source-cell predictions were recorded; all five CO profiles passed numerically. The four fully accepted cases have CO peak-normalized RMSE of 11.67% (3 atm lean), 22.17% (3 atm rich), 20.21% (5 atm lean) and 23.64% (5 atm rich). The rich 1 atm case's CO profile has 12.87% peak-normalized RMSE but cannot turn a failed case into a case-level pass. Together with D5's separately accepted anchor, five of the six balanced GRI conditions have complete numerical acceptance. The D6 aggregate remains deliberately incomplete/rejected; no mechanism-wide validation or overall ranking is claimed. The archive includes the original aggregate output and all condition attempt histories.

**Next research gate:** isolate H and OH outlet effects using larger-domain/terminal-temperature sensitivity with the original failed gate retained. Do not simply replace the original domain baseline with a numerically convenient extended one. Once the treatment is explicit, apply D6 full-rate condition continuation to the remaining mechanism labels on the same six predeclared conditions (with separate capacity/time budgeting for CRECK), then compare only exactly matched and numerically admissible cells. Uniqueness and other transport/temperature modes are not established.
