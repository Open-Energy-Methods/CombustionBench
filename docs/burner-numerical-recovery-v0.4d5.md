# v0.4-D5 — numerical recovery and grid/domain stability ladder

## Evidence driving this work

D4 is still running; this is a partial snapshot of [D4 run 50277461133](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133) at D5 design time, not its final aggregate. Six GRI nominal cases returned: five 800-timestep-limit failures and one numerical-gate rejection. Both CRECK transport variants cleared the same 1 atm, 25% H2, phi 0.8 anchor. The [archived snapshot](../results/evidence-v0.4d5/README.md) records the eight returned job statuses and extracted profile metrics for the three completed anchor solutions. GRI's H2O2 original/extended grid changes were 3.0209% and 3.1325%, respectively, while its outlet change was 0.1635%; all other GRI anchor profiles cleared the D4 numerical gates. For CO all three available anchor profiles passed (20 source cells each); their RMSE in wet mole fraction was GRI 0.003876, CRECK first 0.003820, CRECK last 0.003818. These are one-condition, partial-coverage descriptive observations, not a superiority claim; the two CRECK policies are not author-certified.

## Predeclared scope

- Six GRI slots, exactly the D4 pilot's cases, to challenge recovery and refine the previously solved anchor.
- All five mechanism labels at the common anchor G2023_P1_H25_PHI08 (the GRI slot overlaps the six above), giving **ten unique slots**.
- Three domains: measured temperature extent (100%), and +25% and +50% with the final measured temperature held fixed solely as a numerical tail. No new measurement or extrapolated scoring point is created.
- Three grid levels per domain: (ratio, slope, curve) = (3, .1, .2), (2.5, .05, .1), (2, .025, .05), pruning disabled. Thus 30 domain solves and 90 planned grid snapshots, not 90 independent cases.
- Unchanged nominal mixture-averaged transport, pressure, inlet composition and mass flux, all measured temperature knots, original 3% profile-change gate and raw physical closure checks. No fitting, changes to rates, or adjustments to measured source values.

## Bounded numerical continuation

The five GRI timestep failures start at zero uniform reaction multiplier on a fixed grid, using the inlet composition and thermal expansion at prescribed temperature. Target rate multipliers grow from zero with adaptive increments: initial 0.02, success grows by 1.5 up to 0.2, failure halves the increment, with a 40-trial budget and minimum 0.0005 increment. Failed Newton/transient attempts restore the previous successful fixed-grid field and verify that the restored field matches its checkpoint. The anchor begins with the temperature-aligned seed; larger domains warm-start from computed smaller-domain mole fractions (converted to mass fractions) (constant terminal seed beyond the existing domain), not measured species. If direct initialization fails, use fresh adaptive continuation. All reactions must have multiplier exactly one before final refinement or scoring, including after failed continuation.

The uniform zero-rate stage and constant tail are numerical initialization/challenge choices, not physical models. Rate continuation and warm starts do not establish branch uniqueness. Independent initialization/branch comparisons and verification of other transport and thermal-input modes remain open. No user-supplied species measurement enters initialization.

## Acceptance and evidence

Keep legacy coarse-to-fine changes for all three domains. A supported species is accepted only if fine-to-extra-fine change is at most 3% in every domain and all three pairwise extra-fine outlet changes are at most 3%. In particular, a legacy failure is retained, not relabeled as a pass. Raw mass-flux, composition and temperature acceptance checks are unchanged at every grid. Accuracy metrics compare the extra-fine original-domain solution to the original source cells, with no spatial extrapolation; rejected profiles are retained and explicitly marked. A slot requires all supported measured profiles and CO to pass. Unsupported species stay explicit.

Each isolated job records every rate trial, rollback outcome (the next trial only proceeds after a successful rollback), domain/grid progress, status, per-profile and source-cell predictions, original mechanism digest and source provenance. A missing or interrupted slot is not a physical prediction or a pass. The aggregate accounts for all ten slots and reports five-way accuracy only on identical, numerically admissible measured anchor profiles in all five labels. It does not merge D4 and D5 metrics, or rank mechanisms across conditions with unequal coverage.

## Running

```sh
python -m pip install -r requirements.txt
python scripts/normalize_gerasimov.py --source data/experiments/gerasimov/Table_S1.xlsx --output results/gerasimov_source
python -m pytest -q -W error tests/test_burner_numerical_recovery.py
python scripts/run_burner_numerical_recovery.py --dataset results/gerasimov_source --mechanism GRI30 --case-id G2023_P1_H25_PHI08 --output results/GRI30__G2023_P1_H25_PHI08
```

For reduced/CRECK sources use the independent strict conversions as in D4 and the corresponding `--preflight` directory. D5 CI runs the bounded matrix and uploads evidence independently of slot acceptance. A full numerical or mechanism-accuracy claim is withheld pending results.

## D5.1 — measured checkpoint failure and targeted repair

The [original D5 run](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50282693739) verified 10 tests. GRI's common anchor passed all 12 supported measured profiles on all three domains; the legacy H2O2 grid rejection remains recorded, but the stricter final mesh comparison reduced the maximum variability to 1.5342%. See the archived anchor artifact.

Three measured recovery jobs revealed a software flaw: after a failed fixed-grid solve, Cantera's internal steady-state restoration raised "No successful steady state solution" despite earlier successful lower-rate steps. D5.1 replaces this with an independent raw checkpoint of the active burner velocity, temperature and species fields, creates a fresh fixed-grid flame on rollback, restores all of those fields exactly and checks grid/field identity before another rate trial. No kinetics or acceptance criteria change. A new CI test exercises the explicit checkpoint round-trip on actual Cantera fields. The [targeted recovery workflow](../.github/workflows/burner-gri-checkpoint-recovery.yml) reruns only the five GRI conditions that originally hit the D4 timestep limit, preserving the original D5 anchor and other-label jobs instead of duplicating them. The original full D5 workflow remains available for manual dispatch. The targeted aggregate excludes the anchor and does not pool solver versions. Passes require matching manifest and complete per-source-cell evidence.

The first D5.1 verification was blocked by a Cantera warning when reading the unused spreadRate variable from an unstrained-flow domain (9 tests passed, 2 failed). The correction checkpoints only the velocity, prescribed temperature and species field arrays; dormant strained-flow variables remain at the fresh solver defaults. Warnings are still errors in CI.
