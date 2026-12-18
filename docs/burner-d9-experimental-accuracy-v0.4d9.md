# D9 — Experimental accuracy on a strict, common original-domain cohort

## Evidence and scope

D7 is complete: 30/30 mechanism–condition slots returned, 25 accepted under the
original numerical gate, five rejected (all at the rich 1 atm/75% H2 condition).
An independent reconstruction of the isolated D7 manifests and pinned D5/D6
archives reproduced all seven aggregate files **byte for byte**. The exact
D7 aggregate artifact is archived in results/evidence-v0.4d9/, with SHA256
and original run/artifact IDs in d9_input_registry.json. The D9 script
independently rechecks the complete slot roster, source values/coordinates,
case and profile gates, and D7 strict reported profile metrics.

The primary cohort includes only conditions for which **all five cases** pass,
and profiles for which **all five species predictions** pass. Five operating
conditions, 12 shared species, 60 species-condition profiles and 877 identical
source cells per mechanism (4,385 predicted values). The rich rejected
condition and all unsupported species are excluded. The additional ten five-way
profile-level comparisons in the rejected case are not mixed into D9.
The two CRECK entries represent the same chemical mechanism with different
duplicate transport-data policies, not two independent kinetic mechanisms.
The D8 extended-domain protocol is separate and is not pooled into this study.

## Metrics

For each measured species/condition, RMSE, MAE and signed bias are evaluated
at the original measured spatial coordinates. Divide by the maximum sampled
measured mole fraction to obtain dimensionless peak-normalized errors. No
interpolation or extrapolation of observations, no averaging across unmatched
species, and no fitting reaction rates to measurements. The sample-peak
location error uses the sampled locations only. Equal weight per profile
in descriptive summaries, not per point or per physical species abundance.
The paper's reported 20% (major species) and 50% (radicals/intermediates) of
measured peak accuracy bands are used as descriptive coverage, not calibrated
confidence intervals, independent errors, or acceptance thresholds.

## Findings

| Mechanism label | Mean peak-NRMSE (%) | Median (%) | Major species mean (%) | Radicals/intermediates mean (%) | Mean with CH3 omitted (%) |
|---|---:|---:|---:|---:|---:|
| GRI30 | 32.57 | 18.64 | 12.90 | 52.24 | 26.30 |
| RMech1 | 31.23 | 18.99 | 12.59 | 49.88 | 24.53 |
| RMech2 | 60.47 | 26.69 | 13.70 | 107.24 | 28.30 |
| CRECK159_first | 28.99 | 17.15 | 12.68 | 45.30 | 22.96 |
| CRECK159_last | 29.02 | 17.30 | 12.69 | 45.35 | 22.97 |

These are descriptive scores on this specific five-condition subset, not a
general mechanism ranking. The mean "without CH3" is an explicitly labelled
sensitivity analysis, not a replacement of the full score.

- Major species (H2, CH4, CO, CO2, H2O, O2): similar 12.6–13.7% macro mean
  peak-NRMSE. Distinctions among variants are much larger for radicals and
  intermediates.
- CH3: RMech2 mean 414.29% vs 95.33–105.00% for the other labels. At 5 atm,
  H2=25%, phi=1.2, RMech2 peak-NRMSE is 956.80%; the sampled measured peak is
  around 102 ppmv while the predicted peak is around 1,670 ppmv. All labels
  overpredict CH3 in that condition, but RMech2 deviates much more. A
  concentration normalized by a small measured peak can produce a large
  percentage; the raw mole fraction and signed bias are retained.
- CRECK first/last transport policies: maximum sup prediction difference
  relative to the larger simulated profile peak is 0.6465% (OH at 5 atm,
  25% H2, phi=1.2). The largest absolute difference in peak-normalized RMSE
  is 0.6115 percentage points (CH3, same condition). This is minor for
  these specific prescribed-temperature simulations, not a universal transport
  invariance statement.
- The only one-nominal-factor contrast in the accepted subset is phi=0.8
  versus 1.2 at 3 atm, 50% H2; the reported flow and prescribed thermal
  profiles can also change. Mean peak-NRMSE change (rich minus lean) is
  +1.43 pp GRI30, -0.53 pp RMech1, +27.81 pp RMech2, +1.36 pp CRECK-first,
  +1.39 pp CRECK-last. There is no isolated pressure or H2-fraction contrast
  in this subset. Do not attribute condition differences causally to those
  individual factors.

## Outputs

- strict_profile_scores.csv: 300 matched individual variant/profile rows.
- species_summary.csv, condition_summary.csv, species_group_summary.csv,
  mechanism_descriptive_summary.csv: profile-weighted summaries.
- paired_profile_differences.csv, pairwise_descriptive_summary.csv: paired
  profile error differences and descriptive win counts without inference.
- creck_transport_policy_sensitivity.csv: point-matched policy differences.
- excluded_profiles.csv, condition_design_audit.csv,
  one_nominal_factor_contrasts.csv: explicit eligibility and design limitations.
- figures/species_accuracy_heatmap.png, figures/ch3_worst_profile.png.

## Next study

The highest-value next physical/kinetic study is a targeted CH3 discrepancy
diagnosis at the five accepted conditions (especially 5 atm/25% H2/rich):
repeat numerical and chemistry provenance checks, compare signed CH3
production/destruction routes across mechanism variants, then perform
predeclared sensitivity calculations. Do not tune the mechanisms against
this benchmark without an independent validation set. For inference on
pressure and hydrogen fraction, extend the selected conditions toward the
existing 18-condition measured design. Continue D8 separately when both
remaining CRECK extended-domain jobs finish.
