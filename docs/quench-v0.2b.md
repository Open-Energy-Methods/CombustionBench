# v0.2-B — dilution and finite-rate cooling sensitivity

Status: verified numerical execution and artifact audit. This is a separate calculation, not a change to the v0.1/v0.2-A baseline.

## Research question
Does cooling alter the chemical CO inventory compared with adiabatic parcel evolution at the same air addition and elapsed time? A fall in dry ppm alone is not evidence of chemical oxidation: adding air changes the denominator.

## Model
1. Generate primary products with the verified actual-inventory 2 ms PSR and 10 ms adiabatic PFR, inlet 700 K, GRI-Mech 3.0.
2. Mix with 700 K fresh air at equal pressure using mass-weighted species and enthalpy. No equilibrium or reaction is applied in the mixing operation.
3. Evolve a closed constant-pressure ideal-gas reacting parcel with linear wall heat transfer to a 700 K reservoir. Heat removal per unit mixed mass equals specific conductance times gas-to-sink temperature difference. Conductance is an artificial sensitivity parameter, not a measured wall coefficient or engine design.
4. Report pollutant mol/kg original primary products, dry ppm and (where well-conditioned) dry ppm at 15% O2. NO + NO2 is a molar diagnostic, not measured total-NOx mass concentration. NO2 is exploratory, not independently validated.
5. Compare cooling with the zero-conductance control at identical fuel, primary phi, pressure, air ratio and time.

## Predefined sweep
5 and 20 bar; 0/30 vol% H2; primary phi 0.45/0.55/0.60; air mass per primary product mass 0/0.25/0.5; specific conductance 0/100/500 kW/(kg K); sample times 1/5/20 ms. 12 primary states, 108 parcel integrations, 324 output rows, 216 paired comparisons. No fitting to engine data.

## Verification
Frozen-mix species, elemental and energy closure. Parcel mass, elemental and pressure closure; independent trapezoidal wall-heat integration versus enthalpy change. Selected cases repeat with doubled sampling. Tests cover no-air identity, dilution versus inventory, zero heat-loss, cooling, invalid inputs and NO+NO2 arithmetic. Numerical failure is not an emissions result.

## Verified results

Source commit: `f6d9a5cbba36877ecc8c967287bbfa474e99d649`. [Successful quench CI](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49933714611), [complete results and figures artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49933714611/artifacts/17060718590). [Full regression](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49933714758): 32 passed. [Residence audit regression](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49933714754): passed. Quench-specific tests: 10 passed with warnings treated as errors. Archive integrity was checked after download; all numerical fields were finite, 324 sweep keys and 216 comparison keys were unique, and every comparison was reconstructed against the corresponding adiabatic row. Maximum absolute ratio reconstruction discrepancy was 3.40e-12 (CO) and 6.31e-13 (NO+NO2), consistent with floating-point CSV parsing.

### Conservation and refinement

| Quantity | Maximum absolute residual |
|---|---:|
| Frozen mixing species | 4.44e-16 |
| Frozen mixing elemental | 3.33e-16 |
| Frozen mixing scaled enthalpy | 9.02e-9 |
| Closed parcel relative mass | 1.62e-16 |
| Closed parcel elemental | 5.77e-15 |
| Closed parcel relative pressure | 3.49e-16 |
| Parcel scaled energy | 2.14e-5 |
| Mixing CO inventory change (mol/kg primary) | 1.73e-18 |
| Mixing NO+NO2 inventory change (mol/kg primary) | 8.67e-19 |

All closure gates passed. Nine paired refinement observations at 160 versus 320 quadrature samples per interval showed maximum differences of 1.87e-5 K, 1.36e-12 mol CO/kg primary products and 26.80 J/kg mixed gas in the heat integral. This is a limited quadrature sensitivity test, not a full kinetic solver convergence study or physical validation.

### CO retention relative to matched adiabatic chemistry

| Pressure (bar) | Specific conductance (kW/kg/K) | Min ratio | Median | Max ratio | Above 1 / 54 |
|---|---:|---:|---:|---:|---:|
| 5 | 100 | 0.001400 | 0.605667 | 9.842940 | 18 |
| 5 | 500 | 0.020003 | 1.044680 | 29.263935 | 28 |
| 20 | 100 | 0.000295 | 0.134190 | 6.332915 | 12 |
| 20 | 500 | 0.003828 | 0.228838 | 27.043242 | 24 |

134/216 cooled observations have less CO than their matched adiabatic control; 82 have more. All 324 observations (including adiabatic controls) show lower CO inventory than their own post-mixing initial state. In the cooled subset the retained fraction of initial CO ranges from approximately 0.000265 to 0.694127. These are counts of correlated sampled observations on a prescribed grid, not probabilities or independent experimental trials.

Illustrative 20 bar methane case, primary phi=0.55, air mass ratio 0.25, 5 ms parcel evolution:

| Conductance (kW/kg/K) | Exit T (K) | Dry CO (ppm) | CO (mol/kg primary) |
|---|---:|---:|---:|
| 0 | 1687.275 | 1.904609 | 7.678072e-5 |
| 100 | 1375.458 | 0.070923 | 2.858862e-6 |
| 500 | 832.936 | 0.450005 | 1.813911e-5 |

Common initial mixed CO inventory = 7.768700e-4 mol/kg primary. The stronger cooling case retains more CO than the intermediate cooling case, but both retain less than the adiabatic case. Temperature-dependent reaction rates, evolving radical populations and equilibrium driving forces plausibly contribute to this non-monotonicity; their individual contributions are not yet established. Reaction-path and rate-of-production analysis would be required to attribute a mechanism.

The largest relative CO retention, 29.264, occurs at 5 bar, 30 vol% H2, primary phi 0.45, air mass ratio 0.5, 500 kW/(kg K), 20 ms. Its adiabatic inventory is only 2.7114e-6 mol/kg primary, versus 7.9347e-5 with cooling and 1.8664e-4 immediately after mixing. Large ratios must be interpreted with the absolute denominator; this is not net CO formation.

All 216 cooled observations are colder than their controls. Their NO+NO2 molar inventory ratios are approximately 0.420632–0.999986, with none exceeding one. The maximum NO2 fraction of NO+NO2 over all 324 observations is 0.22356. These are exploratory GRI-Mech diagnostics for this parcel study, not experimental NOx predictions.

### Evidence files

The rounded aggregate summary, representative rows and SHA-256 manifest are committed under results/verified-v0.2b/. The complete raw output and six figures remain in the linked downloadable CI artifact, which is subject to retention. No claim is made that raw binary outputs are stored in the repository.

## Limitations
Instantaneous homogeneous mixing and parcel cooling are idealisations; no turbulent mixing, spray, wall geometry, heat transfer correlation, real engine staging, residence-time distribution or flame dynamics. GRI-Mech at 20 bar exceeds its commonly stated pressure range. No independent experimental or engine validation. This is not a real part-load emissions predictor. The UCI dataset cannot validate these calculations.

Run:
```sh
python -m pytest -q -W error tests/test_quench.py
python scripts/run_quench.py
python scripts/plot_quench.py
```
Outputs: results/quench/ and figures/quench/. Existing baseline results are not overwritten.
