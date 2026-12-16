# v0.2-B — dilution and finite-rate cooling sensitivity

Status: implementation committed; results pending verification. This is a separate calculation, not a change to the v0.1/v0.2-A baseline.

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

## Limitations
Instantaneous homogeneous mixing and parcel cooling are idealisations; no turbulent mixing, spray, wall geometry, heat transfer correlation, real engine staging, residence-time distribution or flame dynamics. GRI-Mech at 20 bar exceeds its commonly stated pressure range. No independent experimental or engine validation. This is not a real part-load emissions predictor. The UCI dataset cannot validate these calculations.

Run:
```sh
python -m pytest -q -W error tests/test_quench.py
python scripts/run_quench.py
python scripts/plot_quench.py
```
Outputs: results/quench/ and figures/quench/. Existing baseline results are not overwritten.
