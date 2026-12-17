# v0.3-D — finite reaction-rate perturbations

Status: implementation pending numerical verification.

## Purpose
Separate the signed reaction contribution from the response of the coupled finite-rate model when selected reaction rates change. The earlier nitrogen budget found net transfer out of NO+NO2 under strong cooling in CRECK but nearly conserved NO+NO2 in GRI relative to each initial mixed state. This study tests downstream model sensitivity, not physical accuracy or fitted rate uncertainty.

## Protocol
Use the accepted GRI30 and pinned CRECK159 sources. Generate each primary state with unmodified kinetics and apply frozen dilution before any perturbation. Fresh Cantera phase per trajectory; multiply both forward and reverse reaction progress rates in memory using set_multiplier. Verify the multiplier vector and forward/reverse scaling at the initial state. Never change mechanism files or primary states. Five mutually exclusive selected groups: CO+OH, extended Zeldovich set, NO+HO2 exchange, NO+O association, and other net NOx-transfer reactions as classified in v0.3-C. All matching duplicate reactions are included. The broad other-transfer group is not an elementary reaction and its size differs between mechanisms; do not treat group effects as per-reaction rankings.

Four selected primary states from v0.3-C, two mechanisms, three conductances (0/100/500 kW/kg/K). 24 unperturbed trajectories. For each of five groups, reciprocal multipliers 0.8/1.25 at all 24 conditions; wider 0.5/2 at eight strong-cooling conditions only. 344 trajectories, 1032 observations, 4800 field-specific secants. Report all three checkpoints (1/5/20 ms), absolute change, absolute secant per log multiplier, baseline-normalized secant, and log-output secant for positive inventories above 1e-12. For signed net NOx change only absolute secants are interpreted; no meaningful log sensitivity near zero. Compare wider/narrower secants to reveal finite-step nonlinearity, not to assert an infinitesimal derivative. No statistical uncertainty distribution or covariance is assumed.

## Gates
360 unperturbed endpoint checks against the verified quench formulation. Mass, elemental, pressure, nitrogen-atom and independently integrated heat closure on all trajectories. Nonfinite outputs fail. Seven unit tests for group identities, multiplier scaling, isolation, unperturbed reproduction, perturbation response, secant arithmetic and unit-factor identity. Perturbation-specific outputs are stored separately and do not replace the nominal baseline. Sources and versions are recorded. Six figures. All numeric claims pending the complete workflow.

## Limits
Local downstream interventions on selected model reaction groups, not full combustor sensitivity, experimental validation, uncertainty quantification or optimization. Rate multipliers are deliberately prescribed and not physically inferred. The 20 bar GRI extrapolation remains. CRECK accuracy in these conditions is unestablished. Group perturbations may alter radical abundances and temperature indirectly; signed budgets are not sensitivities and vice versa.

## Reproduce
```sh
python scripts/fetch_alternative_mechanism.py
python -m pytest -q -W error tests/test_rate_sensitivity.py
python scripts/run_rate_sensitivity.py
python scripts/plot_rate_sensitivity.py
```
