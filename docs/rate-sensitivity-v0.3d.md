# v0.3-D — finite reaction-rate perturbations

Status: verified numerical execution.

## Purpose
Separate the signed reaction contribution from the response of the coupled finite-rate model when selected reaction rates change. The earlier nitrogen budget found net transfer out of NO+NO2 under strong cooling in CRECK but nearly conserved NO+NO2 in GRI relative to each initial mixed state. This study tests downstream model sensitivity, not physical accuracy or fitted rate uncertainty.

## Protocol
Use the accepted GRI30 and pinned CRECK159 sources. Generate each primary state with unmodified kinetics and apply frozen dilution before any perturbation. Fresh Cantera phase per trajectory; multiply both forward and reverse reaction progress rates in memory using set_multiplier. Verify the multiplier vector and forward/reverse scaling at the initial state. Never change mechanism files or primary states. Five mutually exclusive selected groups: CO+OH, extended Zeldovich set, NO+HO2 exchange, NO+O association, and other net NOx-transfer reactions as classified in v0.3-C. All matching duplicate reactions are included. The broad other-transfer group is not an elementary reaction and its size differs between mechanisms; do not treat group effects as per-reaction rankings.

Four selected primary states from v0.3-C, two mechanisms, three conductances (0/100/500 kW/kg/K). 24 unperturbed trajectories. For each of five groups, reciprocal multipliers 0.8/1.25 at all 24 conditions; wider 0.5/2 at eight strong-cooling conditions only. 344 trajectories, 1032 observations, 4800 field-specific secants. Report all three checkpoints (1/5/20 ms), absolute change, absolute secant per log multiplier, baseline-normalized secant, and log-output secant for positive inventories above 1e-12. For signed net NOx change only absolute secants are interpreted; no meaningful log sensitivity near zero. Compare wider/narrower secants to reveal finite-step nonlinearity, not to assert an infinitesimal derivative. No statistical uncertainty distribution or covariance is assumed.

## Gates
360 unperturbed endpoint checks against the verified quench formulation. Mass, elemental, pressure, nitrogen-atom and independently integrated heat closure on all trajectories. Nonfinite outputs fail. Seven unit tests for group identities, multiplier scaling, isolation, unperturbed reproduction, perturbation response, secant arithmetic and unit-factor identity. Perturbation-specific outputs are stored separately and do not replace the nominal baseline. Sources and versions are recorded. Six figures. The complete workflow passed.

## Verified numerical evidence

[Successful sensitivity workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49954792149), source commit `1af2b4e5afa6aa8e0fb8481c643b7ff540bf7a24`; [complete artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49954792149/artifacts/17071745685). Seven additional tests passed; all seven workflows for this source commit passed. Artifact SHA-256 2bac37bd0abe7a127798b9d3b38752c37d51cab01d223b17779bbff7b1149dd6, ZIP CRC checked. 344 trajectories, 1032 unique sampled rows, 4800 field-specific secants, 1200 step comparisons and 360 baseline reproduction checks (all within their tolerance). Maximum scaled energy residual 5.49295e-6 and absolute nitrogen-atom inventory residual 5.68434e-13 mol/kg primary. The recorded narrow/wide secant signs agree on 1162/1200 field-specific comparisons (no numerical deadband; near-zero signs need care).

Selected lean H2 case: 5 bar, 30 vol% H2, primary phi=.45, air ratio=.5, strong cooling, 20 ms, narrow perturbation.

| Reaction group and response | GRI | CRECK |
|---|---:|---:|
| CO+OH: baseline-normalized CO secant | -0.832056 | -0.830226 |
| NO+HO2: baseline-normalized NO2 secant | +0.448097 | +0.197277 |
| Other NOx transfer: absolute net NOx change secant (mol/kg primary) | +1.39095e-8 | -1.17461e-5 |
| NO+HO2: absolute net NOx change secant (mol/kg primary) | +4.08424e-12 | -6.31720e-6 |

The CO pathway response is closely matched in this case, whereas nitrogen responses are mechanism dependent. The NO+HO2 interconversion has no direct stoichiometric effect on NO+NO2, yet changing its rate influences coupled net NOx transfer in CRECK. The signed net-change secants are not relative percentages. The broad other-NOx-transfer group is different in size and reaction membership between mechanisms. No attribution of its group effect to an individual reaction. Raw outputs and figures remain in the CI artifact (subject to retention); durable summary and provenance are committed.

## Limits
Local downstream interventions on selected model reaction groups, not full combustor sensitivity, experimental validation, uncertainty quantification or optimization. Rate multipliers are deliberately prescribed and not physically inferred. The 20 bar GRI extrapolation remains. CRECK accuracy in these conditions is unestablished. Group perturbations may alter radical abundances and temperature indirectly; signed budgets are not sensitivities and vice versa.

## Reproduce
```sh
python scripts/fetch_alternative_mechanism.py
python -m pytest -q -W error tests/test_rate_sensitivity.py
python scripts/run_rate_sensitivity.py
python scripts/plot_rate_sensitivity.py
```
