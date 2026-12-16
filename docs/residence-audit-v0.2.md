# Residence-time audit protocol (v0.2, verified execution)

Preserve the v0.1 results and compare two explicit definitions: nominal inlet mass time = rho_in V_initial / mdot_in; actual inventory time = M_final / mdot_in. In the existing constant-pressure reactor, volume can change, so substituting final hot density times initial volume is not generally correct. Flow balance and inventory closure are measured. In actual-inventory mode set mdot from initial hot mass / requested time, then assert the final achieved time.

The new sweep compares 0/10/20/30 vol% H2, phi 0.45/0.50/0.60, 1/2/5 ms, 5/20 bar, both bases, 10 ms PFR. Separate hot-start extinction brackets are obtained for methane and 30 vol% H2 at both pressures and all three times. Report full cold/hot brackets, not a falsely exact boundary. Extinction uses a 300 K rise threshold, not an engine lean blowout criterion. Numerical non-convergence is a failure, never an extinction classification. The bisection assumes a locally monotone hot-start transition; hysteresis and branch stability are not established. Constant-pressure changing-volume idealisation is not a fixed-volume combustor design. GRI-Mech at 20 bar remains extrapolative. No quench, turbulence or experimental validation.

Run `python scripts/run_residence_audit.py`. Output lives under results/residence_audit. ## Verified results

Source commit: `67c97a2e8b7f067af3da535a0ae76c44e6205bb7`. [Successful audit run](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49929927970); [network and extinction CSV artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49929927970/artifacts/17057624891). Six audit tests passed with warnings treated as errors; the [full regression run](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49929927909) passed 22 tests. Results below were checked against the downloaded audit CSVs.

All 144 network cases and 24 extinction brackets completed. Recorded maximum absolute mass drift and flow imbalance are zero; maximum scaled enthalpy residual is 2.7413e-14. Actual-inventory 2 ms cases achieve 2 ms within the stated numerical tolerance. In burning nominal 2 ms cases at 20 bar, measured inventory time is 0.708682–0.820210 ms. The reactor inventory remains constant in this implementation, so the initial hot/fresh density ratio correctly explains the nominal-to-actual conversion despite changing volume.

### Hot-start extinction at 20 bar and requested 2 ms

| Fuel | Time basis | Cold phi | Hot phi | Midpoint phi | Actual time at hot end (ms) |
|---|---|---:|---:|---:|---:|
| CH4 | Nominal | 0.399512 | 0.400391 | 0.399951 | 0.868603 |
| 30 vol% H2 | Nominal | 0.373145 | 0.374023 | 0.373584 | 0.895390 |
| CH4 | Actual inventory | 0.355566 | 0.356445 | 0.356006 | 2.000000 |
| 30 vol% H2 | Actual inventory | 0.331836 | 0.332715 | 0.332275 | 2.000000 |

All brackets have width 0.000879 in phi (rounded). At matched actual times the H2 midpoint reduction ranges from 0.019336 to 0.027246 across the six pressure/time combinations.

### Species ratios at fixed phi

Ratios of 30 vol% H2 to CH4 for matched burning pairs, spanning phi 0.45/0.50/0.60 and requested 1/2/5 ms. Only pairs for which both cases are burning enter the range.

| Pressure | Residence basis | NO ratio | CO ratio |
|---|---|---:|---:|
| 5 bar | Actual inventory | 1.240–1.339 | 1.076–1.111 |
| 20 bar | Actual inventory | 1.323–1.376 | 1.078–1.111 |
| 5 bar | Both bases pooled | 1.240–1.480 | 1.076–1.111 |
| 20 bar | Both bases pooled | 1.323–1.675 | 1.078–1.111 |

For methane at phi 0.50, 20 bar and 10 ms PFR, nominal 2 ms PSR produces 3.404556 ppmvd15 NO, whereas actual 2 ms produces 3.812702 ppmvd15. Corresponding CO is 5.180348 and 5.180262 ppmvd15.

The lower-pressure cases reproduce the direction of the hydrogen effects in this mechanism. This does not establish accuracy of GRI-Mech, remove the 20 bar extrapolation limitation, or establish engine blowout. NO is not total NOx. The original v0.1 ratios and extinction results retain their nominal-time definitions. The full CSVs remain in the CI artifact (subject to retention); this document is a durable rounded summary, not a substitute for raw output.
