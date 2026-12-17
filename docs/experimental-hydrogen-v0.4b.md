# v0.4-B1 — secondary-source hydrogen flame-speed and transport assessment

Status: numerical execution verified; experimental comparison remains provisional because exact original inlet conditions and uncertainties have not been independently recovered. The intended larger Eckart dataset and Gerasimov Table S1 remain unavailable; this is a separate, smaller provisional benchmark, not a substitute for them.

## Source and limitations
The experimental column of Table 4, PDF page 10, of Gerasimov et al. (2023), DOI https://doi.org/10.3390/en16227489, CC BY 4.0, lists nine measurements attributed to Dirrenberger et al. (2011), DOI https://doi.org/10.1021/ef200707h. All nine factual values are transcribed in data/benchmarks/dirrenberger_secondary.csv. The secondary table reports atmospheric pressure and 30/50/67% H2; the original paper abstract confirms a heat-flux burner and atmospheric pressure. Exact original inlet temperature, pressure convention, rounded blend fractions and uncertainty are not established for the nine points. Nominal 298 K / 101325 Pa is an explicit assumption. Compare the 100000 Pa and 300 K alternatives separately; these brackets are not measured uncertainties. The source-reported blend percentages are used as printed. No source-model values, digitized curves or synthetic observations are used. No statistical uncertainty weighting; no pooling with the Gu dataset or later ReSpecTh duplicates. Original-table cross-check required before promoting this to a definitive matched-condition benchmark.

## Numerical protocol
GRI-Mech 3.0, same 21/79 air and freely propagating flame model as v0.4-A. Compare mixture-averaged diffusion without Soret, multicomponent diffusion without Soret, and multicomponent diffusion with Soret. Solve each case separately with a mixture-averaged initial solution; apply requested transport, then solve with coarse and fine criteria. No fitting or choice of transport based on measured errors. All three nominal transport modes on all nine points (27 cases). Two additional nominal-mixture-averaged input brackets across all nine points (18 cases). Four corner conditions for each nominal mode get doubled-width checks (12 checks). Require relative speed change <=3% under refinement and <=2% for wider domain; mass-flux closure <=1e-4. These are engineering consistency checks, not formal convergence guarantees. All 45 cases must pass for pooled provisional scores. Retain all failed records. Report mode-specific errors by H2 fraction and paired transport/inlet-condition shifts. Do not select the best mode as validated from these nine points.

## Verified numerical evidence

[Successful workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50046476463), source commit `0baa200f585402e37e8323023187500b4e295784`, [complete artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50046476463/artifacts/17112708394). Eight tests passed with warnings treated as errors. Archive CRC checked; 45 unique simulation keys, all passed, including 12 wider-domain checks. Maximum grid change 1.620441%, maximum wider-domain change 0.0248775%, maximum fine-grid relative mass-flux residual 1.83865e-6.

At the assumed nominal inlet (298 K, 1 atm), pooled nine-observation descriptive errors:

| Transport | RMSE (cm/s) | MAE (cm/s) | Bias (cm/s) | MAPE (%) |
|---|---:|---:|---:|---:|
| Mixture-averaged | 5.5140 | 4.3831 | -4.0249 | 6.4777 |
| Multicomponent | 5.6678 | 4.4382 | -4.0147 | 6.5401 |
| Multicomponent + Soret | 6.7019 | 5.4007 | -5.1271 | 7.9113 |

Paired flame-speed changes relative to the stated reference, across all nine points: multicomponent vs mixture-averaged -0.5995% to +0.8768%; Soret vs multicomponent -2.8758% to -0.9353%; 1 bar vs 1 atm +0.3845% to +0.5453%; 300 K vs 298 K +1.0067% to +1.1842%. These are separate paired changes, not confidence intervals. All three nominal transport modes have negative pooled bias. The added Soret effect lowers predicted burning velocities in these particular cases and increases the provisional MAPE; this does not establish that the less detailed transport model is physically superior. The inlet-condition alternatives are assumed numerical brackets, not verified measurement errors. The source values are from a secondary table. Exact original conditions, blend rounding and experimental uncertainty remain open. No conclusions about elevated-pressure H2 combustion or pollutant validation.

Full files and two figures are in the linked artifact, subject to retention. Durable rounded summary and provenance are committed under results/verified-v0.4b1/.

## Source acquisition next steps
Eckart et al. DOI https://doi.org/10.1016/j.ijhydene.2021.11.243 (publisher PII S0360319921046863): numerical supplement remains needed. Gerasimov Table S1: https://www.mdpi.com/article/10.3390/en16227489/s1 remains needed for imposed-temperature burner species profiles. ReSpecTh source XML: https://respecth.elte.hu/indirect . Keep all sources separate, audit overlap and provenance. This phase does not validate elevated-pressure hydrogen flames, CO, NOx, gas-turbine stability or engine performance.

## Reproduce
```sh
python -m pytest -q -W error tests/test_hydrogen_experiment.py
python scripts/run_hydrogen_experiment.py
python scripts/plot_hydrogen_experiment.py
```
