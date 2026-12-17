# v0.4-B1 — secondary-source hydrogen flame-speed and transport assessment

Status: implementation pending numerical verification. The intended larger Eckart dataset and Gerasimov Table S1 remain unavailable; this is a separate, smaller provisional benchmark, not a substitute for them.

## Source and limitations
The experimental column of Table 4, PDF page 10, of Gerasimov et al. (2023), DOI https://doi.org/10.3390/en16227489, CC BY 4.0, lists nine measurements attributed to Dirrenberger et al. (2011), DOI https://doi.org/10.1021/ef200707h. All nine factual values are transcribed in data/benchmarks/dirrenberger_secondary.csv. The secondary table reports atmospheric pressure and 30/50/67% H2; the original paper abstract confirms a heat-flux burner and atmospheric pressure. Exact original inlet temperature, pressure convention, rounded blend fractions and uncertainty are not established for the nine points. Nominal 298 K / 101325 Pa is an explicit assumption. Compare the 100000 Pa and 300 K alternatives separately; these brackets are not measured uncertainties. The source-reported blend percentages are used as printed. No source-model values, digitized curves or synthetic observations are used. No statistical uncertainty weighting; no pooling with the Gu dataset or later ReSpecTh duplicates. Original-table cross-check required before promoting this to a definitive matched-condition benchmark.

## Numerical protocol
GRI-Mech 3.0, same 21/79 air and freely propagating flame model as v0.4-A. Compare mixture-averaged diffusion without Soret, multicomponent diffusion without Soret, and multicomponent diffusion with Soret. Solve each case separately with a mixture-averaged initial solution; apply requested transport, then solve with coarse and fine criteria. No fitting or choice of transport based on measured errors. All three nominal transport modes on all nine points (27 cases). Two additional nominal-mixture-averaged input brackets across all nine points (18 cases). Four corner conditions for each nominal mode get doubled-width checks (12 checks). Require relative speed change <=3% under refinement and <=2% for wider domain; mass-flux closure <=1e-4. These are engineering consistency checks, not formal convergence guarantees. All 45 cases must pass for pooled provisional scores. Retain all failed records. Report mode-specific errors by H2 fraction and paired transport/inlet-condition shifts. Do not select the best mode as validated from these nine points.

## Source acquisition next steps
Eckart et al. DOI https://doi.org/10.1016/j.ijhydene.2021.11.243 (publisher PII S0360319921046863): numerical supplement remains needed. Gerasimov Table S1: https://www.mdpi.com/article/10.3390/en16227489/s1 remains needed for imposed-temperature burner species profiles. ReSpecTh source XML: https://respecth.elte.hu/indirect . Keep all sources separate, audit overlap and provenance. This phase does not validate elevated-pressure hydrogen flames, CO, NOx, gas-turbine stability or engine performance.

## Reproduce
```sh
python -m pytest -q -W error tests/test_hydrogen_experiment.py
python scripts/run_hydrogen_experiment.py
python scripts/plot_hydrogen_experiment.py
```
