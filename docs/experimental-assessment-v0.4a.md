# v0.4-A — independent experimental flame-speed assessment

Status: completed numerical comparison against external measurements; no fitted parameters. This phase compares against measurements, unlike the earlier numerical model comparisons.

## Selected source

David A. Sheen, NIST Small Hydrocarbons Combustion Properties Database (SHCDB), [documentation](https://davidasheen.github.io/shcdb/index.html), [methane flame-speed conditions](https://davidasheen.github.io/shcdb/methane_flame.html). The database identifies its data as subject to the NIST Data License. The pinned [workbook](https://github.com/davidasheen/shcdb/blob/b93ca7b0064fab0cba76557d197e591555563ff1/methaneflame_py.xlsx) has Git blob SHA-1 6669976bbfc87d7c7fd17b8a2fbb60350fedd6ac (24,689 bytes). Use all 56 nonempty rows in sheet gu00, attributed to X. J. Gu, M. Z. Haq, M. Lawes and R. Woolley, Combustion and Flame 121 (2000), 41–58, [DOI](https://doi.org/10.1016/S0010-2180(99)00142-X). The paper studied spherically expanding methane-air flames and derived unstretched laminar burning velocities. No raw workbook is redistributed.

Workbook headers, fuel and oxidizer fields, sample IDs, reference, exact source rows and units are checked. Temperature is K; pressure is atm (the SHCDB condition documentation displays 10 atm as 1013.2 kPa); experimental velocity values are cm/s, converted to m/s. Exp_unc is retained as a raw field; its meaning and confidence level have not been independently established, so no statistical uncertainty weighting or coverage is claimed. Original source-paper table cross-check of every digit is not established; these are repository-transcribed experimental data. Duplicate physical conditions are retained as separate observations if the source IDs differ. No selection based on prediction errors.

## Numerical protocol

Calculate GRI-Mech 3.0 freely propagating methane-air flames at the exact recorded temperature, pressure and equivalence ratio. Match the repository's 21/79 molar oxygen/nitrogen convention; the exact trace-air composition is not established. Use mixture-averaged transport. Start at 0.04 m width with ratio 3, slope .07, curve .14, then refine at ratio 2.5, slope .035, curve .07. Require coarse/fine speed difference <=3% and relative mass-flux residual <=1e-4. At the minimum and maximum phi rows per pressure (fixed tie-break by T and row), repeat at a wider domain of at least twice the actual refined width, require <=2% speed change. These are engineering numerical gates, not guarantees of asymptotic mesh convergence. No fitted rate parameters or empirical corrections. Store failures and stop acceptance if any case fails; report partial metrics explicitly as incomplete. Report paired residuals, RMSE, MAE, signed bias, MAPE and median/max absolute relative errors by pressure, phi and pooled. No prescribed physical-accuracy threshold. A numerically consistent disagreement with experiment is a valid result.

## Claim boundary

This is external experimental assessment of the GRI laminar burning velocity submodel, not validation of the PSR/PFR, quench, extinction, nitrogen chemistry, CRECK or engine emissions. Experimental data predate the study, but may overlap the kinetic mechanism's historical development or earlier literature checks, so strict held-out status relative to mechanism development is not asserted. Pure methane is a first controlled test; it does not validate H2 blend predictions. The upper-pressure cases are sensitivity assessment, not an extension of a mechanism's validated domain. The GRI/CRECK homogeneous reactor conversion has no transport data; a separate transport-enabled CRECK conversion must be verified before an equivalent flame comparison.

## Verified numerical evidence

[Successful experimental workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50034575824), source commit `0f1bca904de8c4150405392f81870effc2c9aa21`; [artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50034575824/artifacts/17107609355). Archive CRC checked; SHA-256 `3daa2307892d4a84c71d6f8a7d6d14305170b89877a47f8a3909c2ef886cb18a`. All 56 observations passed the numerical gates, including six selected domain checks. There are 47 distinct (phi, T, pressure) tuples, with repeated conditions retained as separate source observations. These are observation-weighted descriptive errors, not independent samples for inference. Actual conditions: 297–404 K, 1/5/10 atm, phi 0.6–1.2. Maximum coarse/fine speed change 1.30235%, maximum wider-domain change 0.2310%.

| Scope | n | RMSE (cm/s) | MAE (cm/s) | bias (cm/s) | MAPE (%) |
|---|---:|---:|---:|---:|---:|
| Pooled | 56 | 2.0422 | 1.5980 | +0.0109 | 6.9212 |
| 1 atm | 20 | 2.3622 | 1.7728 | +1.2943 | 4.4248 |
| 5 atm | 18 | 2.0571 | 1.7416 | -0.5778 | 8.8530 |
| 10 atm | 18 | 1.5948 | 1.2603 | -0.8263 | 7.7630 |

The pooled near-zero bias masks opposite mean biases at atmospheric and elevated pressure. The largest absolute relative error is 19.3645%. The source uncertainty semantics remain unresolved. No statistical confidence or universal accuracy claim follows. This is measured-data assessment of the methane flame-speed submodel only. See [source audit](experimental-source-audit-v0.4.md) for subsequent experimental datasets.

## Next experimental candidates (not yet executed)

- [Experimental study and power correlation for hydrogen-diluted methane](https://doi.org/10.1016/j.ijhydene.2021.11.243): 298–373 K and 1–5 bar, heat-flux and constant-volume methods, up to 50% H2. Acquire tabulated measurements rather than a fitted correlation.
- [Comparison of methane combustion mechanisms using laminar burning velocity measurements](https://doi.org/10.1016/j.combustflame.2021.111867): ReSpecTh collection with 5500 points in 646 datasets, including methane/H2 mixtures. Source-specific selection and duplicate audit required.
- [Flame Structure at Elevated Pressure Values and Reduced Reaction Mechanisms for the Combustion of CH4/H2 Mixtures](https://doi.org/10.3390/en16227489): measured temperature/species profiles, useful for CO-related validation only after burner geometry and boundary conditions are recovered.
- Measured NO/NO2 under fully specified laboratory reactor conditions: obtain concentration basis, residence definition, pressure, feed composition, measured temperature, and uncertainty. UCI551 turbine data cannot substitute for these conditions.

## Reproduce

```sh
python -m pip install -r requirements.txt
python -m pytest -q -W error tests/test_experimental_flame.py
python scripts/run_experimental_flame.py
python scripts/plot_experimental_flame.py
```

Source workbook integrity and results are recorded in results/experimental_flame/manifest.json. All comparisons are external assessment results, not calibration.
