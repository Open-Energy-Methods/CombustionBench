# v0.3-B — alternative kinetic mechanism comparison

Status: original Glarborg conversion rejected; revised CRECK comparison numerically verified. Baseline v0.3-A remains verified.

## Scientific rationale

The initial Glarborg third-party YAML failed Cantera validation. See [source audit](mechanism-source-audit.md) for the failed run, exact revision and diagnostic. The explicitly revised comparison uses CRECK C1_C3_HT_NOX_159_2459, acquired from the mechanism developers' pinned CHEMKIN source. This is an alternative model-form sensitivity study, not experimental validation. Different thermochemistry, reaction sets and rate expressions can contribute; neither mechanism is a truth reference.

## Matched protocol

Generate the fresh premix separately within each mechanism. Use the same inlet temperature (700 K), pressure, fuel mole fractions, equivalence ratio, actual 2 ms PSR inventory time and 10 ms PFR evolution. Apply the same frozen dilution and finite-rate wall cooling as v0.2-B. Never map a GRI composition onto an alternative species basis. Mechanism-specific primary states are intentionally allowed to differ; this is an end-to-end comparison, not a fixed-state kinetics isolation.

Two mechanisms x 2 pressures (5/20 bar) x 2 hydrogen levels (0/30 vol%) x 2 equivalence ratios (.45/.55) x 2 air ratios (.25/.5) x 3 conductances (0/100/500 kW/kg/K) x 3 times (1/5/20 ms). 16 primary states, 96 parcel integrations, 288 sampled rows, 144 cross-mechanism pairs. Compare within-mechanism hydrogen and cooling responses and their sign agreement across models. A deadband of 1e-4 K or 1e-10 mol/kg primary is used for response signs. Ratios with denominator <=1e-12 mol/kg primary are undefined and not replaced by zero. Absolute deltas are always retained.

Check PSR and PFR mass/element/enthalpy closure, actual residence time, mixing and cooling closure, GRI reproduction (720 endpoint field checks), required species, finite outputs and unique keys. Require pinned source hashes, strict conversion, advertised counts and finite rate probes before starting the sweep. Record Cantera warnings for inspection; do not silently disable validation or modify the source. 20 bar remains an extrapolative sensitivity condition for the GRI mechanism; the alternative mechanism's domain must be assessed separately. A failure is an explicit blocker, not evidence of physical extinction. Do not rank accuracy without independent data. No flame-speed, extinction-boundary or experimental comparison is included in this stage. NO+NO2 remains a molar model diagnostic, not measured regulatory NOx.

## Verified numerical evidence

[Successful revised workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49952865498), source commit `532d710d18bceaf41f1df8bed36428115b0ebeb0`, [complete artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49952865498/artifacts/17071325396). Nine tests passed with warnings treated as errors. Strict conversion and all ten finite-rate probes passed. The archive was downloaded and CRC-tested; all 288 sweep rows have unique keys; all 720 GRI endpoint checks meet their tolerances. The mechanism comparison produced 144 paired rows, 144 within-mechanism hydrogen pairs and 192 cooling pairs. No recorded Cantera warnings. Maximum scaled parcel energy residual 5.46246e-6.

| Response | Sign agreement (both pressures pooled) |
|---|---:|
| Hydrogen, CO | 71/72 |
| Hydrogen, NO | 72/72 |
| Hydrogen, NO2 | 72/72 |
| Hydrogen, NO+NO2 | 72/72 |
| Cooling, CO | 92/96 |
| Cooling, NO | 96/96 |
| Cooling, NO2 | 96/96 |
| Cooling, NO+NO2 | 96/96 |

Both mechanisms predict positive hydrogen responses for NO, NO2 and their molar sum at all selected matched conditions. Cooling decreases NO and NO+NO2 and increases NO2 in all selected matched conditions in both mechanisms. CO responses are not uniformly monotone. These are counts of correlated grid samples, not statistical probabilities. Within this grid, the largest absolute temperature difference between mechanisms is under 0.973 K; the NO2 inventory ratios nonetheless vary substantially.

| Pressure | CRECK/GRI CO median | NO median | NO2 median | NO+NO2 median | NO2 min–max |
|---|---:|---:|---:|---:|---:|
| 5 bar | 0.996697 | 1.166340 | 1.332181 | 1.180779 | 0.922890–2.545720 |
| 20 bar | 0.978508 | 1.125826 | 1.275487 | 1.152336 | 0.891663–2.398818 |

Mechanism disagreement is not a calibrated uncertainty interval. The results are numerical model-form sensitivity, not experimental accuracy rankings. Source blob identities and SHA-256 values are in results/verified-v0.3b/provenance.json. The original CHEMKIN files remain unmodified. Full raw outputs and figures are in the linked artifact, subject to retention.

## Reproduce

```sh
python scripts/fetch_alternative_mechanism.py
python -m pytest -q tests/test_mechanism_compare.py
python scripts/run_mechanism_compare.py
python scripts/plot_mechanism_compare.py
```

All results and provenance are in results/mechanism_compare; six figures in figures/mechanism_compare. The alternative mechanism source bytes are not uploaded as an artifact. The above results are from the verified CRECK comparison, not from the rejected Glarborg conversion.
