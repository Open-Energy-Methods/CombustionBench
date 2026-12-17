# v0.3-B — alternative kinetic mechanism comparison

Status: original Glarborg conversion rejected; CRECK recovery implementation pending strict conversion and numerical verification. Baseline v0.3-A remains verified.

## Scientific rationale

The initial Glarborg third-party YAML failed Cantera validation. See [source audit](mechanism-source-audit.md) for the failed run, exact revision and diagnostic. The explicitly revised comparison uses CRECK C1_C3_HT_NOX_159_2459, acquired from the mechanism developers' pinned CHEMKIN source. This is an alternative model-form sensitivity study, not experimental validation. Different thermochemistry, reaction sets and rate expressions can contribute; neither mechanism is a truth reference.

## Matched protocol

Generate the fresh premix separately within each mechanism. Use the same inlet temperature (700 K), pressure, fuel mole fractions, equivalence ratio, actual 2 ms PSR inventory time and 10 ms PFR evolution. Apply the same frozen dilution and finite-rate wall cooling as v0.2-B. Never map a GRI composition onto an alternative species basis. Mechanism-specific primary states are intentionally allowed to differ; this is an end-to-end comparison, not a fixed-state kinetics isolation.

Two mechanisms x 2 pressures (5/20 bar) x 2 hydrogen levels (0/30 vol%) x 2 equivalence ratios (.45/.55) x 2 air ratios (.25/.5) x 3 conductances (0/100/500 kW/kg/K) x 3 times (1/5/20 ms). 16 primary states, 96 parcel integrations, 288 sampled rows, 144 cross-mechanism pairs. Compare within-mechanism hydrogen and cooling responses and their sign agreement across models. A deadband of 1e-4 K or 1e-10 mol/kg primary is used for response signs. Ratios with denominator <=1e-12 mol/kg primary are undefined and not replaced by zero. Absolute deltas are always retained.

Check PSR and PFR mass/element/enthalpy closure, actual residence time, mixing and cooling closure, GRI reproduction (720 endpoint field checks), required species, finite outputs and unique keys. Require pinned source hashes, strict conversion, advertised counts and finite rate probes before starting the sweep. Record Cantera warnings for inspection; do not silently disable validation or modify the source. 20 bar remains an extrapolative sensitivity condition for the GRI mechanism; the alternative mechanism's domain must be assessed separately. A failure is an explicit blocker, not evidence of physical extinction. Do not rank accuracy without independent data. No flame-speed, extinction-boundary or experimental comparison is included in this stage. NO+NO2 remains a molar model diagnostic, not measured regulatory NOx.

## Reproduce

```sh
python scripts/fetch_alternative_mechanism.py
python -m pytest -q tests/test_mechanism_compare.py
python scripts/run_mechanism_compare.py
python scripts/plot_mechanism_compare.py
```

All results and provenance are in results/mechanism_compare; six figures in figures/mechanism_compare. The alternative mechanism source bytes are not uploaded as an artifact. No numerical conclusions before verification.
