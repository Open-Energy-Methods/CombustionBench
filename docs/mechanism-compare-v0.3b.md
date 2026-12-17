# v0.3-B — alternative kinetic mechanism comparison

Status: implementation pending source retrieval and numerical verification. Baseline v0.3-A remains verified.

## Scientific rationale

GRI-Mech 3.0 is a historical natural-gas mechanism. Glarborg, Miller, Ruscic and Klippenstein, "Modeling nitrogen chemistry in combustion", Progress in Energy and Combustion Science 67 (2018), 31–68, DOI https://doi.org/10.1016/j.pecs.2018.01.002, provides a substantially different nitrogen-chemistry basis. A third-party Cantera YAML conversion is available at https://github.com/jiweiqi/CollectionOfMechanisms/tree/master/Nitrogen/Glarborg . Its published YAML lists CH4, H2, CO, NO, NO2, OH and HO2. It is not assumed to be a certified copy of the authors' mechanism. The upstream file is not bundled. The acquisition script resolves the upstream master git SHA, fetches the YAML at that revision, and records the exact SHA-256. An explicit revision and expected hash can be supplied for repeat execution. First-run source resolution is intentionally not yet locked; freeze the verified revision and digest after inspection. No substitution with another mechanism if retrieval or parsing fails.

The comparison tests model-form sensitivity. Different thermochemistry, reaction sets and rate expressions can all contribute; neither mechanism is a truth reference. See also https://doi.org/10.1016/j.jaecs.2020.100014 for an independent published comparison of NO mechanisms under different (boiler) conditions.

## Matched protocol

Generate the fresh premix separately within each mechanism. Use the same inlet temperature (700 K), pressure, fuel mole fractions, equivalence ratio, actual 2 ms PSR inventory time and 10 ms PFR evolution. Apply the same frozen dilution and finite-rate wall cooling as v0.2-B. Never map a GRI composition onto an alternative species basis. Mechanism-specific primary states are intentionally allowed to differ; this is an end-to-end comparison, not a fixed-state kinetics isolation.

Two mechanisms x 2 pressures (5/20 bar) x 2 hydrogen levels (0/30 vol%) x 2 equivalence ratios (.45/.55) x 2 air ratios (.25/.5) x 3 conductances (0/100/500 kW/kg/K) x 3 times (1/5/20 ms). 16 primary states, 96 parcel integrations, 288 sampled rows, 144 cross-mechanism pairs. Compare within-mechanism hydrogen and cooling responses and their sign agreement across models. A deadband of 1e-4 K or 1e-10 mol/kg primary is used for response signs. Ratios with denominator <=1e-12 mol/kg primary are undefined and not replaced by zero. Absolute deltas are always retained.

Check PSR and PFR mass/element/enthalpy closure, actual residence time, mixing and cooling closure, GRI reproduction (720 endpoint field checks), required species, finite outputs and unique keys. Record Cantera warnings for inspection; do not silently disable validation or modify the source. 20 bar remains an extrapolative sensitivity condition for the GRI mechanism; the alternative mechanism's domain must be assessed separately. A failure is an explicit blocker, not evidence of physical extinction. Do not rank accuracy without independent data. No flame-speed, extinction-boundary or experimental comparison is included in this stage. NO+NO2 remains a molar model diagnostic, not measured regulatory NOx.

## Reproduce

```sh
python scripts/fetch_alternative_mechanism.py
python -m pytest -q tests/test_mechanism_compare.py
python scripts/run_mechanism_compare.py
python scripts/plot_mechanism_compare.py
```

All results and provenance are in results/mechanism_compare; six figures in figures/mechanism_compare. The alternative mechanism source bytes are not uploaded as an artifact. No numerical conclusions before verification.
