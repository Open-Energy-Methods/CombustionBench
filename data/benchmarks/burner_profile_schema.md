# Required normalized input (not supplied measurements)

Place a private source bundle in data/experiments/gerasimov/. Retain the original
Table S1 file; no fabricated rows or estimated profiles. The runner requires
manifest.json with source_kind="measured", doi="10.3390/en16227489", table="S1",
species_basis="wet_mole_fraction" (verify before declaring), coordinate_basis=
"height_above_burner_mm", normalization_notes (source worksheet/cell mapping and
any conversions), raw_file, raw_sha256 and normalized_sha256 mapping all three
CSV filenames to their hashes.

cases.csv columns (exact order):
case_id,pressure_atm,nominal_h2_pct,nominal_phi,mass_flux_g_cm2_s,burner_T_K,x_CH4,x_H2,x_O2,x_AR,source_locator

temperature.csv:
case_id,hab_mm,T_K,source_locator

species.csv:
case_id,hab_mm,species,mole_fraction,source_locator

Retain original reported rounded composition; do not fit phi or replace with
air. The reader normalizes the mole fractions after a rounding gate and records
the recalculated equivalence ratio and H2 fraction. The explicit 368 K boundary
anchor at HAB zero may be sourced from the paper (identify it as a boundary
condition, not a measured thermocouple point). No guessed temperature points
or spatial extrapolation. Each species observation retains its original source
locator. Resolve species naming and any dry/wet or ppm basis before ingestion.
The schema is a normalization contract, not a claim that the supplement already
has these columns. The original workbook has not yet been acquired.

## Published operating condition catalog
Copy [gerasimov_table1_cases.csv](gerasimov_table1_cases.csv) as cases.csv, and map each Table S1 profile to its corresponding case_id. The six Table 1 rows apply at each pressure. The loader now checks all mass fluxes and four rounded mole fractions against Table 1; the source itself gives these values (not a stoichiometric reconstruction). The supplement raw_file must be distinct from all normalized files. A hash checks byte consistency, not source authenticity; retain and manually inspect the original publisher file and worksheet/cell mapping before setting source_kind=measured.
