# v0.4-C1 — transport-enabled experimental mechanism comparison

Status: all 72 revised numerical simulations completed, all 24 matched configuration pairs available; exact source conditions and independent wide-domain checks remain unresolved for the limitations below. Proceed in parallel with v0.4-B1 while the larger experimental supplements remain unavailable.

## Source and transport conversion
The accepted homogeneous CRECK159 mechanism has no transport data. Its developers publish TOT2003.TRAN alongside the same kinetics and thermodynamics at revision 640d5b492d849e33c08bfbbd9d3de25dd074c9a4. Pin transport blob 45c8a7bf53dc3a3d4cddb4251ffc7626bcba23d8, 183805 bytes. [Source](https://github.com/CRECKMODELING/Kinetic-Mechanisms/tree/640d5b492d849e33c08bfbbd9d3de25dd074c9a4/Gas-Phase/CoreMechanism_C0-C4/Soot-NOx/C1_C3_HT_NOX_159_2459). Retrieve and verify all three files. The unmodified transport file failed strict conversion (duplicate records). See the audit below. Derive two explicitly labelled tables by selecting the first or last published record for every required species, then convert each strictly, without modifying reaction rates or inventing transport coefficients. Check 159 species, 2459 reactions, exact species/equation identities, thermochemical arrays and forward/reverse rate constants at 16 shared pressure/temperature states; check finite transport properties. This is a sampled consistency check, not proof of mathematical identity across all states or accuracy of transport coefficients. Record diagnostics and hashes; do not redistribute source files. A failed conversion is an explicit blocker.

## Predeclared small comparison
Use the six existing Gu methane domain-check anchors (workbook rows 3,21,22,39,40,57; 1,5,10 atm, lean/rich bounds), and the nine Dirrenberger secondary observations already in the repository. The Gu subset is selected by conditions, not prior residuals. Use matched source T/p for Gu; 298 K/1 atm remain provisional assumptions for Dirrenberger, though Eckart's discussion corroborates 298 K for its literature comparison at 30/50% H2 (DOI 10.1016/j.ijhydene.2021.11.243). Exact original nine-point conditions and uncertainty remain unverified. Mixture-averaged without thermal diffusion for all 15 observations; additional multicomponent with Soret for the nine hydrogen observations. GRI plus two CRECK transport variants x 24 simulations = 72 cases. Report variant spread as a source-selection sensitivity, not a calibrated uncertainty interval. Use identical fixed numerical refinement, mass flux closure <=1e-4 and grid change <=3%. The width protocol matches the original initial width but this phase does not repeat independent wide-domain checks for CRECK; complete those before any final accuracy ranking. Separate results by dataset and transport; no global pooling, fitting, model selection or claims of independent validation of pollutant chemistry. Report all failures and require full paired coverage before aggregate scoring.

## Transport-source ambiguity audit

[Initial workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50049671810): GRI job completed all 24 cases; CRECK job failed strict conversion with duplicate transport entries (e.g. AR/N2/HE/H2/H at lines 501–505). No CRECK flame simulations ran. Diagnostic artifact [17115500357](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50049671810/artifacts/17115500357). The homogeneous CRECK kinetics conversion remains successful and unchanged.

The exact pinned original transport file has 1329 distinct species names and 1997 numeric records. 596 species names have repeated records; 32 have conflicting numeric coefficients. All 159 required mechanism species are present, 106 have duplicate records, and 21 have conflicting numeric definitions. For example, C2H4 has published rows 50/544 with well depth 238.4 K and diameter 3.496 angstrom, versus row 1074 with 280.8 K and 3.971 angstrom. Selecting one silently would be unjustified. The source does not establish which conflicting definition is intended for this specific mechanism.

Two explicit policies select the first or last numeric record in original file order, only for the 159 required species. Preserve the selected original line unchanged and log every candidate line with its coefficients and selected status. Equivalent numeric duplicates (including different decimal formatting) are distinguished from conflicting duplicates. No use of --permissive, no invented missing values and no kinetic edits. The policy variants are sensitivity cases, not author-certified transport mechanisms. Multiple conflicting species are changed jointly, so the resulting spread cannot identify individual transport-parameter sensitivity or bound the full uncertainty. The source audit must reproduce the 159/106/21 counts before conversion. Record original and derived file digests. Both variants must pass strict conversion and the sampled chemistry checks. CRECK homogeneous thermo data report a 300 K lower limit; some Gu and assumed hydrogen inputs fall below that. Flag each such condition explicitly; these are slight extrapolations, not accepted in-domain accuracy evidence. Do not select a policy using experimental errors.

## Acquisition status
Eckart and Gerasimov supplements still not accessible in this session; ReSpecTh search landing page does not expose a verified numerical payload. New candidate: Al-Khafaji et al., Fuel 354 (2023) 129331, DOI 10.1016/j.fuel.2023.129331, [open accepted manuscript](https://eprints.whiterose.ac.uk/id/eprint/202439/). Relevant pressure and temperature coverage, but actual numerical tables must be recovered before use. No guessed or digitized targets added here. v0.4-B2 remains open.

## Reproduce
```sh
python scripts/fetch_creck_transport.py --policy first
python scripts/fetch_creck_transport.py --policy last
python -m pytest -q -W error tests/test_experimental_mechanisms.py
python scripts/run_experimental_mechanisms.py --mechanism GRI30
python scripts/run_experimental_mechanisms.py --mechanism CRECK159_first
python scripts/run_experimental_mechanisms.py --mechanism CRECK159_last
python scripts/compare_experimental_mechanisms.py
```
The CI matrix executes GRI and each transport variant independently and aggregates only on success. Result files remain separate from v0.4-A/B1. See the verified numerical evidence below.

## Verified numerical evidence (2026-12-17)

[Workflow 50051739885](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50051739885) completed all three mechanism jobs and the comparison job successfully. The [comparison artifact](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50051739885/artifacts/17127261520) was downloaded and inspected. All 72 predictions have pass status, with 24 matched pairs; the three source manifests use identical Gu and secondary hydrogen source hashes. Independent recalculation from the archived predictions reproduced RMSE and MAPE for all nine aggregate groups. Maximum grid change across the 72 cases was 1.635%; maximum relative mass-flux residual was 5.48e-5 on the coarse grids and 1.92e-6 on fine grids. Exact artifact bytes are retained as individual files in [results/verified-v0.4c1](../results/verified-v0.4c1), with hashes in evidence.json.

| Observation group | n | GRI MAPE | CRECK first MAPE | CRECK last MAPE |
|---|---:|---:|---:|---:|
| Gu methane, mixture-averaged | 6 | 8.238% | 9.570% | 9.615% |
| Dirrenberger secondary, mixture-averaged | 9 | 6.478% | 5.959% | 5.960% |
| Dirrenberger secondary, multicomponent + Soret | 9 | 7.911% | 7.549% | 7.550% |

The largest absolute first/last relative speed difference is 0.184% for the six Gu anchors, 0.0238% for the nine hydrogen mixture-averaged runs, and 0.0420% for the nine hydrogen Soret runs. This is a joint sensitivity to two record-selection policies on these cases only, not a transport uncertainty interval and not a result about CO or NOx. All 18 CRECK hydrogen runs per policy are at assumed 298 K, below the mechanism's reported 300 K lower thermo limit; the six Gu anchors are within it. Different transport/kinetic effects and source condition uncertainty preclude claiming a universal mechanism ranking.
