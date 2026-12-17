# v0.4-C1 — transport-enabled experimental mechanism comparison

Status: implementation pending numerical verification. Proceed in parallel with v0.4-B1 while the larger experimental supplements remain unavailable.

## Source and transport conversion
The accepted homogeneous CRECK159 mechanism has no transport data. Its developers publish TOT2003.TRAN alongside the same kinetics and thermodynamics at revision 640d5b492d849e33c08bfbbd9d3de25dd074c9a4. Pin transport blob 45c8a7bf53dc3a3d4cddb4251ffc7626bcba23d8, 183805 bytes. [Source](https://github.com/CRECKMODELING/Kinetic-Mechanisms/tree/640d5b492d849e33c08bfbbd9d3de25dd074c9a4/Gas-Phase/CoreMechanism_C0-C4/Soot-NOx/C1_C3_HT_NOX_159_2459). Retrieve and verify all three files. Convert strictly, without modifying rates or filling missing transport parameters. Check 159 species, 2459 reactions, exact species/equation identities, thermochemical arrays and forward/reverse rate constants at 16 shared pressure/temperature states; check finite transport properties. This is a sampled consistency check, not proof of mathematical identity across all states or accuracy of transport coefficients. Record diagnostics and hashes; do not redistribute source files. A failed conversion is an explicit blocker.

## Predeclared small comparison
Use the six existing Gu methane domain-check anchors (workbook rows 3,21,22,39,40,57; 1,5,10 atm, lean/rich bounds), and the nine Dirrenberger secondary observations already in the repository. The Gu subset is selected by conditions, not prior residuals. Use matched source T/p for Gu; 298 K/1 atm remain provisional assumptions for Dirrenberger, though Eckart's discussion corroborates 298 K for its literature comparison at 30/50% H2 (DOI 10.1016/j.ijhydene.2021.11.243). Exact original nine-point conditions and uncertainty remain unverified. Mixture-averaged without thermal diffusion for all 15 observations; additional multicomponent with Soret for the nine hydrogen observations. Two mechanisms x 24 simulations = 48 cases. Use identical fixed numerical refinement, mass flux closure <=1e-4 and grid change <=3%. The width protocol matches the original initial width but this phase does not repeat independent wide-domain checks for CRECK; complete those before any final accuracy ranking. Separate results by dataset and transport; no global pooling, fitting, model selection or claims of independent validation of pollutant chemistry. Report all failures and require full paired coverage before aggregate scoring.

## Acquisition status
Eckart and Gerasimov supplements still not accessible in this session; ReSpecTh search landing page does not expose a verified numerical payload. New candidate: Al-Khafaji et al., Fuel 354 (2023) 129331, DOI 10.1016/j.fuel.2023.129331, [open accepted manuscript](https://eprints.whiterose.ac.uk/id/eprint/202439/). Relevant pressure and temperature coverage, but actual numerical tables must be recovered before use. No guessed or digitized targets added here. v0.4-B2 remains open.

## Reproduce
```sh
python scripts/fetch_creck_transport.py
python -m pytest -q -W error tests/test_experimental_mechanisms.py
python scripts/run_experimental_mechanisms.py --mechanism GRI30
python scripts/run_experimental_mechanisms.py --mechanism CRECK159
python scripts/compare_experimental_mechanisms.py
```
The CI matrix executes each mechanism independently and aggregates only on success. Result files remain separate from v0.4-A/B1. No comparative results before CI and artifact inspection.
