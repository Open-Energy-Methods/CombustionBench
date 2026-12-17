# v0.4-D3 — original source acquired and measured campaign

Status: Table S1 acquired from the user-supplied original publisher ZIP; normalized source and loader checks passed locally. The real numerical campaign is dispatched via the 18-case GitHub matrix. Numerical results are not accepted until the workflow produces evidence and the gates are inspected.

## Source normalization

The original workbook is in [data/experiments/gerasimov](../data/experiments/gerasimov), with attribution, exact SHA256, reproduction instructions, exception ledger and case coverage. Six sheets encode pressure and equivalence ratio, each with three explicitly labeled H2 blocks. The HAB axis in column A applies to the species columns; the independent temperature coordinate is the column labeled x, mm. Source values are copied unchanged (no fit or regridding). All temperature profiles start with the authors' assigned 368 K boundary; hence 246 temperature entries include 18 boundary values rather than 246 independent temperature observations.

There are 3509 nonblank species cells across 18 flames and 15 species. The primary numerical comparison includes 3475, including 328 CO entries. Preserve explicit zeros but never substitute missing cells. The 34 excluded entries are:
- 17 negative mole fractions (physically invalid, possibly experimental noise; no clipping or interpretation as zero).
- 16 observations beyond the end of the reported temperature profile (the two 1 atm rich 25%/50% H2 cases; never extrapolate the primary score).
- One source-formula cell, 1atm_fi=0.8!P54, = (P53+P55)/2; not an independent observation.

16 included observation cells have a repeated species/HAB coordinate, distributed over eight duplicate coordinate pairs in two 5 atm lean cases. Both source rows are retained and labeled in the exceptions ledger; their statistical independence is unknown. No averaged or reinterpreted replicate value is introduced. The resulting profile residuals are observation-weighted; repeated entries are not independent validation experiments. 3 atm rich 75% H2 has no OH column in the source; never fabricate the missing profile. The workbook does not provide NO or NO2 measurements. Temperature is prescribed, not model-predicted.

## Numerical verification correction

The D2 CI [50174667577](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50174667577) completed 12 tests and failed the multicomponent/Soret artificial smoke case because raw composition closure was 4.124e-6 (limit 1e-6). This is not a measured profile result and was not discarded. D3 tightens Cantera nonlinear tolerances and applies a fixed-grid re-solve only when a numerical gate fails; no tolerance relaxation, output normalization, profile fit, or gate change. The dedicated burner tests must pass before a numerical verification claim. Numerical gate failures in measured cases are recorded and may leave the campaign incomplete.

## Execution

The matrix runs all four prescribed-temperature configurations for each of 18 cases, on original and 25% extended domains with coarse/fine grids. Each case produces status, profile metrics and point-level residuals, plus a manifest. The aggregate job reports any missing/failed configuration, preserves all returned evidence and calculates grouped CO metrics only for numerically admissible configurations (reports counts). No accuracy ranking or completeness claim from successful cases alone. This is a fixed-temperature CO and speciation assessment, not engine pollutant/NOx or heat-transfer validation.
