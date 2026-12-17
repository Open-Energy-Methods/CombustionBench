# Experimental source audit — v0.4

Three primary or literature-collection articles were supplied as full-text PDFs and inspected for the experimental assessment plan. Only bibliographic metadata, engineering notes and hashes are committed; the supplied PDFs are not redistributed. The source supplements, raw measurements and their licenses must be checked separately. Do not treat figures or fitted curves as exact tabulated measurements.

## A. Eckart, Pizzuti, Fritsche and Krause (2022)

*International Journal of Hydrogen Energy* 47, 6334–6348. DOI [10.1016/j.ijhydene.2021.11.243](https://doi.org/10.1016/j.ijhydene.2021.11.243). Inspected PDF SHA-256: `6d235b359cd27b071c29fb06f9f373147220e28beba77a576db2acc4a25de28a`. Article CC BY-NC-ND 4.0.

- More than 250 experimental observations, up to 50% H2 by fuel volume, equivalence ratio 0.6–1.6, 298–373 K and 1–5 bar across the experiments.
- PDF pp. 4–5: distinguish the heat-flux burner (near-atmospheric pressure, 308 and 373 K, planar unstretched velocity) from the constant-pressure extrapolation of spherical flames in a constant-volume chamber (298 K; pressure series). These are not a full factorial grid.
- PDF p. 6, Figs. 3–4: experimentally measured heat-flux series; high-H2 points at 373 K are missing where the burner could not stabilize a planar flame. Do not fill the missing points with the fitted power law.
- PDF pp. 8–9, Figs. 6–8: distinguish measurements, predictions from the authors' correlation and literature comparator points. Do not mix 308 K heat-flux data with 298 K chamber data as a single isothermal series.
- Uncertainties are provided in the supplementary material. Acquire the numerical supplement before scoring. If unavailable, explicitly labeled figure digitization with a quantified extraction error is a fallback, not an exact source table. No author-fitted correlation is used as experimental ground truth.
- Target: v0.4-B; report error by H2 fraction, temperature, pressure, phi and method, plus matched H2 enhancement and pressure/temperature exponent diagnostics where conditions permit. Include mixture-averaged vs multicomponent and thermal-diffusion sensitivity as a prespecified numerical study.

## B. Zhang, Zsely, Papp, Nagy and Turanyi (2022)

*Combustion and Flame* 238, 111867. DOI [10.1016/j.combustflame.2021.111867](https://doi.org/10.1016/j.combustflame.2021.111867). Inspected PDF SHA-256: `06d7e629d51c2a82eccb004136c0255169ed4af4ed456bf37a3e564b74eadf04`. Article CC BY-NC-ND 4.0.

- 5500 points in 646 datasets from 111 publications. PDF p. 3 Table 1 covers six measurement methods, several fuel/diluent combinations. The article distinguishes methane/hydrogen from methane/CO and ternary fuels.
- PDF pp. 5–6: the authors actually scored 4414 points from 494 datasets after removing 1086 points in 152 datasets based on their screening criteria, including agreement with mechanisms and missing stretch/heat-loss corrections. The full database is not identical to the scored subset. Preserve author exclusions, but distinguish methodological exclusions from outcome-based exclusions. Do not silently repeat outcome filtering.
- PDF pp. 2–3: distinguishes reported experimental errors from assigned default uncertainty, fitted scatter and minimum error floors. Retain the origin of each uncertainty; do not describe all as measured error bars. Where applicable, use per-dataset weighted E and signed D in addition to observation-weighted metrics, with explicit uncertainty assumptions.
- [ReSpecTh indirect data](https://respecth.elte.hu/indirect), [RKD specification](https://respecth.elte.hu/rkdformat). Acquire source XML and Table A/associated supplements; record source identifiers, revision/hash, original paper, composition, units and exclusion reason. Deduplicate overlapping studies including Gu and Dirrenberger rather than count recompiled measurements as new independent experiments.
- Target: v0.4-B/C larger matched benchmark, with source-grouped reporting. The CRECK-2014 mechanism tested in this paper is not established to be identical to our pinned CRECK159 revision. A separate transport-enabled conversion is required.

## C. Gerasimov, Bolshova, Osipova, Dmitriev, Knyazkov and Shmakov (2023)

*Energies* 16, 7489. DOI [10.3390/en16227489](https://doi.org/10.3390/en16227489). Inspected PDF SHA-256: `c33c029ba0ddd3ab6c6604678c10fed82a03bcf27ec6d5844127c9772650030a`. Article CC BY 4.0.

- PDF p. 3 Table 1: 18 burner-stabilized CH4/H2/O2/Ar flames; 25/50/75% H2 in fuel, phi 0.8/1.2, 1/3/5 atm; nominal Ar dilution 75%. Published mole fractions are rounded; preserve reported composition and document normalization and recalculated phi. Use mass flux, not total mass flow: published g/(cm2 s) values convert to kg/(m2 s) by factor 10.
- Burner surface temperature 368 K. PDF pp. 4–5: measured temperature uncertainty ±40 K; stable species including CO estimated ±20% of maximum mole fraction; many intermediate species ±50%. These are accuracy estimates, not automatically Gaussian standard deviations. HAB accuracy ±0.01 mm. Temperatures measured with probe disturbance and radiation correction.
- PDF pp. 5 and 11: simulations prescribe measured temperature profiles. Use a burner-stabilized 1D species-transport model with fixed inlet mass flux and measured T(x), not a freely propagating adiabatic flame or a PSR/PFR. No claim to predict temperature when it is imposed. Report species residuals at measured locations, peak magnitudes and locations, and sensitivity to temperature uncertainty; do not optimize spatial shifts against measured CO.
- PDF p. 10 Table 4 gives nine literature LBV values attributed to Dirrenberger et al. (three H2 fractions by three equivalence ratios). Useful potential small secondary-source cross-check; confirm exact inlet T/pressure and duplicate provenance in original study before using them as benchmark targets.
- PDF pp. 4–5 Table 2: the measured species include CO, CO2, H2O, CH4, H2, O2, H/OH/HO2 and others but not NO or NO2. O2/Ar rather than air; this is a CO/speciation assessment, not NOx validation.
- [Supplementary material](https://www.mdpi.com/article/10.3390/en16227489/s1), especially Table S1 (measured temperature and species profiles for all 18 flames). RMech1/2 CHEMKIN files are supplementary candidates, not necessary to start GRI assessment. Their nitrogen chemistry is not established for NOx work.
- Target: v0.4-D. No numerical comparison until the raw profile coordinates and units are acquired.

## Acquisition status and sequencing

The main articles are sufficient to fix the scientific protocol, but their separate numerical supplements have not been acquired or inspected. Journal supplement pages were inaccessible during this audit; ReSpecTh landing page identified but no selected RKD payload verified. No digitized values or synthetic observations are substituted. Next: obtain Eckart numerical supplement (highest priority for H2/air), Gerasimov Table S1 (highest priority for CO profiles), and Zhang supplementary tables plus RKD XML selection. v0.4-E still requires actual measured nitrogen-species profiles under adequately documented conditions.
