# Gerasimov et al. (2023), supplementary Table S1

**Source attribution:** I. E. Gerasimov, T. A. Bolshova, K. N. Osipova, A. M. Dmitriev, D. A. Knyazkov, A. G. Shmakov, *Flame Structure at Elevated Pressure Values and Reduced Reaction Mechanisms for the Combustion of CH4/H2 Mixtures*, Energies 16(22), 7489, DOI [10.3390/en16227489](https://doi.org/10.3390/en16227489). The open-access article is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); data are attributed to the authors. The workbook is the unchanged Table S1 member from the user-supplied [publisher supplementary archive](https://www.mdpi.com/article/10.3390/en16227489/s1). Source bytes and normalized data are distinguished from CombustionBench code. Only this workbook from the archive is stored here; the reduced mechanisms and other files are not redistributed in this phase.

Original workbook SHA256: 941baf1b30e7870ee6d8d67171548d5656b37866afa68daa294f20f97f46e713.
Original supplied archive SHA256: 0be5d2418621d2c807c64d3a70c5b904de70e12e883e46d93ee164292947829e.

Reproduce the normalized dataset (output directory separate from source):
```sh
python scripts/normalize_gerasimov.py --source data/experiments/gerasimov/Table_S1.xlsx --output results/gerasimov_source
python -m pytest -q -W error tests/test_gerasimov_source.py
python scripts/run_burner_profiles.py --dataset results/gerasimov_source --output results/burner_profiles/run01
```

The tracked manifest, coverage and exceptions are exact output snapshots. The full normalized temperature and species CSVs are generated from the workbook to avoid duplicating the source dataset in version control. The source test regenerates them and compares their hashes to the pinned manifest. Raw and normalized values are in wet mole fraction (the published speciation includes H2O) and HAB mm; no zero fill, extrapolated measurements, temperature fitting or coordinate shifts.
