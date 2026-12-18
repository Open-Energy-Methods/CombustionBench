# Author-supplied Gerasimov reduced reaction mechanisms

From the same supplied publisher supplemental archive (`energies-16-07489-s001.zip`, SHA256 `0be5d2418621d2c807c64d3a70c5b904de70e12e883e46d93ee164292947829e`) associated with Gerasimov, Bolshova, Osipova, Dmitriev, Knyazkov and Shmakov (2023), [DOI 10.3390/en16227489](https://doi.org/10.3390/en16227489), Energies 16(22), 7489, open access CC BY 4.0. These four files are exact, unmodified author-supplied member bytes; the original copyright notices and input comments remain intact. The authors' source is separate from CombustionBench code.

RMech1 declares 30 species and 70 reactions; RMech2 declares 19 species and 31 reactions, although the publication describes 21 species. No guessed species or reaction edits are added. Shared thermodynamics and transport list 30 species; the conversion selects only the declared transport records byte-for-byte, with no changed coefficients. The strict Cantera conversion, element balance, thermo limits and sampled transport checks are required before numerical use.

```sh
python scripts/prepare_gerasimov_mechanisms.py --mechanism RMech1 --output results/rmech1_preflight
python scripts/prepare_gerasimov_mechanisms.py --mechanism RMech2 --output results/rmech2_preflight
```
