# Alternative kinetic mechanism source audit

## Glarborg third-party conversion — rejected

The [first comparison workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49952048325) passed its seven GRI-based tests and retrieval but failed loading the alternative with Cantera 3.2.0. No cross-mechanism results were produced. Source commit of our experiment: `f7080c3b8eeb82bb98f97b1026d95050881583ff`. Upstream revision: `8a8cb52ac3c31b2f4c93d7d4568a844c8da395a5`; original SHA-256 `bce1ce20e14cf054c71847d5ff58b39c8e3df7cf3e9f930811f4855809d65a77`. [Exact YAML](https://raw.githubusercontent.com/jiweiqi/CollectionOfMechanisms/8a8cb52ac3c31b2f4c93d7d4568a844c8da395a5/Nitrogen/Glarborg/Glarborg.yaml).

Cantera PlogRate::validate rejected the pressure-dependent coefficients of C2H3 + CH2O <=> C2H4 + HCO (YAML line 3787) and HCCO + OH <=> CH2 + CO2 (line 4774). This documents rejection of that specific third-party conversion, not the physical validity of the original published Glarborg mechanism. The Cantera documentation explains why a nonpositive pressure-node rate is incompatible with logarithmic interpolation: https://cantera.org/stable/reference/kinetics/rate-constants.html . Deleting or changing the rejected expressions is outside this study. No patched version or suppressed validation was used.

## Explicitly revised comparator — CRECK159

Rather than silently substitute a mechanism, v0.3-B revision 2 changes the comparator to the authors' publicly distributed CRECK C1_C3_HT_NOX_159_2459 source. [Pinned author source](https://github.com/CRECKMODELING/Kinetic-Mechanisms/tree/640d5b492d849e33c08bfbbd9d3de25dd074c9a4/Gas-Phase/CoreMechanism_C0-C4/Soot-NOx/C1_C3_HT_NOX_159_2459). The author README identifies 159 species and 2459 reactions. Its listed publications include Keromnes et al. (2013), DOI 10.1016/j.combustflame.2013.01.001; Bagheri et al. (2020), DOI 10.1016/j.combustflame.2019.10.014; and Song et al. (2019), DOI 10.1016/j.proci.2018.06.115.

| Input | Expected Git blob SHA-1 | Expected bytes |
|---|---|---:|
| kinetics.CHEMKIN.CKI | 086298b5614a08ea1755bc1196f7c97be98eb144 | 331707 |
| thermo.CHEMKIN.CKT | da1bf8cfea10f220944f89a0e7f4a851e8d2fa39 | 52013 |

Both raw files are checked against exact repository blob identities; SHA-256 is additionally recorded. Conversion uses Cantera 3.2.0 ck2yaml with default strict parsing and validation, without transport data (homogeneous zero-dimensional reactors). Require the advertised species and reaction counts, required species, ideal-gas phase, and finite rates at ten selected pressure/temperature states. Record conversion logs, warnings and generated YAML digest. The generated digest may differ on regeneration because of conversion metadata. No source bytes are redistributed. On failure, publish diagnostics, not invented numerical comparisons. This is a new candidate, not an accepted mechanism until the strict conversion and matched study pass. Its experimentally supported application domain must be assessed separately; neither comparator is a ground-truth reference.

## CRECK verification outcome

The revised [workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49952865498) passed strict conversion, 159 species/2459 reactions, ten finite-rate probes and the entire matched campaign. Source SHA-256 values: kinetics `edb943704aff0c1996760e63cbc4c842fb32f6ebab8e4e92b5c6c52e20ca4479`; thermo `c85f93b6e86487238428be35d4184045f536ca2bccab251607f1a1848c2175cc`. Generated YAML digest for this run: `30a9e073ab0922e3474742c05b40fec6b8fcfd7608aa08ad7a5b77ddb8529d0a`. No rates edited. No load warnings recorded. See [verified comparison](mechanism-compare-v0.3b.md#verified-numerical-evidence). This establishes numerical usability, not experimental accuracy.
