# Verified v0.1 baseline

Source commit: `dff90ec9bcede5a1140d96556a3581cdc1bd1e79`. [Full successful CI run](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49927190784) (16 tests, complete pipeline). [Artifact: eight CSVs and six figures](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/49927190784/artifacts/17059606761).

The artifact was downloaded and compared with the supplied original package. All eight CSV schemas and row counts agree (flame-speed rows aligned by fuel, phi and pressure). Maximum absolute differences: flame speed 1.23e-11 m/s, network temperature 4.62e-7 K, network NO 1.68e-7 ppmvd15 and network CO 9.15e-5 ppmvd15. Extinction values and reference-point calculation agree. These are near-reproduction results, not bitwise identity.

| Quantity | Verified baseline |
|---|---|
| Equilibrium temperature rise, 30 vol% H2, phi 0.35–0.65 | 14.45–19.54 K |
| NO ratio at fixed phi, burning pairs | 1.350–1.469 |
| NO ratio at equal exit temperature, interpolated overlap | 1.050–1.188 |
| CO ratio at equal exit temperature, interpolated overlap | 0.905–0.912 |
| Nominal 2 ms extinction phi, methane / 30 vol% H2 | 0.400293 / 0.373340 |
| Reference equilibrium temperature at lambda 3.2 and 680 K inlet | 1417.509 K |

The nominal PSR time uses fresh-gas density times initial volume divided by flow. It is not necessarily hot reactor inventory divided by mass flow. All original results retain their original definitions. The v0.2 audit is separate and must not overwrite v0.1. No engine validation. GRI-Mech 3.0 at 20 bar is extrapolative; NO only. Artifact availability is subject to GitHub retention.
