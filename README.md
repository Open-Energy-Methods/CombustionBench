# CombustionBench

Cantera-based reference calculations for hydrogen-enriched methane in idealised lean-premixed gas-turbine combustion. Independent research, AI-assisted implementation. Companion to [ThermoTwin-F](https://github.com/abhijith-sivaprasadan/thermotwin) and [TurbineEmissionsBench](https://github.com/Open-Energy-Methods/TurbineEmissionsBench).

## Studies
- HP equilibrium: 700 K, 20 bar, equivalence ratio 0.35–0.65, 0/10/20/30 vol% H2.
- Freely propagating flames: 32 cases, mixture-averaged transport, 700 K, 1 and 5 bar.
- Adiabatic PSR followed by constant-pressure Lagrangian PFR; inlet-density-defined nominal PSR time 2 ms, PFR 5/10/20 ms.
- Hot-start PSR lean extinction screening; 1/2/5 ms nominal PSR time.
- Comparison with a Python transcription of ThermoTwin-F screening equations.

## Imported prior research findings
The supplied original package reported 32 converged flames and 16 passing tests. At 30 vol% H2 it reported +14–20 K equilibrium temperature at fixed phi, approximately +30% flame speed at phi 0.50, and a reduction of 0.024–0.029 in the idealised hot-start extinction phi. Its reference comparison found ThermoTwin's +37.5 K temperature assumption larger than these calculations support. NO ratios at equal exit temperature were 1.05–1.19 versus the screening factor 1.36; the CO ratio was approximately 0.91 versus 0.895.

The reconstructed baseline has passed the full GitHub Actions pipeline (16 tests); see the [verified baseline record](docs/baseline-v0.1.md) for numerical comparison and the original CI result artifact. The separate [v0.2 residence-time audit](docs/residence-audit-v0.2.md) is under verification; it does not change the baseline.

## Scope and limitations
GRI-Mech 3.0 at 20 bar exceeds its commonly stated pressure range. Treat trends as indicative rather than validated engine predictions. NO only, not total NOx. Dry emissions corrected to 15% O2; no dilution/quench zone, heat loss, detailed mixing, thermoacoustics, or engine measurements. The PSR nominal residence time uses inlet density, not the actual hot reactor mass divided by mass flow. Extinction is an idealised hot-start temperature criterion and not an engine blowout limit. The Fortran transcription is not cross-executed against the Fortran build. No industrial test or tuning claims.

## Reproduce
```sh
python -m pip install -r requirements.txt
python scripts/run_studies.py
python scripts/run_flame_speed.py
python scripts/make_figures.py
python -m pytest -q
```
