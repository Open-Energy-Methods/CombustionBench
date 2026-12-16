"""Fuel/air mixture helpers for H2-CH4 blends (mole-based, vol% H2 in fuel)."""
from __future__ import annotations
import cantera as ct
MECHANISM = "gri30.yaml"
AIR = {"O2": 0.21, "N2": 0.79}
O2_REF_DRY = 15.0
O2_IN_AIR = 20.9
def fuel_composition(h2_vol_pct: float) -> dict[str, float]:
    if not 0.0 <= h2_vol_pct <= 100.0:
        raise ValueError("h2_vol_pct must be within 0-100")
    x = h2_vol_pct / 100.0
    comp = {}
    if x > 0.0: comp["H2"] = x
    if x < 1.0: comp["CH4"] = 1.0 - x
    return comp
def make_unburnt(h2_vol_pct, phi, T_K, p_Pa, mech=MECHANISM):
    gas = ct.Solution(mech)
    gas.TP = T_K, p_Pa
    gas.set_equivalence_ratio(phi, fuel_composition(h2_vol_pct), AIR)
    return gas
def ppmvd_at_ref_o2(gas, species, o2_ref=O2_REF_DRY):
    dry = 1.0 - gas["H2O"].X[0]
    x_o2 = 100.0 * gas["O2"].X[0] / dry
    return 1e6 * gas[species].X[0] / dry * (O2_IN_AIR-o2_ref)/(O2_IN_AIR-x_o2)
def o2_dry_pct(gas):
    return 100.0 * gas["O2"].X[0] / (1.0-gas["H2O"].X[0])
