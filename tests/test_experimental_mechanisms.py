import pytest
import cantera as ct
from combustion_bench.experimental_mechanisms import GU_ANCHORS,select_gu,solve
from scripts.fetch_creck_transport import compare_chemistry,TRANSPORT_BLOB,TRANSPORT_BYTES

def test_anchor_selection():
    rows=[dict(source_row=i) for i in range(2,58)]
    assert tuple(r["source_row"] for r in select_gu(rows))==GU_ANCHORS
    with pytest.raises(ValueError):select_gu(rows[:-1])

def test_transport_identity():
    assert len(TRANSPORT_BLOB)==40 and TRANSPORT_BYTES==183805
    g=ct.Solution("gri30.yaml");h=ct.Solution("gri30.yaml")
    assert len(compare_chemistry(g,h))==16

def test_reject_different_chemistry():
    with pytest.raises(RuntimeError,match="identities"):compare_chemistry(ct.Solution("gri30.yaml"),ct.Solution("h2o2.yaml"))

def test_gri_smoke():
    row=dict(h2_vol_pct=0.,phi=1.,T_unburned_K=300.,pressure_Pa=101325.)
    d=solve(row,"gri30.yaml","mixture_averaged")
    assert d["grid_gate"] and d["fine_mass_flux_relative_residual"]<=1e-4
