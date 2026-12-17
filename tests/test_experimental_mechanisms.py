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


def test_transport_duplicate_policies():
    from combustion_bench.transport_audit import select_transport
    raw="A 1 100 3 0 0 1 ! first\nA 1 100.0 3 0 0 1 ! identical\nB 0 200 4 0 0 0\nA 1 120 3.2 0 0 1 ! conflict\n"
    a,aa,sa=select_transport(raw,["A","B"],"first")
    b,bb,sb=select_transport(raw,["A","B"],"last")
    assert a.splitlines()[0].endswith("! first") and b.splitlines()[0].endswith("! conflict")
    assert sa["required_with_duplicates"]==sa["required_with_conflicts"]==1
    assert [r["source_line"] for r in aa if r["selected"]]==[1,3]
    assert [r["source_line"] for r in bb if r["selected"]]==[4,3]
    assert len(a.splitlines())==len(b.splitlines())==2

def test_transport_equivalent_numeric_duplicates():
    from combustion_bench.transport_audit import select_transport
    _,_,s=select_transport("A 1 1D2 3.0 0 0 1\nA 1 100 3 0 0 1\n",["A"],"first")
    assert s["required_with_duplicates"]==1 and s["required_with_conflicts"]==0

@pytest.mark.parametrize("raw,species,policy",[
    ("A 1 100 3 0 0 1",["B"],"first"),
    ("A 1 100 3 0 0 1",["A"],"implicit"),
    ("A 1 NaN 3 0 0 1",["A"],"first"),
    ("A 1 100 3 0 0",["A"],"first"),
])
def test_transport_reject_bad_inputs(raw,species,policy):
    from combustion_bench.transport_audit import select_transport
    with pytest.raises(ValueError):select_transport(raw,species,policy)


def test_source_comment_encoding():
    from combustion_bench.transport_audit import select_transport
    raw=b"A 1 100 3 0 0 1 ! comment \xe8\n"
    selected,_,_=select_transport(raw.decode("latin-1"),["A"],"first")
    assert selected.encode("latin-1")==raw
