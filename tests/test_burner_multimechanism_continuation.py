import io
import numpy as np
import pandas as pd
import pytest
from combustion_bench.burner_multimechanism_continuation import (
    tail_case,tail_metrics,score_ladder,TAIL_FACTORS,TAIL_OFFSETS,SLOTS,OUTLET_CASE
)
from scripts.aggregate_burner_multimechanism_continuation import validate_slot,matched_rows,LABELS,ANCHOR,read_csv

def case():
    return dict(case_id=OUTLET_CASE,z_m=np.array([0.,.001,.002]),T_K=np.array([368.,1200.,1700.]),
                observations=[dict(species=s,z_m=.001,measured_X=.01,source_locator=s) for s in ("CO","H","C2H2")])

def snap(names,values):
    return dict(species_names=list(names),grid_m=np.array([0.,.001,.002]),X=np.array([[v,v,v] for v in values]),grid_points=3)

def test_tail_preserves_source_knots():
    c=case()
    for f in TAIL_FACTORS:
        for t in (0.,*TAIL_OFFSETS) if f==3. else (0.,):
            d=tail_case(c,f,t)
            np.testing.assert_array_equal(d["z_m"][:3],c["z_m"])
            np.testing.assert_array_equal(d["T_K"][:3],c["T_K"])
            assert d["z_m"][-1]==f*c["z_m"][-1]
            assert d["T_K"][-1]==c["T_K"][-1]+t
    with pytest.raises(ValueError):tail_case(c,1.,40.)
    assert len(SLOTS)==20 and len(set(SLOTS))==20

def test_unsupported_and_original_gate_failure():
    c=case()
    states=[[snap(("CO","H"),(.01,h))]*3 for h in (.01,.011,.011)]
    s,p,pts=score_ladder(c,"RMech2",states)
    assert s["status"]=="numerical_gate_failed"
    by={r["species"]:r["status"] for r in p}
    assert by=={"CO":"pass","H":"numerical_gate_failed","C2H2":"unsupported_species"}
    source=pd.DataFrame([dict(species=r["species"],source_locator=r["source_locator"],hab_mm=r["z_m"]*1000,mole_fraction=r["measured_X"]) for r in c["observations"]])
    pp=read_csv(io.StringIO(pd.DataFrame(pts).to_csv(index=False)))
    pm=read_csv(io.StringIO(pd.DataFrame(p).to_csv(index=False)))
    validate_slot(pd.DataFrame([s]),pm,pp,source)
    pp.loc[pp.species=="CO","measured_X"]="0.02"
    with pytest.raises(ValueError,match="Source value"):validate_slot(pd.DataFrame([s]),pm,pp,source)

def test_tail_diagnostic_does_not_rehabilitate_original():
    c=case()
    states={(f,0.):[snap(("CO","H","C2H2"),(.01,.01 if f==1. else .011,.01))]*3 for f in TAIL_FACTORS}
    for t in TAIL_OFFSETS:states[(3.,t)]=[snap(("CO","H","C2H2"),(.01,.011,.01))]*3
    rows,points=tail_metrics(c,states)
    h=next(r for r in rows if r["species"]=="H")
    assert not h["original_gate"] and h["extended_stability"] and h["terminal_stability"]
    assert len(points)==24

def test_five_way_requires_every_mechanism_and_separates_case_gate():
    status=pd.DataFrame([dict(case_id=ANCHOR,mechanism=l,status="pass" if l!="GRI30" else "numerical_gate_failed") for l in LABELS])
    profile=pd.DataFrame([dict(case_id=ANCHOR,mechanism=l,species="CO",status="pass",origin_protocol="test") for l in LABELS])
    points=pd.DataFrame([dict(case_id=ANCHOR,mechanism=l,species="CO",predicted_X=.01,measured_X=.02) for l in LABELS])
    rows,coverage=matched_rows(status,profile,points)
    assert len(rows)==5 and not any(r["strict_case"] for r in rows)
    assert coverage[0]["five_way_profile"] and not coverage[0]["five_way_case"]
    profile.loc[profile.mechanism=="RMech2","status"]="unsupported_species"
    assert not matched_rows(status,profile,points)[0]
