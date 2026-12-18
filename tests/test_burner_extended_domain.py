import numpy as np
import pandas as pd
import pytest
from combustion_bench.burner_extended_domain import evaluate,KEYS,OUTLET_CASE
from scripts.aggregate_burner_extended_domain import audit

def synthetic():
    z=np.array([.001,.002]);m=np.array([.02,.01])
    # Original domain discrepancy 10%, stable long domain, no artificial source data scored.
    base={1.:np.array([.018,.009]),1.25:np.array([.0198,.0099]),1.5:np.array([.02,.01])}
    arr={(f,t,g):base[f].copy() if f in base else m.copy() for f,t,g in KEYS}
    return z,m,arr,base

def test_extended_pass_keeps_original_failure():
    z,m,a,b=synthetic();r=evaluate(z,m,a,b,"numerical_gate_failed")
    assert r["status"]=="extended_pass" and r["original_status"]=="numerical_gate_failed"
    assert r["original_max_outlet"]>.03 and r["extended_2_to_3L_max"]==0
    assert r["rmse_3L_X"]==0 and r["original_rmse_X"]>0

def test_replay_and_tail_sensitivity_fail_closed():
    z,m,a,b=synthetic();a[1.,0.,3]=a[1.,0.,3]*.99
    r=evaluate(z,m,a,b,"numerical_gate_failed")
    assert not r["replay_gate"] and r["status"]=="extended_gate_failed"
    z,m,a,b=synthetic();a[3.,40.,3]=m*1.1
    r=evaluate(z,m,a,b,"numerical_gate_failed")
    assert not r["terminal_gate"] and r["status"]=="extended_gate_failed"
    a.pop((3.,40.,3))
    with pytest.raises(ValueError):evaluate(z,m,a,b,"numerical_gate_failed")

def fixture():
    z,m,a,b=synthetic();source=[];baseline=[];raw=[]
    for name in ("CO","C2H2"):
        for i in range(len(z)):
            loc=f"{name}{i}"
            source.append(dict(species=name,source_locator=loc,hab_mm=str(z[i]*1000),mole_fraction=str(m[i])))
            baseline.append(dict(species=name,source_locator=loc,status="numerical_gate_failed" if name=="CO" else "unsupported_species",
                                 predicted_X=str(b[1.][i]) if name=="CO" else "",
                                 extended_125_X=str(b[1.25][i]) if name=="CO" else "",
                                 extended_150_X=str(b[1.5][i]) if name=="CO" else ""))
            for f,t,g in KEYS:
                raw.append(dict(mechanism="RMech2",case_id=OUTLET_CASE,species=name,source_locator=loc,z_m=str(z[i]),measured_X=str(m[i]),domain_factor=str(f),terminal_offset_K=str(t),grid_level=str(g),predicted_X=str(a[f,t,g][i]) if name=="CO" else ""))
    return tuple(pd.DataFrame(x) for x in (raw,source,baseline))

def test_source_cell_audit_and_unsupported():
    raw,source,base=fixture();s,r=audit(raw,source,base,"RMech2")
    assert s["status"]=="extended_pass" and s["original_case_status"]=="numerical_gate_failed"
    assert {x["species"]:x["status"] for x in r}=={"CO":"extended_pass","C2H2":"unsupported_species"}
    raw.loc[0,"measured_X"]="0.5"
    with pytest.raises(ValueError,match="Source coordinate"):audit(raw,source,base,"RMech2")

def test_duplicate_and_unsupported_prediction_rejected():
    raw,source,base=fixture();raw.iloc[0]=raw.iloc[1]
    with pytest.raises(ValueError):audit(raw,source,base,"RMech2")
    raw,source,base=fixture();i=raw.index[raw.species=="C2H2"][0];raw.loc[i,"predicted_X"]="0.01"
    with pytest.raises(ValueError,match="Unsupported"):audit(raw,source,base,"RMech2")

def test_reported_profile_csv_roundtrip():
    import io
    from scripts.aggregate_burner_extended_domain import verify_reported,read_csv
    raw,source,base=fixture();_,scores=audit(raw,source,base,"RMech2")
    reported=read_csv(io.StringIO(pd.DataFrame(scores).to_csv(index=False)))
    verify_reported(reported,scores)
    reported.loc[reported.species=="CO","rmse_3L_X"]="0.01"
    with pytest.raises(ValueError,match="Reported metric differs"):verify_reported(reported,scores)
