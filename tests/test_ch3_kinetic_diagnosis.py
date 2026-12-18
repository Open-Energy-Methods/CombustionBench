import numpy as np
import pandas as pd
import pytest
import cantera as ct
from combustion_bench.ch3_kinetic_diagnosis import (directional_rates,closure_error,window_integral,summarize_budget,central_log_sensitivity,MULTIPLIER,reaction_metadata,collect,selected_channels,fixed_perturbation,baseline_flame)
from combustion_bench.burner_numerical_recovery import fixed_checkpoint,ANCHOR
from scripts.aggregate_ch3_kinetic_diagnosis import replay_audit,compare_reported

def test_directional_accounting():
    f=np.array([[2.,4.],[-1.,2.]])
    r=np.array([[.5,1.],[.2,0.]])
    p,d,n=directional_rates(f,r,[1.,0.],[0.,2.])
    np.testing.assert_allclose(p,[[.5,1.],[-2.,4.]])
    np.testing.assert_allclose(d,[[2.,4.],[.4,0.]])
    np.testing.assert_allclose(n,[[-1.5,-3.],[-2.4,4.]])
    assert closure_error(p,d,n,np.stack([p.sum(axis=0),d.sum(axis=0),n.sum(axis=0)]))==0
    assert closure_error(p,d,n,np.ones((3,2)))>0

def test_window_integration_and_sensitivity():
    z=np.array([0.,1.,3.]);v=2*z+1
    assert np.isclose(window_integral(z,v,.5,2.),5.25)
    np.testing.assert_allclose(window_integral(z,np.stack([v,2*v]),.5,2.),[5.25,10.5])
    assert np.isclose(central_log_sensitivity(MULTIPLIER**-2,MULTIPLIER**2),2)

def test_budget_gate_and_activity():
    def state(z,scale):
        f=np.stack([z+1.,2*z+1.])*scale;r=f*.1
        p,d,n=directional_rates(f,r,[1.,0.],[0.,2.])
        return dict(z=z,forward=f,reverse=r,species_rates=np.stack([p.sum(axis=0),d.sum(axis=0),n.sum(axis=0)]),normalization_correction=np.array(0.))
    meta=[dict(reaction_index=0,reactant_CH3=1.,product_CH3=0.),dict(reaction_index=1,reactant_CH3=0.,product_CH3=2.)]
    f=state(np.array([0.,.5,1.]),1.);e=state(np.array([0.,.25,.5,.75,1.]),1.)
    b,rows=summarize_budget(f,e,meta,.2,.8)
    assert all(r["budget_gate"] for r in b)
    assert selected_channels(rows)[0]["reaction_index"]==1
    assert np.isclose(sum(r["gross_share"] for r in selected_channels(rows)),1.)
    b,_=summarize_budget(f,state(e["z"],2.),meta,.2,.8)
    assert not any(r["budget_gate"] for r in b)

def test_source_replay_rejects_mutation():
    q=pd.DataFrame([dict(source_locator="A1/B1",species="CH3",z_m=".001",measured_X=".0001",status="pass",predicted_X=".001")])
    assert replay_audit(q,q)[0]["replay_gate"]
    r=q.copy();r.loc[0,"predicted_X"]=".002";assert not replay_audit(r,q)[0]["replay_gate"]
    r=q.copy();r.loc[0,"measured_X"]=".0002"
    with pytest.raises(ValueError,match="source value"):replay_audit(r,q)

def test_report_roundtrip(tmp_path):
    rows=[dict(scope="x",reaction_index=1,gross_share=.2,duplicate="False"),dict(scope="x",reaction_index=2,gross_share=.8,duplicate="True")]
    path=tmp_path/"r.csv";pd.DataFrame(rows).to_csv(path,index=False)
    compare_reported(path,rows,["scope","reaction_index"])
    with pytest.raises(ValueError):compare_reported(path,[dict(rows[0],gross_share=.3),rows[1]],["scope","reaction_index"])

def test_real_kinetic_source_closure():
    gas=ct.Solution("gri30.yaml");gas.TPX=1100.,ct.one_atm,{"CH4":.05,"H2":.05,"O2":.15,"CH3":.001,"AR":.749}
    ids,a,b,metadata=reaction_metadata(gas)
    z=np.array([0.,.0005,.001]);state=dict(grid_m=z,T_K=np.array([800.,1100.,1400.]),X=np.stack([gas.X]*3,axis=1))
    raw=collect(gas,state,ct.one_atm,ids,a,b)
    p,d,n=directional_rates(raw["forward"],raw["reverse"],a,b)
    assert closure_error(p,d,n,raw["species_rates"])<1e-9
    budgets,rows=summarize_budget(raw,raw,metadata,0.,.001)
    assert all(x["budget_gate"] for x in budgets)
    assert len(rows)==2*len(ids)>0

def test_real_fixed_grid_smoke():
    case=dict(case_id=ANCHOR,z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
        T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),burner_T_K=368.,
        pressure_Pa=101325.,mdot_kg_m2_s=.04,composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75})
    gas,f,states=baseline_flame(case,case,"gri30.yaml",lambda **r:None)
    checkpoint=fixed_checkpoint(f);i=int(reaction_metadata(gas)[0][0])
    for index,factor in ((None,1.),(i,MULTIPLIER)):
        state=fixed_perturbation(case,"gri30.yaml",checkpoint,index,factor)
        np.testing.assert_array_equal(state["grid_m"],states[-1]["grid_m"])
        assert state["composition_residual"]<=1e-6
