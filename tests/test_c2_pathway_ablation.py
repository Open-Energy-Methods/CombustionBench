import numpy as np
import pandas as pd
import pytest
import cantera as ct
from combustion_bench.c2_pathway_ablation import (STAGES,TARGET,targets,multiplier_vector,rate_budget,profile_metrics,initial_checkpoints,ladder,GRIDS)
from combustion_bench.burner_condition_continuation import ANCHOR
from scripts.aggregate_c2_pathway_ablation import report_state

def test_registered_multiplier_and_structural_control():
    assert STAGES[0]==("baseline",1.) and STAGES[-1]==("restored",1.)
    np.testing.assert_array_equal(multiplier_vector(4,[1,3],.1),[1.,.1,1.,.1])
    np.testing.assert_array_equal(multiplier_vector(4,[],0.),np.ones(4))
    with pytest.raises(ValueError):multiplier_vector(4,[1,1],.5)
    with pytest.raises(ValueError):multiplier_vector(4,[1],.25)

def test_profile_effect_is_not_causal_coefficient():
    m=np.array([1.,2.,1.])*1e-4;b=2*m;c=3*m;o=4*m
    r=profile_metrics(m,b,c,o)
    assert np.isclose(r["peak_ratio_to_baseline"],1.5)
    assert np.isclose(r["rmech2_gap_closed"],.5)
    assert r["nrmse"]>r["baseline_nrmse"]
    assert np.isclose(profile_metrics(m,b,b,o)["rmech2_gap_closed"],0.)

def state(factor=1.):
    return dict(z=np.array([0.,.001,.002]),T=np.array([368.,1000.,1500.]),X=np.array([[.9,.8,.7],[.1,.2,.3]]),Y=np.array([[.9,.8,.7],[.1,.2,.3]]),
        density=np.ones(3),velocity=np.full(3,.1),species=np.array(["CH4","CH3"]),target_indices=np.array([1]),multipliers=multiplier_vector(3,[1],factor),
        forward=np.full((1,3),2.*factor),reverse=np.full((1,3),.25*factor),normalization_correction=np.array(0.),factor=np.array(factor),
        boundary=np.array([101325.,.1,368.]),inlet_X=np.array([1.,0.]))
def case():
    return dict(z_m=np.array([0.,.001,.002]),T_K=np.array([368.,1000.,1500.]),pressure_Pa=101325.,mdot_kg_m2_s=.1,burner_T_K=368.,composition={"CH4":1.})

def test_signed_native_budget():
    r=rate_budget(state(),(np.array([2.]),np.array([0.])),0.,.002)
    np.testing.assert_allclose(r,[.001,.008,-.007])
    np.testing.assert_array_equal(rate_budget(state(0.),(np.array([2.]),np.array([0.])),0.,.002),[0,0,0])

def test_state_rejects_non_target_changes_and_nonzero_zero_rates():
    r=state(0.);assert report_state(r,case(),[1],3,0.)==(0.,0.)
    r["multipliers"][0]=.5
    with pytest.raises(ValueError,match="vector"):report_state(r,case(),[1],3,0.)
    r=state(0.);r["forward"][0,0]=1e-6
    with pytest.raises(ValueError,match="target rates"):report_state(r,case(),[1],3,0.)
    r=state();r["velocity"][0]=.2
    with pytest.raises(ValueError,match="Mass"):report_state(r,case(),[1],3,1.)

def test_real_cantera_reversible_ladder():
    c=dict(case_id=ANCHOR,z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
        T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),burner_T_K=368.,
        pressure_Pa=101325.,mdot_kg_m2_s=.04,composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75})
    gas,cp,_=initial_checkpoints(c,c,"gri30.yaml",lambda **r:None)
    ids=targets(gas);assert ids==[157] and gas.reaction(ids[0]).reversible
    raw={}
    ladder(c,"gri30.yaml",cp[-1],ids,"extra",lambda g,s,r:raw.update({s:r}),lambda **r:None)
    assert list(raw)==[x[0] for x in STAGES]
    for s,a in STAGES:report_state(raw[s],c,ids,gas.n_reactions,a)
    assert np.max(abs(raw["zero"]["forward"]))==0.
    k=raw["baseline"]["species"].tolist().index("CH3")
    np.testing.assert_allclose(raw["baseline"]["X"][k],raw["restored"]["X"][k],rtol=.001,atol=1e-8)
