import numpy as np
import pytest
import cantera as ct
from combustion_bench.burner_numerical_recovery import (
    SLOTS,DOMAINS,extended_case,continuation,profile_changes,solve_ladder,recover,require_original_rates,fixed_checkpoint,restore_checkpoint,initialize
)
def fixture():
    return dict(z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
                T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),burner_T_K=368.,
                pressure_Pa=101325.,mdot_kg_m2_s=.04,composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75})

def test_plan_and_extension():
    assert len(SLOTS)==len(set(SLOTS))==10
    c=fixture()
    for f in DOMAINS:
        ext=extended_case(c,f)
        np.testing.assert_array_equal(ext["z_m"][:len(c["z_m"])],c["z_m"])
        np.testing.assert_array_equal(ext["T_K"][:len(c["T_K"])],c["T_K"])
        assert ext["z_m"][-1]==f*c["z_m"][-1] and ext["T_K"][-1]==c["T_K"][-1]

def test_continuation_bisects_and_restores():
    accepted=0.;events=[];rollbacks=[]
    def advance(x):
        nonlocal accepted
        if x-accepted>.07:return "synthetic failed step"
        accepted=x;return None
    def rollback(x):
        assert x==accepted;rollbacks.append(x)
    continuation(advance,rollback,lambda **r:events.append(r))
    assert accepted==1. and rollbacks and events[-1]["to_factor"]==1.
    with pytest.raises(RuntimeError,match="exhausted"):
        continuation(lambda x:"always fails",lambda x:None,lambda **r:None,max_attempts=3)

def test_grid_and_outlet_independent_gates():
    x=np.array([.1,.2])
    a=profile_changes([[x*.96,x,x*1.001] for _ in DOMAINS])
    assert a["legacy_grid_100"]>.03 and a["grid_gate"] and a["outlet_gate"]
    b=profile_changes([[x,x,x],[x,x,x*1.10],[x,x,x]])
    assert not b["grid_gate"] and not b["outlet_gate"]
    with pytest.raises(ValueError):profile_changes([[x,x,x]])

def test_ladder_numerical_smoke():
    c=fixture();events=[]
    levels=solve_ladder(c,"gri30.yaml",lambda **r:events.append(r))
    assert len(levels)==3
    assert all(s["mass_flux_residual"]<=1e-4 and s["composition_residual"]<=1e-6 and s["fixed_temperature_residual_K"]<=1. for s in levels)
    assert [r["level"] for r in events if r["stage"]=="grid"]==[1,2,3]

def test_zero_rate_seed_smoke():
    c=fixture();events=[]
    gas,f=recover(c,"gri30.yaml",lambda **r:events.append(r))
    require_original_rates(f,gas)
    assert events[0]["stage"]=="zero_rate" and events[-1]["to_factor"]==1.


def test_explicit_fixed_grid_checkpoint_roundtrip():
    c=fixture();z,T=c["z_m"],c["T_K"]
    gas,f=initialize(c,"gri30.yaml",z,T)
    f.solve(loglevel=0,auto=False,refine_grid=False)
    checkpoint=fixed_checkpoint(f)
    # A fresh solver has no internal steady-state snapshot. Restore every
    # active burner field on exactly the original grid and verify field identity.
    other,g=initialize(c,"gri30.yaml",z,T)
    g.flame.set_values("velocity",np.full(len(g.grid),.123))
    restore_checkpoint(g,checkpoint)
    require_original_rates(g,other)
    assert set(checkpoint["fields"])=={"velocity","T",*gas.species_names}
