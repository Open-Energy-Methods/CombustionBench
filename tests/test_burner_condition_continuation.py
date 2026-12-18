import numpy as np
import pytest
import cantera as ct
from combustion_bench.burner_condition_continuation import (
    condition,adaptive_path,grid_with_knots,continue_target,checked,TARGETS
)
from combustion_bench.burner_numerical_recovery import require_original_rates

def fixture():
    return dict(case_id="artificial_anchor",z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
                T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),burner_T_K=368.,
                pressure_Pa=101325.,mdot_kg_m2_s=.04,composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75},
                observations=[{"species":"CO","measured_X":.1}])

def test_endpoint_identity_and_intermediate_is_not_measured():
    a=fixture();b=dict(a,case_id="artificial_target",pressure_Pa=2*101325.,
                      mdot_kg_m2_s=.05,z_m=np.array([0.,.0007,.002,.005,.009]),
                      T_K=np.array([368.,600.,1200.,1600.,1750.]),
                      composition={"CH4":.04,"H2":.06,"O2":.15,"AR":.75})
    for f,source in ((0.,a),(1.,b)):
        c=condition(a,b,f);assert "observations" not in c
        assert c["composition"]==source["composition"] and c["pressure_Pa"]==source["pressure_Pa"]
        assert c["mdot_kg_m2_s"]==source["mdot_kg_m2_s"]
        np.testing.assert_array_equal(c["z_m"],source["z_m"])
        np.testing.assert_array_equal(c["T_K"],source["T_K"])
    c=condition(a,b,.5)
    assert c["case_id"]=="numerical_condition_path" and "observations" not in c
    assert np.isclose(c["pressure_Pa"],np.sqrt(a["pressure_Pa"]*b["pressure_Pa"]))
    assert c["T_K"][0]==368. and np.all(np.diff(c["z_m"])>0)
    assert np.isclose(sum(c["composition"].values()),1.)
    assert len(TARGETS)==5 and len(set(TARGETS))==5

def test_adaptive_path_failure_is_transactional():
    logs=[]
    def trial(previous,x):
        if x-previous>.10:return None,"synthetic rejection"
        return x,None
    assert adaptive_path(0.,trial,lambda **r:logs.append(r))==1.
    assert any(r["status"]=="failed" for r in logs)
    for i,r in enumerate(logs[:-1]):
        if r["status"]=="failed":assert logs[i+1]["from_fraction"]==r["from_fraction"]
    with pytest.raises(RuntimeError,match="exhausted"):
        adaptive_path(0.,lambda state,x:(None,"fail"),lambda **r:None,max_trials=2)

def test_grid_keeps_exact_temperature_knots():
    z=np.array([0.,.002,.004])
    g=grid_with_knots(z,[0.,.001,.002+1e-14,.003,.004])
    np.testing.assert_array_equal(g,np.array([0.,.001,.002,.003,.004]))

def test_full_rate_condition_smoke():
    a=fixture()
    b=dict(a,case_id="artificial_target",pressure_Pa=1.05*a["pressure_Pa"],mdot_kg_m2_s=.041,
              z_m=a["z_m"]*.95,T_K=a["T_K"]+np.array([0.,1.,2.,3.,5.,5.,5.]))
    logs=[]
    gas,f=continue_target(a,b,"gri30.yaml",lambda **r:logs.append(r))
    require_original_rates(f,gas)
    s=checked(f,gas,b)
    assert s["mass_flux_residual"]<=1e-4 and s["composition_residual"]<=1e-6 and s["fixed_temperature_residual_K"]<=1.
    assert logs[-1]["to_fraction"]==1. and logs[-1]["status"]=="pass"
    assert np.isclose(f.P,b["pressure_Pa"]) and np.isclose(f.burner.mdot,b["mdot_kg_m2_s"])
