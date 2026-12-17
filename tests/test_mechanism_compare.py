import numpy as np
import pytest
from combustion_bench.mechanism_compare import preflight,primary_for,safe_ratio,run_matched,MEASURES
from combustion_bench.quench import primary_state,study_case

def test_preflight_gri():
    d=preflight("gri30.yaml")
    assert d["n_species"]==53 and d["n_reactions"]==325

def test_preflight_missing_species():
    with pytest.raises(ValueError,match="Missing required species"):preflight("h2o2.yaml")

def test_ratio_floor():
    assert safe_ratio(2.,1.)==2.
    assert np.isnan(safe_ratio(1.,1e-13))
    with pytest.raises(ValueError):safe_ratio(float("nan"),1.)

@pytest.fixture(scope="module")
def result():return primary_for("gri30.yaml",30.,.55,5.)

def test_primary_closure(result):
    _,d=result
    assert d["actual_psr_ms"]==pytest.approx(2.,rel=1e-5)
    for k in d:
        if k.endswith("_residual"):assert abs(d[k])<=1e-5

def test_gri_state_reproduction(result):
    g,_=result;ref=primary_state(30.,.55,5.)
    assert g.T==pytest.approx(ref.T,abs=.001)
    np.testing.assert_allclose(g.Y,ref.Y,rtol=1e-4,atol=1e-9)

def test_gri_quench_reproduction(result):
    g,_=result
    ref=primary_state(30.,.55,5.)
    a=run_matched(g,.5,1e5);b=study_case(ref,.5,1e5,n_per_interval=320)
    for x,y in zip(a,b):
        for k in MEASURES:assert x[k]==pytest.approx(y[k],abs=.001 if k=="exit_T_K" else 1e-9,rel=1e-3)

def test_invalid_primary():
    with pytest.raises(ValueError):primary_for("gri30.yaml",0.,.55,0.)
