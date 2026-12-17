import numpy as np
import pytest
from combustion_bench.burner_profiles import validate_profile,shifted_temperature,score_profile,at_points,solve,load_dataset

def test_profile_anchor():
    validate_profile([0,.001,.005],[368,1100,1500],368)
    with pytest.raises(ValueError):validate_profile([.001,.002,.003],[368,1100,1500],368)
    with pytest.raises(ValueError):validate_profile([0,.001,.001],[368,1100,1500],368)

def test_temperature_offsets():
    z=np.array([0.,.001,.003]);T=np.array([368.,1000.,1500.])
    np.testing.assert_array_equal(shifted_temperature(z,T,40.),[368,1040,1540])
    np.testing.assert_array_equal(shifted_temperature(z,T,-40.),[368,960,1460])
    with pytest.raises(ValueError):shifted_temperature(z,T,20.)

def test_metrics_without_mape():
    d=score_profile([0,.001,.002],[0,.01,.005],[0,.009,.006],[0,.009,.006])
    assert d["grid_gate"] and d["peak_normalized_rmse"]==pytest.approx(np.sqrt(2/3)*.1)
    assert d["measured_peak_hab_mm"]==1.
    assert score_profile([0,.001],[0,0],[0,0],[0,0])["peak_normalized_rmse"] is None

def test_interpolation_no_extrapolation():
    s=dict(grid_m=np.array([0.,.002]),X=np.array([[0.,.02]]),species_names=["CO"])
    assert at_points(s,"CO",[.001])[0]==pytest.approx(.01)
    with pytest.raises(ValueError):at_points(s,"CO",[.003])
    with pytest.raises(ValueError):at_points(s,"NO",[.001])

def test_missing_measurements_fail(tmp_path):
    with pytest.raises(FileNotFoundError):load_dataset(tmp_path)
    (tmp_path/"manifest.json").write_text('{"source_kind":"synthetic"}')
    with pytest.raises(ValueError,match="Original measured"):load_dataset(tmp_path)

def test_numerical_smoke_not_experimental():
    # Deliberately artificial profile. No experimental values or scores.
    case=dict(z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
              T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),
              burner_T_K=368.,pressure_Pa=101325.,mdot_kg_m2_s=.04,
              composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75})
    coarse,fine=solve(case)
    assert fine["mass_flux_residual"]<=1e-4 and fine["fixed_temperature_residual_K"]<=1.
    assert fine["grid_points"]>=coarse["grid_points"]
    co=at_points(fine,"CO",[.001,.002,.003])
    assert np.isfinite(co).all() and np.max(co)>0
