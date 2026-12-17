import numpy as np
import pytest
import csv,json,hashlib
from pathlib import Path
from combustion_bench.burner_profiles import (
    validate_profile,shifted_temperature,score_profile,at_points,solve,load_dataset,
    published_case_rows,CASE_COLUMNS,TEMP_COLUMNS,OBS_COLUMNS,outlet_extension_case,
    relative_profile_change,accuracy_diagnostics,
)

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

def test_published_catalog_matches_table1():
    catalog=Path(__file__).resolve().parents[1]/"data/benchmarks/gerasimov_table1_cases.csv"
    with catalog.open(newline="") as stream:
        read=list(csv.DictReader(stream))
    actual=list(published_case_rows())
    assert len(read)==len(actual)==18
    for row,expected in zip(read,actual,strict=True):
        assert row["case_id"]==expected["case_id"]
        assert row["source_locator"]==expected["source_locator"]
        for key in CASE_COLUMNS[1:-1]:
            assert float(row[key])==pytest.approx(expected[key],abs=1e-12)

def fixture_bundle(root):
    # Artificial fixture solely for input-contract tests. Never used to score a model.
    def write(name,columns,rows):
        with (root/name).open("w",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=columns);writer.writeheader();writer.writerows(rows)
    cases=list(published_case_rows())
    write("cases.csv",CASE_COLUMNS,cases)
    write("temperature.csv",TEMP_COLUMNS,[
        dict(case_id=c["case_id"],hab_mm=z,T_K=T,source_locator="TEST ONLY")
        for c in cases for z,T in ((0,368),(.5,1000),(2,1500))])
    write("species.csv",OBS_COLUMNS,[
        dict(case_id=c["case_id"],hab_mm=z,species="CO",mole_fraction=x,source_locator=f"TEST ONLY {z}")
        for c in cases for z,x in ((.5,.01),(1,.02),(2,.01))])
    (root/"test-raw.txt").write_text("ARTIFICIAL UNIT TEST SOURCE")
    digest=lambda name:hashlib.sha256((root/name).read_bytes()).hexdigest()
    manifest=dict(source_kind="measured",doi="10.3390/en16227489",table="S1",
        species_basis="wet_mole_fraction",coordinate_basis="height_above_burner_mm",
        raw_file="test-raw.txt",raw_sha256=digest("test-raw.txt"),normalization_notes="ARTIFICIAL TEST FIXTURE ONLY",
        normalized_sha256={k:digest(k) for k in ("cases.csv","temperature.csv","species.csv")})
    (root/"manifest.json").write_text(json.dumps(manifest))
    return manifest

def test_full_catalog_validation_and_tamper_detection(tmp_path):
    manifest=fixture_bundle(tmp_path)
    _,cases=load_dataset(tmp_path)
    assert len(cases)==18 and all(len(c["observations"])==3 for c in cases)
    assert cases[0]["mdot_kg_m2_s"]==pytest.approx(.4285)
    assert cases[-1]["pressure_Pa"]==5*101325.
    assert cases[0]["composition_sum"]==pytest.approx(1.001)
    path=tmp_path/"cases.csv";path.write_text(path.read_text().replace("0.04285","0.04286",1))
    with pytest.raises(ValueError,match="SHA256 mismatch"):load_dataset(tmp_path)
    manifest["normalized_sha256"]["cases.csv"]=hashlib.sha256(path.read_bytes()).hexdigest()
    (tmp_path/"manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match="published Table 1"):load_dataset(tmp_path)

def test_distinct_raw_source_required(tmp_path):
    manifest=fixture_bundle(tmp_path)
    manifest["raw_file"]="cases.csv"
    manifest["raw_sha256"]=manifest["normalized_sha256"]["cases.csv"]
    (tmp_path/"manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match="distinct"):load_dataset(tmp_path)

def test_outlet_challenge_preserves_measured_domain():
    c=dict(z_m=np.array([0.,.001,.005]),T_K=np.array([368.,1000.,1500.]),burner_T_K=368.)
    e=outlet_extension_case(c)
    np.testing.assert_array_equal(e["z_m"][:-1],c["z_m"])
    np.testing.assert_array_equal(e["T_K"][:-1],c["T_K"])
    assert e["z_m"][-1]==pytest.approx(.00625) and e["T_K"][-1]==1500.
    assert len(c["z_m"])==3
    assert relative_profile_change([0,.01],[0,.0101])==pytest.approx(.0001/.0101)
    assert relative_profile_change([0,0],[0,0])==0.
    with pytest.raises(ValueError):relative_profile_change([0],[0,1])

def test_reported_accuracy_is_descriptive():
    d=accuracy_diagnostics("CO",[.01,.02],[.01,.0241])
    assert d["reported_accuracy_band_X"]==pytest.approx(.004)
    assert d["fraction_within_reported_accuracy_band"]==.5
    assert accuracy_diagnostics("OH",[.001,.002],[.001,.002])["reported_accuracy_band_X"]==pytest.approx(.001)
    assert accuracy_diagnostics("CO",[0,0],[0,0])["fraction_within_reported_accuracy_band"] is None
    assert accuracy_diagnostics("NO",[0,.01],[0,.01])["fraction_within_reported_accuracy_band"] is None

def test_outlet_and_transport_smoke_not_experimental():
    case=dict(z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
              T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),
              burner_T_K=368.,pressure_Pa=101325.,mdot_kg_m2_s=.04,
              composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75})
    for mode,offset in (("mixture_averaged",-40.),("mixture_averaged",40.),("multicomponent_soret",0.)):
        coarse,fine=solve(case,mode,offset)
        ec,ef=solve(outlet_extension_case(case),mode,offset)
        assert np.isclose(ef["grid_m"][-1],.0125)
        z=case["z_m"]
        co=at_points(fine,"CO",z);ext=at_points(ef,"CO",z)
        assert np.isfinite(relative_profile_change(co,ext))
        assert np.max(co)>0
        # Boundary challenge is a diagnostic; don't assert invented profile matches observations.
        assert ef["fixed_temperature_residual_K"]<=1.

def test_campaign_gate_distinguishes_outlet_from_experimental_error(monkeypatch):
    from scripts import run_burner_profiles as runner
    case=dict(case_id="TEST",z_m=np.array([0.,.001,.002]),T_K=np.array([368.,1000.,1500.]),
              burner_T_K=368.,observations=[dict(z_m=.001,species="CO",measured_X=.01,source_locator="TEST ONLY"),
                       dict(z_m=.001,species="UNSUPPORTED",measured_X=.001,source_locator="TEST ONLY")])
    def fake_solver(c,mode,offset):
        peak=.02 if c["z_m"][-1]>.002 else .01
        s=dict(grid_m=np.array(c["z_m"]),X=np.array([[0.,peak,0.]+([0.] if len(c["z_m"])==4 else [])]),
               species_names=["CO"],grid_points=len(c["z_m"]),mass_flux_residual=0.,
               composition_residual=0.,fixed_temperature_residual_K=0.)
        return s,s
    monkeypatch.setattr(runner,"solve",fake_solver)
    status,scores,points=runner.evaluate(case,"mixture_averaged",0.)
    co=next(r for r in scores if r["species"]=="CO")
    assert co["grid_gate"] and co["extended_grid_gate"] and not co["outlet_gate"]
    assert co["rmse_X"]==0 and co["fraction_within_reported_accuracy_band"]==1.
    assert status["status"]=="numerical_gate_failed"
    assert any(r["status"]=="unsupported_species" for r in points)
