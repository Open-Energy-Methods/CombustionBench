from pathlib import Path
import pytest
from combustion_bench.hydrogen_experiment import read_observations,solve_transport,paired_shift,MODES,SCENARIOS

ROOT=Path(__file__).resolve().parents[1]

def test_source_rows():
    d=read_observations(ROOT/"data/benchmarks/dirrenberger_secondary.csv")
    assert len(d)==9 and sum(r["measured_speed_cm_s"] for r in d)==pytest.approx(542.9)
    assert next(r for r in d if r["h2_vol_pct"]==67 and r["phi"]==1)["measured_speed_m_s"]==pytest.approx(.89)

def test_source_rejects_missing(tmp_path):
    p=tmp_path/"source.csv";p.write_text("experiment_id,h2_vol_pct,phi,measured_speed_cm_s\na,30,1,47.5\n")
    with pytest.raises(ValueError):read_observations(p)

def test_scenario_identity():
    assert SCENARIOS["nominal"]==(298.,101325.)
    assert SCENARIOS["pressure_1bar"]==(298.,100000.)
    assert SCENARIOS["temperature_300K"]==(300.,101325.)

def test_paired_shift():
    assert paired_shift(.5,.6)==pytest.approx(.2)
    with pytest.raises(ValueError):paired_shift(0.,.5)

def test_invalid_mode():
    with pytest.raises(ValueError):solve_transport({},"unknown")

@pytest.mark.parametrize("mode",tuple(MODES))
def test_transport_smoke(mode):
    z=solve_transport(dict(h2_vol_pct=50.,phi=1.),mode)
    assert z["grid_gate"] and z["fine_mass_flux_relative_residual"]<1e-4
    assert z["transport_model"]==MODES[mode][0] and z["soret_enabled"]==MODES[mode][1]
    assert z["fine_speed_m_s"]>0
