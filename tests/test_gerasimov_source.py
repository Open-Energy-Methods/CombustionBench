import json
from pathlib import Path
from collections import Counter
import csv
from scripts.normalize_gerasimov import normalize
from combustion_bench.burner_profiles import load_dataset

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/"data/experiments/gerasimov"

def test_original_supplement_regenerates_exactly(tmp_path):
    actual=normalize(RAW/"Table_S1.xlsx",tmp_path)
    expected=json.loads((RAW/"manifest.json").read_text())
    assert actual==expected
    _,cases=load_dataset(tmp_path)
    assert len(cases)==18
    assert sum(len(c["z_m"]) for c in cases)==246
    assert sum(len(c["observations"]) for c in cases)==3475
    assert sum(o["species"]=="CO" for c in cases for o in c["observations"])==328
    assert len({o["species"] for c in cases for o in c["observations"]})==15
    with (tmp_path/"source_exceptions.csv").open(newline="") as f: exceptions=list(csv.DictReader(f))
    counts=Counter(r["disposition"] for r in exceptions)
    assert counts=={"negative_mole_fraction":17,"outside_temperature_domain":16,"formula_derived":1,"included":16}
    assert all(r["duplicate_coordinate"]=="True" for r in exceptions if r["disposition"]=="included")
    assert len({r["source_locator"] for r in exceptions})==len(exceptions)
    assert all(c["z_m"][0]==0 and c["T_K"][0]==368 for c in cases)
