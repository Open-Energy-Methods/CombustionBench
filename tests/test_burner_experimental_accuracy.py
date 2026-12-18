import numpy as np
import pandas as pd
import pytest
from scripts.assess_burner_experimental_accuracy import profile_score,cohorts,condition_contrasts,LABELS,CASES

def test_profile_score_signed_bias_and_peak_normalization():
    r=profile_score([0,.001],[.1,.2],[.15,.15],.2)
    assert np.isclose(r["rmse_X"],.05)
    assert np.isclose(r["peak_normalized_rmse"],.25)
    assert np.isclose(r["bias_X"],0.)
    assert r["fraction_within_reported_accuracy_band"]==0.
    with pytest.raises(ValueError):profile_score([0,.001],[0.,0.],[.01,.01],.2)

def test_strict_excludes_case_rejection_and_unsupported():
    status=pd.DataFrame([dict(case_id=c,mechanism=m,status="numerical_gate_failed" if c==CASES[1] and m==LABELS[0] else "pass") for c in CASES for m in LABELS])
    profiles=pd.DataFrame([dict(case_id=c,mechanism=m,species=s,status="unsupported_species" if s=="C2H2" and m=="RMech2" else "pass") for c in CASES for m in LABELS for s in ("CO","C2H2")])
    strict,excluded=cohorts(status,profiles)
    assert len(strict)==5 and (CASES[1],"CO") not in strict
    assert not any(s=="C2H2" for _,s in strict)
    assert any(x["reason"]=="case_gate" for x in excluded)

def test_nominal_design_contrast_does_not_confound_pressure_and_blend():
    rows=pd.DataFrame([dict(case_id=c,mechanism="GRI30",species="CO",pressure_atm=p,nominal_h2_pct=h,nominal_phi=phi,peak_normalized_rmse=e) for c,p,h,phi,e in [("a",1,25,.8,.1),("b",3,50,.8,.2),("c",3,50,1.2,.3)]])
    design,contrasts=condition_contrasts(rows)
    assert len(design)==3 and len(contrasts)==1 and set(contrasts.nominal_factor)=={"nominal_phi"}
    assert np.isclose(contrasts.iloc[0].delta_b_minus_a,.1)
