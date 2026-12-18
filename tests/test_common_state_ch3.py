import numpy as np
import pytest
import cantera as ct
from combustion_bench.common_state_ch3 import (decomposition,normalized,project,embed,aligned,family_roster,evaluate,diagnostic_rows,EVALS)

def test_symmetric_decomposition_and_projection_residual():
    v=np.array([9.,15.,8.,12.,11.,14.])
    d=decomposition(v)
    assert d["native_gap"]==6.
    assert d["chemistry"]==2.5 and d["state"]==3.5
    assert d["donor_projection"]==1. and d["reduced_projection"]==1.
    assert d["projection"]==0. and d["residual"]==0.
    # Label exchange reverses all three signed contributions.
    e=decomposition(v[[1,0,5,4,3,2]])
    for k in ("native_gap","chemistry","state","projection"):assert e[k]==-d[k]

def test_projection_and_invalid_normalization():
    x=np.array([[.3,.5],[.4,.4],[.3,.1]])
    p,o=project(x,["CH3","AR","C2H6"],["AR","CH3"])
    np.testing.assert_allclose(o,[.3,.1])
    y=embed(p,["AR","CH3"],["CH3","AR","C2H6"])
    np.testing.assert_allclose(y.sum(axis=0),1.)
    np.testing.assert_array_equal(y[-1],0.)
    with pytest.raises(ValueError):normalized(x*.9)

def test_integrated_identity_and_closure_guard():
    z=np.array([0.,.5,1.]);p=np.stack([np.full((2,3),v) for v in [9.,15.,8.,12.,11.,14.]])
    d=np.ones_like(p);intrinsic=np.stack([p.sum(axis=1),d.sum(axis=1),(p-d).sum(axis=1)],axis=1)
    v,dec,scale,err,closure=diagnostic_rows(z,p,d,intrinsic,["a","b"],.1,.9)
    assert np.isclose(dec["native_gap"][2].sum(),9.6)
    assert err==0. and closure<1e-14
    bad=intrinsic.copy();bad[0,2,0]+=1.
    with pytest.raises(ValueError,match="closure"):diagnostic_rows(z,p,d,bad,["a","b"],.1,.9)

def test_real_cantera_equal_mechanism_equal_state_zero_gap():
    # Identical mechanisms on two slightly different compositions: the
    # chemistry term must vanish, while state effects may be nonzero.
    a,b=ct.Solution("gri30.yaml"),ct.Solution("gri30.yaml")
    z=np.array([0.,.0005,.001]);T=np.array([900.,1150.,1400.])
    case=dict(z_m=z,T_K=T)
    def state(g,comp):
        g.TPX=900.,ct.one_atm,comp
        return dict(z=z,T=T,X=np.stack([g.X]*3,axis=1),species=np.array(g.species_names))
    A=state(a,{"CH4":.05,"H2":.05,"O2":.15,"CH3":.001,"AR":.749})
    B=state(b,{"CH4":.05,"H2":.05,"O2":.15,"CH3":.002,"AR":.748})
    zz,common,om,corr,nt,tt,inputs=aligned(A,B,case)
    rosters=[family_roster(a),family_roster(b)]
    keys=sorted({x["signature"] for r in rosters for x in r[-1]})
    p,d,s=evaluate([a,b],rosters,keys,inputs,ct.one_atm)
    _,dec,scale,err,closure=diagnostic_rows(zz,p,d,s,keys,0.,.001)
    assert max(abs(dec["chemistry"]).ravel())/scale<1e-12
    assert max(abs(dec["projection"]).ravel())/scale<1e-12
    assert err<1e-9 and closure<1e-9
    assert np.max(abs(dec["state"]))>0.
