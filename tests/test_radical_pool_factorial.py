import numpy as np
import pytest
import cantera as ct
from combustion_bench.radical_pool_factorial import *

def test_full_factorial_exact_interaction_and_shapley():
    v=np.array([3+2*bool(m&1)+5*bool(m&2)+8*bool(m&1 and m&2)-4*bool(m&4 and m&8 and m&16) for m in range(N)],float)
    d=mobius(v);s=shapley(v)
    np.testing.assert_allclose(s,[6,9,-4/3,-4/3,-4/3])
    np.testing.assert_allclose(s,via_mobius(d))
    assert d[3]==8 and d[28]==-4 and np.count_nonzero(d)==5
    assert np.isclose(s.sum(),v[-1]-v[0])

def test_vertices_exact_disjoint_substitutions_balance():
    n=["AR","H","O","OH","CH3","CH4","O2"]
    a=np.array([.7,.01,.02,.03,.04,.1,.1])[:,None]
    b=np.array([.6,.02,.03,.04,.05,.12,.14])[:,None]
    v=vertices(a,b,n)
    np.testing.assert_allclose(v[0],a,atol=1e-15)
    np.testing.assert_allclose(v[-1],b,atol=1e-15)
    np.testing.assert_allclose(v.sum(axis=1),1.)
    np.testing.assert_allclose(v[1,1:],np.r_[b[1],a[2:,0]][:,None])
    np.testing.assert_allclose(v[16,5:],b[5:])
    with pytest.raises(ValueError):vertices(a,b*.95,n)

def test_infeasible_hybrid_rejected():
    n=["AR","H","O","OH","CH3","CH4"]
    a=np.array([.1,.8,0,0,0,.1])[:,None]
    b=np.array([.1,0,0,0,0,.9])[:,None]
    with pytest.raises(ValueError,match="Infeasible"):vertices(a,b,n)

def test_identical_endpoints_no_attribution():
    v=np.broadcast_to(np.array([2.,1.,1.])[None,None,:,None],(2,N,3,4))
    d,s,err=factorize(v)
    assert not np.any(s) and not np.any(d[:,1:]) and err==0

def test_real_cantera_endpoints_and_element_conservation():
    gases=[ct.Solution("gri30.yaml"),ct.Solution("gri30.yaml")]
    n=gases[0].species_names;T=np.array([900.,1150.,1400.])
    def comp(ch3):
        gases[0].TPX=900.,ct.one_atm,{"CH4":.05,"H2":.05,"O2":.15,"CH3":ch3,"H":.002,"O":.001,"OH":.003,"AR":.744-ch3}
        return np.tile(gases[0].X[:,None],(1,len(T)))
    a,b=comp(.001),comp(.002)
    v=vertices(a,b,n);r,e,g=evaluate(gases,n,v,T,ct.one_atm)
    ref=np.zeros((6,3,len(T)))
    ref[2:]=np.stack([r[0,0,:,3,:],r[0,-1,:,3,:],r[1,0,:,3,:],r[1,-1,:,3,:]])
    err=check_rates(r,{"z":T,"intrinsic":ref},e,g)
    assert max(err.values())<CLOSURE
    np.testing.assert_allclose(r[0],r[1])
    d,s,err=factorize(integrated(np.array([0.,.0005,.001]),r,0.,.001))
    assert np.max(abs(s[:,3]))>0 and err<CLOSURE
    ref[2,0,0]+=max(abs(ref).max(),1.)
    with pytest.raises(ValueError,match="endpoint"):check_rates(r,{"z":T,"intrinsic":ref},e,g)


def test_distinct_chemistry_endpoint_order():
    # A(B) differs from B(A); guards NumPy advanced-index axis reordering.
    r=np.zeros((2,N,3,4,3))
    for model in range(2):
        for mask in range(N):
            r[model,mask,0]=1+model*100+mask
            r[model,mask,1]=.5
            r[model,mask,2]=r[model,mask,0]-r[model,mask,1]
    ref=np.zeros((6,3,3))
    ref[2:]=np.stack([r[0,0,:,3,:],r[0,-1,:,3,:],r[1,0,:,3,:],r[1,-1,:,3,:]])
    zeros=np.zeros((2,N,3))
    assert check_rates(r,{"z":np.arange(3),"intrinsic":ref},zeros,zeros)["endpoint_replay"]==0
    ref[[3,4]]=ref[[4,3]]
    with pytest.raises(ValueError,match="endpoint"):check_rates(r,{"z":np.arange(3),"intrinsic":ref},zeros,zeros)
