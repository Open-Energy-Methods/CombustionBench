import json
import numpy as np
import pytest
import cantera as ct
from combustion_bench.family_nested_attribution import *

def sig(a,b):return json.dumps(sorted([tuple(sorted(a.items())),tuple(sorted(b.items()))]),separators=(",",":"))

def test_orientation_neutral_bucket_and_signed_duplicate():
    for radical,product in (("H","H2"),("OH","H2O"),("O","OH")):
        a={"CH4":1.,radical:1.};b={"CH3":1.,product:1.}
        assert bucket(sig(a,b))==bucket(sig(b,a))=="CH4+"+radical
    assert bucket(sig({"CH4":1.},{"CH3":1.,"H":1.}))=="other_CH4_CH3"
    assert bucket(sig({"CH3":2.},{"C2H6":1.}))=="other_CH3"
    p,d=directional(np.array([2.,-1.,3.]),np.array([.5,-.2,0.]),np.array([0.,0.,2.]),np.array([1.,1.,0.]),np.array([0,0,1]),2)
    np.testing.assert_allclose(p,[1.,0.]);np.testing.assert_allclose(d,[.3,6.])

def test_quadrature_weights_exact_piecewise_linear():
    z=np.array([0.,.1,.4,1.]);w=integration_weights(z,((0.,1.),(.05,.7)))
    v=np.stack([z,2*z+1,3*z-2])
    np.testing.assert_allclose(w@v.T,np.stack([integrated(z,v,*window) for window in ((0.,1.),(.05,.7))]))

def test_family_share_linearity():
    x=np.zeros((2,N,3,2))
    for r in range(NR):
        for c in range(NC):
            i=r*NC+c;a=bool(c&1);b=bool(c&32);h=bool(r&1);oh=bool(r&4)
            x[:,i,0,0]=20+4*a-6*a*h
            x[:,i,0,1]=10+2*b-8*a*oh
            x[:,i,1,:]=1
            x[:,i,2,:]=x[:,i,0,:]-x[:,i,1,:]
    scale=np.array([30.,30.]);c,a,p,err=family_attributions(x,scale)
    pc,pa,pp,_,_=attributions(x.sum(axis=-1))
    np.testing.assert_allclose(a.sum(axis=-1),pa,atol=1e-14)
    np.testing.assert_allclose(p.sum(axis=-1),pp,atol=1e-14)
    np.testing.assert_allclose(p[0,0,0,2],[-6.,0.],atol=1e-14)
    np.testing.assert_allclose(p[0,2,0,2],[0.,-8.],atol=1e-14)
    assert err<1e-14

def test_real_cantera_family_pointwise_and_integral_replay():
    from combustion_bench.nested_radical_pools import evaluate as d14_evaluate
    from combustion_bench.common_state_ch3 import evaluate as d12_evaluate
    g=[ct.Solution("gri30.yaml"),ct.Solution("gri30.yaml")]
    n=g[0].species_names;z=np.array([0.,.001]);T=np.array([900.,1250.])
    def comp(ch4,h2):
        g[0].TPX=900.,ct.one_atm,{"CH4":ch4,"H2":h2,"O2":.15,"CH3":.001,"H":.002,"O":.001,"OH":.003,"AR":.7,"H2O":.012,"CO":.01,"CO2":.006}
        return np.tile(g[0].X[:,None],(1,len(z)))
    a,b=comp(.05,.05),comp(.04,.06);hyb=vertices(a,b,n)
    r,_,_=d14_evaluate(g,n,hyb,T,ct.one_atm)
    rosters=[family_roster(x) for x in g];rows=[r[-1] for r in rosters];keys=sorted({row["signature"] for roster in rows for row in roster})
    evals=[(0,T,a),(1,T,b),(0,T,a),(0,T,b),(1,T,a),(1,T,b)]
    p,d,_=d12_evaluate(g,rosters,keys,evals,ct.one_atm)
    windows=((0.,.001),(.0001,.0009))
    vals,total,ep=evaluate(g,n,hyb,T,ct.one_atm,z,windows,keys,rosters)
    raw=dict(integrals=vals,total=total,family_endpoints=ep)
    parent=dict(z=z,rates=r);d12=dict(production=p,destruction=d)
    out,diag=check(raw,parent,d12,windows,rows,keys)
    assert max(diag.values())<CLOSURE and len(out)==2
    raw["total"]=total.copy();raw["total"][0,0,2,0]+=max(abs(total).max(),1.)
    with pytest.raises(ValueError,match="Pointwise"):check(raw,parent,d12,windows,rows,keys)
