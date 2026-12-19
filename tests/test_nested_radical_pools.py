import numpy as np
import pytest
import cantera as ct
from combustion_bench.nested_radical_pools import *

def test_nested_contrast_and_exact_reconstruction():
    x=np.zeros((2,N,3))
    # Toy source: child 0 main +4, child 1 main -2,
    # H*child0 -6, H*child0*child1 +2, OH*child1 +8.
    # Within each context the +2 is shared evenly, then outer weights
    # distribute child shares across radical orderings.
    for r in range(NR):
        for c in range(NC):
            a=bool(c&1);b=bool(c&2);h=bool(r&1);oh=bool(r&4)
            v=4*a-2*b-6*h*a+2*h*a*b+8*oh*b
            x[:,r*NC+c,0]=20+v
            x[:,r*NC+c,1]=10
            x[:,r*NC+c,2]=10+v
    cond,allocation,pair,phi,err=attributions(x)
    np.testing.assert_allclose(pair[0,0,:,2],[-5,1,0,0,0,0],atol=1e-14)
    np.testing.assert_allclose(pair[0,2,:,2],[0,8,0,0,0,0],atol=1e-14)
    np.testing.assert_allclose(allocation[0,:,2],[1.5,2.5,0,0,0,0],atol=1e-14)
    np.testing.assert_allclose(allocation.sum(axis=1),phi[:,-1],atol=1e-14)
    assert err<1e-14

def test_parent_subcube_matches_original_vertices_and_groups():
    names=["AR","H","O","OH","CH3","CH4","H2","O2","H2O","CO","CO2","CH2O"]
    a=np.array([.78,.005,.005,.005,.005,.04,.04,.04,.03,.02,.02,.01])[:,None]
    b=np.array([.76,.01,.01,.01,.01,.03,.03,.03,.05,.03,.02,.01])[:,None]
    a/=a.sum(axis=0);b/=b.sum(axis=0)
    v=vertices(a,b,names)
    np.testing.assert_allclose(v[list(PARENT_MASKS)],parent_vertices(a,b,names),atol=1e-12)
    np.testing.assert_allclose(v.sum(axis=1),1.,atol=1e-12)
    np.testing.assert_allclose(v[1,names.index("CH4")],b[names.index("CH4")])
    np.testing.assert_allclose(v[NC,names.index("H")],b[names.index("H")])
    np.testing.assert_allclose(v[1,names.index("OH")],a[names.index("OH")])
    assert groups(names)[-2]==("CO","CO2") and groups(names)[-1]==("CH2O",)
    with pytest.raises(ValueError):vertices(a,b*.8,names)

def test_parent_rate_check_detects_permuted_vertices():
    r=np.zeros((2,N,3,2));r[:,:,0]=np.arange(N)[None,:,None]+1;r[:,:,1]=.5;r[:,:,2]=r[:,:,0]-.5
    old={"rates":np.zeros((2,32,3,4,2))}
    old["rates"][:,:,:,3,:]=r[:,list(PARENT_MASKS)]
    z=np.arange(2);zeros=np.zeros((2,N))
    assert check_rates(r,old,zeros,zeros,z)["parent_replay"]==0
    old["rates"][:,[3,4]]=old["rates"][:,[4,3]]
    with pytest.raises(ValueError,match="boundary"):check_rates(r,old,zeros,zeros,z)

def test_real_cantera_nested_parent_replay():
    gases=[ct.Solution("gri30.yaml"),ct.Solution("gri30.yaml")]
    n=gases[0].species_names;T=np.array([900.,1250.])
    def comp(ch4,h2):
        gases[0].TPX=900.,ct.one_atm,{"CH4":ch4,"H2":h2,"O2":.15,"CH3":.001,"H":.002,"O":.001,"OH":.003,"AR":.7,"H2O":.012,"CO":.01,"CO2":.006}
        return np.tile(gases[0].X[:,None],(1,len(T)))
    a,b=comp(.05,.05),comp(.04,.06)
    r,e,g=evaluate(gases,n,vertices(a,b,n),T,ct.one_atm)
    from combustion_bench.radical_pool_factorial import evaluate as old_eval
    old,_,_=old_eval(gases,n,parent_vertices(a,b,n),T,ct.one_atm)
    diag=check_rates(r,{"rates":old},e,g,T)
    assert max(diag.values())<CLOSURE
    q=integrated(np.array([0.,.001]),r,0.,.001)
    cond,alloc,pair,phi,err=attributions(q)
    assert np.max(abs(alloc))>0 and err<CLOSURE
