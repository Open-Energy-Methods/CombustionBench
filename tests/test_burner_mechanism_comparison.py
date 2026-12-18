"""Source and artificial numerical checks; no invented experimental observations."""
from pathlib import Path
import numpy as np
import cantera as ct
from scripts.prepare_gerasimov_mechanisms import inspect_source,COUNTS,OBSERVED
from combustion_bench.burner_mechanism_comparison import PILOT_CASES,LABELS,seed_profiles,solve_nominal
ROOT=Path(__file__).resolve().parents[1]
def test_exact_reduced_source():
    for label in COUNTS:
        spec,n,table,unused=inspect_source(ROOT/"data/mechanisms/gerasimov2023",label)
        assert (len(spec),n)==COUNTS[label]
        raw=(ROOT/"data/mechanisms/gerasimov2023/tran.dat").read_bytes()
        assert all(line in raw for line in table.splitlines(keepends=True))
        assert len(table.splitlines())==len(spec)
        assert OBSERVED-set(spec)==(set() if label=="RMech1" else {"C2H2","C2H4","C2H6"})
def test_pilot_balanced():
    assert len(PILOT_CASES)==6 and len(set(PILOT_CASES))==6 and len(LABELS)==5
    assert all(sum(f"P{p}_" in x for x in PILOT_CASES)==2 for p in (1,3,5))
    assert all(sum(f"H{h}_" in x for x in PILOT_CASES)==2 for h in (25,50,75))
    assert sum(x.endswith("08") for x in PILOT_CASES)==3
def fixture():
    return dict(z_m=np.array([0.,.0005,.001,.002,.003,.006,.010]),
                T_K=np.array([368.,550.,850.,1350.,1650.,1700.,1700.]),burner_T_K=368.,
                pressure_Pa=101325.,mdot_kg_m2_s=.04,composition={"CH4":.05,"H2":.05,"O2":.15,"AR":.75})
def test_seed_conserves_elements_and_mass_flux():
    c=fixture();g=ct.Solution("gri30.yaml")
    Y,u=seed_profiles(c,g,c["z_m"],c["T_K"])
    assert np.allclose(Y.sum(axis=0),1.) and np.min(Y)>=0
    e=np.array([[g.n_atoms(s,k)*g.atomic_weight(k)/g.molecular_weights[i] for i,s in enumerate(g.species_names)] for k in g.element_names])
    assert np.allclose(e@Y,(e@Y[:,0])[:,None],atol=1e-10)
    for j,T in enumerate(c["T_K"]):
        g.TPY=T,c["pressure_Pa"],Y[:,j]
        assert np.isclose(g.density*u[j],c["mdot_kg_m2_s"])
def test_nominal_numerical_smoke():
    c=fixture()
    coarse,fine,info=solve_nominal(c,"gri30.yaml")
    assert fine["mass_flux_residual"]<=1e-4 and fine["composition_residual"]<=1e-6
    assert fine["fixed_temperature_residual_K"]<=1.
    assert info["strategy"] in ("temperature_aligned","temperature_aligned_rate_continuation")
