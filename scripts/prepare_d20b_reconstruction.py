"""Generate two ephemeral exact-block templates; strictly convert and probe."""
import argparse,csv,json,subprocess,sys,warnings
from pathlib import Path
import numpy as np
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.reduced_reconstruction import *
from scripts.prepare_gerasimov_mechanisms import main as native_prepare,probe

def same_reaction(a,b):
    # Cantera input data preserves rate classes, PLOG/Troe coefficients,
    # efficiencies, duplicate and reversibility flags.
    if dict(a.input_data)!=dict(b.input_data):
        raise ValueError(f"Converted reaction differs: {a.equation} vs {b.equation}")

def verify_inputs(reg,source,registry):
    rs,r,ds,d,common,groups=registered(reg,source)
    if sha(ROOT/"data/benchmarks/d19_methyl_pair_removal_identity.json")!=reg["d19_registry_sha256"]:raise ValueError("D19 registry changed")
    for n,k in (("summary.json","d20a_summary_sha256"),("d20a_structural_screen.zip","d20a_archive_sha256")):
        if sha(ROOT/"results/evidence-v0.4d20a"/n)!=reg[k]:raise ValueError("D20a evidence changed")
    return rs,r,ds,d,common,groups

def run(source,registry,out):
    reg=json.loads(registry.read_text());rs,r,ds,d,common,groups=verify_inputs(reg,source,registry)
    out.mkdir(parents=True,exist_ok=False)
    native={}
    for m in ("RMech1","RMech2"):
        native_prepare(m,source,out/m)
        native[m]=ct.Solution(str(out/m/(m+".yaml")))
    m=dict(protocol=PROTOCOL,registry_sha256=sha(registry),cantera=ct.__version__,groups=groups,common_pairs=reg["common_pairs"],changed_shared_source_blocks=reg["changed_shared_source_blocks"],templates={},native={k:json.loads((out/k/"manifest.json").read_text()) for k in native})
    # Both phases use full original donor species and complete original thermo
    # and transport, donor order. Only selected reaction blocks differ.
    comp={"CH4":.049,"H2":.049,"O2":.152,"AR":.75}
    probes=[]
    phases={}
    for branch in BRANCHES:
        ck=out/(branch+".inp");ck.write_text(build_chemkin(source,branch))
        dest=out/(branch+".yaml")
        cmd=[sys.executable,"-m","cantera.ck2yaml",f"--input={ck}",f"--thermo={source/'therm.dat'}",f"--transport={source/'tran.dat'}",f"--output={dest}"]
        result=subprocess.run(cmd,capture_output=True,text=True,timeout=180)
        (out/(branch+".log")).write_text(result.stdout+"\n"+result.stderr)
        if result.returncode:raise RuntimeError("Strict conversion failed "+branch)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            gas=ct.Solution(str(dest))
            if gas.species_names!=ds or gas.n_reactions!=70:raise ValueError("Template roster mismatch")
            for i in range(70):
                donor=not (branch=="reduced_common" and i in common)
                same_reaction(gas.reaction(i),native["RMech1" if donor else "RMech2"].reaction(i if donor else common[i]))
            # Every thermochemistry and transport record is inherited from the donor.
            for s in ds:
                a,b=gas.species(s),native["RMech1"].species(s)
                np.testing.assert_array_equal(a.thermo.coeffs,b.thermo.coeffs)
                if dict(a.transport.input_data)!=dict(b.transport.input_data):raise ValueError("Transport record drift")
            balance,states=probe(gas)
            charges=np.asarray(gas.charges)
            charge=float(np.max(abs(charges@(gas.product_stoich_coeffs-gas.reactant_stoich_coeffs))))
            if charge>1e-10:raise ValueError("Charge residual")
        if caught:raise ValueError("Conversion warnings: "+str([str(w.message) for w in caught]))
        phases[branch]=gas
        m["templates"][branch]=dict(ck_sha256=sha(ck),yaml_sha256=sha(dest),species=ds,reaction_count=70,element_residual=balance,charge_residual=charge,probe_states=states)
    # Fixed common composition probe: each source shared law is preserved,
    # report both forward/reverse constants and actual direction of discrepancy.
    for p in (1,3,5):
        for t in (368.,800.,1500.,2200.):
            for gas in (*phases.values(),*native.values()):gas.TPX=t,p*ct.one_atm,comp
            for i,j in common.items():
                a,b=phases["reduced_common"],phases["donor_common"]
                for field in ("forward_rate_constants","reverse_rate_constants"):
                    k2=float(getattr(a,field)[i]);k1=float(getattr(b,field)[i])
                    np.testing.assert_allclose(k2,getattr(native["RMech2"],field)[j],rtol=1e-12,atol=1e-300)
                    np.testing.assert_allclose(k1,getattr(native["RMech1"],field)[i],rtol=1e-12,atol=1e-300)
                    probes.append(dict(pressure_atm=p,T_K=t,donor_index=i,reduced_index=j,equation=d[i]["equation"],quantity=field,rmech2=k2,rmech1=k1,ratio=k1/k2 if k2 else None))
    with (out/"common_rate_probes.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=probes[0]);writer.writeheader();writer.writerows(probes)
    # Coefficients used for a CH3 source-closure replay are taken independently
    # from both converted templates, whose stoichiometry must be identical.
    a,b=phases.values()
    np.testing.assert_array_equal(a.reactant_stoich_coeffs,b.reactant_stoich_coeffs)
    np.testing.assert_array_equal(a.product_stoich_coeffs,b.product_stoich_coeffs)
    q=a.species_index("CH3");m["ch3_coefficients"]=np.stack([a.reactant_stoich_coeffs[q],a.product_stoich_coeffs[q]],axis=1).tolist()
    m["equations"]=a.reaction_equations();m["status"]="preflight_passed"
    (out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    print(json.dumps({k:m[k] for k in ("status","groups","changed_shared_source_blocks")},indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=ROOT/"data/mechanisms/gerasimov2023")
    p.add_argument("--registry",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();run(a.source,a.registry,a.output)
