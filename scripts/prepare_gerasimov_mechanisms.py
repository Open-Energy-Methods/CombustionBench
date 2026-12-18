"""Strict, source-pinned conversion of the two supplied published mechanisms."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import warnings
import cantera as ct
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/"data/mechanisms/gerasimov2023"
HASHES={
    "RMech1.inp":"49863ffe10c6956958759f1b438ed464f9a943db22c878f0c1a1eaf3524d102a",
    "RMech2.inp":"b56b041d97e631e39ad56da342c04424acd0e7bf2a23a3bb0d41745fe1fc8a63",
    "therm.dat":"c1770dcd283f17f92603a15f31c55f197e754ff5baa92de10e7870376bf49a98",
    "tran.dat":"cb569c03ba8cad3cea35f500fec11c2c33d0080eac5e15eb1902ce04d0336d3a",
}
COUNTS={"RMech1":(30,70),"RMech2":(19,31)}
OBSERVED={"H","H2","CH3","CH4","OH","H2O","C2H2","C2H4","CO","CH2O","C2H6","O2","HO2","H2O2","CO2"}
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def inspect_source(root,label):
    root=Path(root)
    if label not in COUNTS:raise ValueError("Choose exact published mechanism")
    for name in (label+".inp","therm.dat","tran.dat"):
        if sha(root/name)!=HASHES[name]:raise ValueError(f"Original upstream hash changed: {name}")
    src=(root/(label+".inp")).read_text(encoding="utf-8")
    stripped="\n".join(line.split("!",1)[0].strip() for line in src.splitlines())
    sp=re.search(r"(?ms)^SPECIES\s+(.*?)^END\s*$",stripped).group(1).split()
    rx=re.search(r"(?ms)^REACTIONS[^\n]*\n(.*?)^END\s*$",stripped).group(1)
    n_rx=sum("=" in line for line in rx.splitlines())
    if (len(sp),n_rx)!=COUNTS[label] or len(sp)!=len(set(sp)):raise ValueError("Declared species/reaction count mismatch")
    if not {"CH4","H2","O2","AR","CO","CO2","H2O"}<=set(sp):raise ValueError("Missing essential species")
    tr={}
    for line in (root/"tran.dat").read_bytes().splitlines(keepends=True):
        tokens=line.split()
        if len(tokens)==7:
            name=tokens[0].decode("ascii")
            if name in tr:raise ValueError("Ambiguous transport record")
            tr[name]=line
    thermo_headers=[line[:18].strip() for line in (root/"therm.dat").read_text().splitlines() if len(line)>79 and line[79]=="1"]
    if len(thermo_headers)!=len(set(thermo_headers)) or not set(sp)<=set(thermo_headers) or not set(sp)<=set(tr):raise ValueError("Missing or duplicate thermochemistry/transport data")
    # Keep exact original record bytes; exclude unused species from the shared transport table.
    return sp,n_rx,b"".join(tr[name] for name in sp),sorted(set(tr)-set(sp))

def probe(gas):
    e=np.array([[gas.n_atoms(s,k) for s in gas.species_names] for k in gas.element_names])
    balance=float(np.max(np.abs(e@(gas.product_stoich_coeffs-gas.reactant_stoich_coeffs))))
    if balance>1e-10:raise RuntimeError("Unbalanced reaction")
    probes=[]
    for p in (1,3,5):
        for T in (368.,800.,1500.,2200.):
            if not gas.min_temp<=T<=gas.max_temp:raise RuntimeError("Probe outside common thermo bounds")
            gas.TPX=T,p*ct.one_atm,{"CH4":.049,"H2":.049,"O2":.152,"AR":.75}
            rates=np.r_[gas.forward_rate_constants,gas.reverse_rate_constants]
            if not np.isfinite(rates).all() or not np.isfinite(gas.standard_cp_R).all() or np.any(gas.standard_cp_R<=0):
                raise RuntimeError("Invalid chemistry/thermodynamic probe")
            gas.transport_model="mixture-averaged"
            if not np.isfinite(gas.mix_diff_coeffs).all() or np.min(gas.mix_diff_coeffs)<=0 or not np.isfinite(gas.thermal_conductivity) or gas.thermal_conductivity<=0:
                raise RuntimeError("Invalid transport probe")
            gas.transport_model="multicomponent"
            if not np.isfinite(gas.multi_diff_coeffs).all() or not np.isfinite(gas.thermal_diff_coeffs).all():
                raise RuntimeError("Invalid multicomponent probe")
            probes.append(dict(pressure_atm=p,T_K=T))
    return balance,probes

def main(label,source,out):
    source,out=Path(source),Path(out);out.mkdir(parents=True,exist_ok=False)
    m=dict(mechanism=label,doi="10.3390/en16227489",source_sha256={k:HASHES[k] for k in (label+".inp","therm.dat","tran.dat")},
           cantera=ct.__version__,status="started")
    def save(): (out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    save()
    try:
        sp,nrx,table,unused=inspect_source(source,label)
        selected=out/"selected.tran";selected.write_bytes(table)
        dest=out/(label+".yaml")
        m.update(declared_species=sp,declared_n_species=len(sp),declared_n_reactions=nrx,
                 paper_reported_species=30 if label=="RMech1" else 21,unused_transport_species=unused,
                 selected_transport_sha256=sha(selected),observed_supported=sorted(OBSERVED & set(sp)),
                 observed_unsupported=sorted(OBSERVED-set(sp)))
        save()
        cmd=[sys.executable,"-m","cantera.ck2yaml",f"--input={source/(label+'.inp')}",
             f"--thermo={source/'therm.dat'}",f"--transport={selected}",f"--output={dest}"]
        result=subprocess.run(cmd,capture_output=True,text=True,timeout=180)
        (out/"conversion.log").write_text(result.stdout+"\n"+result.stderr)
        print(result.stdout);print(result.stderr)
        if result.returncode:raise RuntimeError("Strict Cantera conversion failed")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            gas=ct.Solution(str(dest.resolve()))
            if gas.species_names!=sp or gas.n_reactions!=nrx:raise RuntimeError("Converted declaration mismatch")
            balance,probes=probe(gas)
        m.update(n_species=gas.n_species,n_reactions=gas.n_reactions,converted_sha256=sha(dest),
                 min_thermo_K=gas.min_temp,max_thermo_K=gas.max_temp,max_element_stoich_residual=balance,
                 probe_states=probes,warnings=[str(w.message) for w in caught])
        if caught:raise RuntimeError("Cantera load/probe warning; inspect source before acceptance")
        m["status"]="preflight_passed";save();print(json.dumps(m,indent=2))
    except Exception as e:
        m.update(status="blocked",error_type=type(e).__name__,error=str(e));save();raise
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mechanism",choices=COUNTS,required=True)
    p.add_argument("--source",type=Path,default=SOURCE);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();main(a.mechanism,a.source,a.output)
