"""Strict transport-enabled conversion of the exact accepted CRECK159 source."""
import sys,json,hashlib,subprocess,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
from scripts.fetch_alternative_mechanism import fetch,verify_blob,UPSTREAM,REVISION,DIRECTORY
TRANSPORT="TOT2003.TRAN"
TRANSPORT_BLOB="45c8a7bf53dc3a3d4cddb4251ffc7626bcba23d8"
TRANSPORT_BYTES=183805

def compare_chemistry(reference,transport):
    if reference.species_names!=transport.species_names or reference.reaction_equations()!=transport.reaction_equations():
        raise RuntimeError("Transport conversion changed species or reaction identities")
    # Compare thermochemistry and rate parameters at shared states.
    probes=[]
    for p in (101325.,5*101325.,10*101325.,20e5):
        for T in (298.,700.,1500.,2300.):
            for gas in (reference,transport):
                gas.TP=T,p
                gas.set_equivalence_ratio(.8,{"CH4":.5,"H2":.5},{"O2":.21,"N2":.79})
            for name in ("standard_cp_R","standard_enthalpies_RT","standard_entropies_R","forward_rate_constants","reverse_rate_constants"):
                a=np.asarray(getattr(reference,name));b=np.asarray(getattr(transport,name))
                if not np.isfinite(a).all() or not np.isfinite(b).all():raise RuntimeError("Nonfinite chemistry probe")
                np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-20)
            transport.transport_model="mixture-averaged"
            a=transport.mix_diff_coeffs
            if not np.isfinite(a).all() or np.any(a<=0) or not np.isfinite(transport.thermal_conductivity) or transport.thermal_conductivity<=0:
                raise RuntimeError("Invalid mixture-averaged transport properties")
            transport.transport_model="multicomponent"
            if not np.isfinite(transport.multi_diff_coeffs).all() or not np.isfinite(transport.thermal_diff_coeffs).all():raise RuntimeError("Invalid multicomponent transport")
            probes.append(dict(T_K=T,pressure_Pa=p))
    return probes

def main():
    out=ROOT/"results/creck_transport";out.mkdir(parents=True,exist_ok=True)
    cache=ROOT/"data/mechanisms";cache.mkdir(parents=True,exist_ok=True)
    m=dict(status="started",upstream=UPSTREAM,revision=REVISION,transport_blob=TRANSPORT_BLOB,transport_bytes=TRANSPORT_BYTES,cantera=ct.__version__)
    def save(): (out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    save()
    try:
        # Reuse the already accepted strict kinetics/thermo acquisition.
        src=fetch()
        url=f"https://raw.githubusercontent.com/{UPSTREAM}/{REVISION}/{DIRECTORY}/{TRANSPORT}"
        with urllib.request.urlopen(url,timeout=90) as r:raw=r.read(TRANSPORT_BYTES+1)
        m.update(original_source=src,transport_url=url,transport_sha256=verify_blob(raw,TRANSPORT_BLOB,TRANSPORT_BYTES));save()
        (cache/TRANSPORT).write_bytes(raw)
        target=cache/"CRECK159_transport.yaml"
        if target.exists():target.unlink()
        args=[sys.executable,"-m","cantera.ck2yaml",f"--input={cache/'kinetics.CHEMKIN.CKI'}",f"--thermo={cache/'thermo.CHEMKIN.CKT'}",f"--transport={cache/TRANSPORT}",f"--output={target}"]
        result=subprocess.run(args,capture_output=True,text=True,timeout=180)
        (out/"conversion.log").write_text(result.stdout+"\n"+result.stderr)
        print(result.stdout);print(result.stderr)
        if result.returncode:raise RuntimeError("Strict transport conversion failed")
        ref=ct.Solution(str((cache/"CRECK159.yaml").resolve()))
        g=ct.Solution(str(target.resolve()))
        if g.n_species!=159 or g.n_reactions!=2459:raise RuntimeError("Unexpected mechanism count")
        probes=compare_chemistry(ref,g)
        m.update(status="preflight_passed",converted_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),n_species=g.n_species,n_reactions=g.n_reactions,chemistry_transport_probes=probes)
        save();print(json.dumps(m,indent=2))
    except Exception as e:
        m.update(status="blocked",error_type=type(e).__name__,error=str(e));save();raise
if __name__=="__main__":main()
