"""Acquire the explicitly selected CRECK mechanism from immutable author sources.

No rate editing, permissive conversion, validation bypass or mechanism fallback.
Only provenance and diagnostics (not source files) are published as artifacts.
"""
import hashlib,json,subprocess,sys,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
UPSTREAM="CRECKMODELING/Kinetic-Mechanisms"
REVISION="640d5b492d849e33c08bfbbd9d3de25dd074c9a4"
DIRECTORY="Gas-Phase/CoreMechanism_C0-C4/Soot-NOx/C1_C3_HT_NOX_159_2459"
SOURCES={
    "kinetics.CHEMKIN.CKI":("086298b5614a08ea1755bc1196f7c97be98eb144",331707),
    "thermo.CHEMKIN.CKT":("da1bf8cfea10f220944f89a0e7f4a851e8d2fa39",52013),
}
LABEL="CRECK159"
EXPECTED_SPECIES=159
EXPECTED_REACTIONS=2459

def git_blob_sha(raw):
    return hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()

def verify_blob(raw,expected_sha,expected_size):
    if len(raw)!=expected_size or git_blob_sha(raw)!=expected_sha:
        raise ValueError("Pinned upstream Git blob integrity mismatch")
    return hashlib.sha256(raw).hexdigest()

def fetch(root=ROOT):
    import cantera as ct
    import warnings
    import numpy as np
    root=Path(root);cache=root/"data"/"mechanisms";cache.mkdir(parents=True,exist_ok=True)
    evidence=root/"results"/"mechanism_compare";evidence.mkdir(parents=True,exist_ok=True)
    manifest=dict(label=LABEL,upstream=UPSTREAM,revision=REVISION,path=DIRECTORY,source_format="CHEMKIN",converter=f"Cantera {ct.__version__}",source_files={},status="acquisition_started",references=["10.1016/j.combustflame.2013.01.001","10.1002/kin.20802","10.1016/j.combustflame.2019.10.014","10.1016/j.proci.2018.06.115"],historical_attempt="Glarborg conversion rejected; see docs/mechanism-source-audit.md")
    manifest_path=evidence/"source.json"
    def save():manifest_path.write_text(json.dumps(manifest,indent=2)+"\n")
    save()
    try:
        for name,(blob,size) in SOURCES.items():
            url=f"https://raw.githubusercontent.com/{UPSTREAM}/{REVISION}/{DIRECTORY}/{name}"
            with urllib.request.urlopen(url,timeout=90) as response:
                raw=response.read(size+1)
            digest=verify_blob(raw,blob,size)
            (cache/name).write_bytes(raw)
            manifest["source_files"][name]=dict(url=url,git_blob_sha1=blob,sha256=digest,bytes=size)
        manifest["status"]="source_verified";save()
        yaml=cache/"CRECK159.yaml"
        if yaml.exists():yaml.unlink()
        args=[sys.executable,"-m","cantera.ck2yaml",f"--input={cache/'kinetics.CHEMKIN.CKI'}",f"--thermo={cache/'thermo.CHEMKIN.CKT'}",f"--output={yaml}"]
        # No transport data needed for this zero-dimensional homogeneous study.
        # Keep ck2yaml's default strict parsing and validation.
        p=subprocess.run(args,capture_output=True,text=True,timeout=180)
        (evidence/"conversion.log").write_text(p.stdout+"\n"+p.stderr)
        print(p.stdout);print(p.stderr)
        manifest["converter_returncode"]=p.returncode
        if p.returncode!=0:raise RuntimeError("Strict Cantera conversion failed")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            gas=ct.Solution(str(yaml.resolve()))
        manifest["load_warnings"]=sorted(set(str(w.message) for w in caught))
        if gas.n_species!=EXPECTED_SPECIES or gas.n_reactions!=EXPECTED_REACTIONS:
            raise RuntimeError(f"Converted mechanism count mismatch: {gas.n_species} / {gas.n_reactions}")
        required={"CH4","H2","O2","N2","H2O","CO","CO2","NO","NO2","OH","HO2"}
        if required-set(gas.species_names) or gas.thermo_model!="ideal-gas":
            raise RuntimeError("Alternative mechanism preflight failed")
        # Temperature/pressure probes are an additional finite-rate smoke check,
        # not a validation of reaction accuracy over these conditions.
        probes=0
        for pressure in (5e5,20e5):
            for T in (700.,1000.,1500.,2000.,2500.):
                gas.TP=T,pressure
                gas.set_equivalence_ratio(.55,{"CH4":.7,"H2":.3},{"O2":.21,"N2":.79})
                if not np.isfinite(gas.forward_rate_constants).all() or not np.isfinite(gas.net_production_rates).all():
                    raise RuntimeError("Nonfinite preflight rate")
                probes+=1
        manifest.update(status="preflight_passed",filename=yaml.name,sha256=hashlib.sha256(yaml.read_bytes()).hexdigest(),phase=gas.name,n_species=gas.n_species,n_reactions=gas.n_reactions,min_thermo_K=gas.min_temp,max_thermo_K=gas.max_temp,rate_probes=probes)
        save()
        (cache/"source.json").write_text(json.dumps(manifest,indent=2)+"\n")
        print(json.dumps(manifest,indent=2))
        return manifest
    except Exception as exc:
        manifest.update(status="blocked",error_type=type(exc).__name__,error=str(exc));save()
        raise
if __name__=="__main__":fetch()
