"""Retrieve a public alternative mechanism at an exact git revision.

No mechanism bytes are committed or redistributed by this script.
Record source revision and SHA-256; optional expected digest fails closed.
"""
import argparse,hashlib,json,re,subprocess,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
UPSTREAM="https://github.com/jiweiqi/CollectionOfMechanisms.git"
UPSTREAM_PATH="Nitrogen/Glarborg/Glarborg.yaml"
REFERENCE_DOI="10.1016/j.pecs.2018.01.002"
def resolve_revision():
    raw=subprocess.check_output(["git","ls-remote",UPSTREAM,"refs/heads/master"],text=True,timeout=60)
    fields=raw.strip().split()
    if len(fields)!=2 or fields[1]!="refs/heads/master":raise RuntimeError("Cannot resolve upstream master")
    return fields[0]
def fetch(revision=None,expected_sha256=None,root=ROOT):
    revision=revision or resolve_revision()
    if not re.fullmatch(r"[a-f0-9]{40}",revision):raise ValueError("Exact 40-character git SHA required")
    if expected_sha256 and not re.fullmatch(r"[a-f0-9]{64}",expected_sha256):raise ValueError("Invalid expected SHA-256")
    url=f"https://raw.githubusercontent.com/jiweiqi/CollectionOfMechanisms/{revision}/{UPSTREAM_PATH}"
    with urllib.request.urlopen(url,timeout=90) as response:
        raw=response.read(5_000_001)
    if len(raw)>5_000_000 or b"phases:" not in raw or b"reactions:" not in raw:
        raise RuntimeError("Unexpected upstream mechanism contents")
    digest=hashlib.sha256(raw).hexdigest()
    if expected_sha256 and digest!=expected_sha256:raise RuntimeError("Alternative mechanism SHA-256 mismatch")
    cache=Path(root)/"data"/"mechanisms";cache.mkdir(parents=True,exist_ok=True)
    (cache/"Glarborg.yaml").write_bytes(raw)
    manifest=dict(upstream=UPSTREAM,revision=revision,path=UPSTREAM_PATH,url=url,sha256=digest,bytes=len(raw),reference_doi=REFERENCE_DOI,expected_sha256_supplied=bool(expected_sha256),source_note="Third-party CTI-to-YAML conversion; not an author-certified transcription.")
    (cache/"source.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(manifest,indent=2))
    return manifest
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--revision");p.add_argument("--sha256")
    a=p.parse_args();fetch(a.revision,a.sha256)
