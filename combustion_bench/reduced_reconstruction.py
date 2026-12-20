"""D20b exact-source reconstruction; no rates tuned, no baseline files changed."""
import hashlib, json, re
from pathlib import Path
import numpy as np

PROTOCOL="D20b_exact_RMech1_modules_v1"
BRANCHES=("reduced_common","donor_common")
GROUPS=("core","peroxy","c2_excited")
LEVELS=("fine","extra")
REPLAY=0.001
GRID=0.03
RATE_GRID=0.05
CLOSURE=1e-9
STEP_FRACTIONS=(.25,.5,.75,1.)
PER_OXY={"CH3O2","CH3O2H"}
C2_EXCITED={"C2H6","C2H5","C2H4","C2H3","C2H2","HCCO","CH","CH2(S)"}
DORMANT={"CH3OH"}
# Gray cycle, every edge toggles a single closed module. Opposite corner is 111.
CYCLE=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,1,1),(1,1,1),(1,0,1),(0,0,1),(0,0,0))
ALTERNATE=((0,0,0),(0,0,1),(0,1,1),(1,1,1),(0,1,1),(0,0,1),(0,0,0))
FLOAT=r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
RX_LINE=re.compile(r"^\s*(.*?)\s+("+FLOAT+r")\s+("+FLOAT+r")\s+("+FLOAT+r")\s*$")

def sha(path):
    with Path(path).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def sides(eq):
    # The exact published mechanism has neutral species and only generic M.
    eq=re.sub(r"\(\+\s*M\)","",eq)
    halves=re.split(r"<=>|=>|=",eq)
    if len(halves)!=2:raise ValueError("Invalid reaction "+eq)
    def parse(side):
        accum={}
        for item in side.split("+"):
            item=item.strip()
            if item=="M":continue
            m=re.fullmatch(r"(?:(\d+(?:\.\d+)?)\s*)?([A-Za-z][A-Za-z0-9()]*?)",item)
            if not m:raise ValueError("Invalid participant "+item)
            n=m[2];accum[n]=accum.get(n,0.)+float(m[1] or 1)
        if not accum:raise ValueError("Empty side")
        return tuple(sorted(accum.items()))
    return tuple(parse(x) for x in halves)

def signature(eq):return json.dumps(sorted(sides(eq)),separators=(",",":"))

def parse_source(path):
    raw=Path(path).read_text()
    clean="\n".join(line.split("!",1)[0].strip() for line in raw.splitlines())
    sp=re.search(r"(?ms)^SPECIES\s+(.*?)^END\s*$",clean).group(1).split()
    content=re.search(r"(?ms)^REACTIONS[^\n]*\n(.*?)^END\s*$",raw.replace("\r","")).group(1)
    blocks=[]
    for line in content.splitlines():
        stripped=line.split("!",1)[0].strip()
        match=RX_LINE.fullmatch(stripped)
        if match and "=" in match[1]:
            eq=match[1]
            blocks.append(dict(index=len(blocks),equation=eq,signature=signature(eq),participants=sorted({n for side in sides(eq) for n,_ in side}),lines=[line]))
        elif stripped:
            if not blocks:raise ValueError("Unexpected reaction continuation")
            blocks[-1]["lines"].append(line)
    if any(not set(b["participants"])<=set(sp) for b in blocks):raise ValueError("Unknown reaction participant")
    for b in blocks:
        b["block"]="\n".join(b.pop("lines"))+"\n"
    return sp,blocks

def inventory(source):
    source=Path(source);rs,r=parse_source(source/"RMech2.inp");ds,d=parse_source(source/"RMech1.inp")
    if (len(rs),len(r),len(ds),len(d))!=(19,31,30,70) or set(ds)-set(rs)!=PER_OXY|C2_EXCITED|DORMANT:raise ValueError("Unexpected species/reaction roster")
    if len({x["signature"] for x in r})!=len(r):raise ValueError("Ambiguous reduced signature")
    r_by={x["signature"]:x for x in r};common={};groups={g:[] for g in GROUPS}
    for b in d:
        if b["signature"] in r_by:
            old=r_by[b["signature"]]
            if old["index"] in common.values():raise ValueError("Ambiguous shared signature")
            common[b["index"]]=old["index"]
            continue
        missing=set(b["participants"])-set(rs)
        if not missing: group="core"
        elif missing<=PER_OXY:group="peroxy"
        elif missing<=C2_EXCITED:group="c2_excited"
        else:raise ValueError("Unregistered cross-module dependency")
        groups[group].append(b["index"])
    if set(common.values())!=set(range(len(r))) or len(common)+sum(map(len,groups.values()))!=len(d):raise ValueError("Incomplete topology partition")
    # Extra species must be produced and consumed in their own module. A listed
    # spectator (CH3OH) is retained solely for donor roster equivalence.
    for module,expected in (("peroxy",PER_OXY),("c2_excited",C2_EXCITED)):
        entries=[d[i] for i in groups[module]]
        present={n for b in entries for n in b["participants"]}-set(rs)
        if present!=expected:raise ValueError("Incomplete donor module")
        for n in expected:
            # At least one production and consumption direction (reversible
            # reactions provide both) and at least two distinct incident entries.
            incident=[b for b in entries if n in b["participants"]]
            creates=any(n in dict(sides(b["equation"])[1]) or ("<=>" in b["equation"] and n in dict(sides(b["equation"])[0])) for b in incident)
            destroys=any(n in dict(sides(b["equation"])[0]) or ("<=>" in b["equation"] and n in dict(sides(b["equation"])[1])) for b in incident)
            if len(incident)<2 or not (creates and destroys):raise ValueError("Unclosed incident network "+n)
    return rs,r,ds,d,common,groups

def build_chemkin(source,branch):
    rs,r,ds,d,common,groups=inventory(source)
    if branch not in BRANCHES:raise ValueError("Unknown common-rate branch")
    blocks=[r[common[b["index"]]]["block"] if branch=="reduced_common" and b["index"] in common else b["block"] for b in d]
    return "ELEMENTS\nAR C H O N\nEND\nSPECIES\n"+" ".join(ds)+"\nEND\nREACTIONS CAL/MOLE MOLES\n"+"".join(blocks)+"END\n"

def key(v):return "".join(str(int(x)) for x in v)
def anchor(branch):return (0,0,0) if branch=="reduced_common" else (1,1,1)
def transform(v,branch):return v if branch=="reduced_common" else tuple(1-x for x in v)
def plan(branch):
    if branch not in BRANCHES:raise ValueError("Unknown branch")
    # Initial anchor plus seven endpoints, restoration, and independent alternate
    # path visiting the opposite corner then returning to anchor.
    stages=[("primary_"+key(anchor(branch)),anchor(branch),None,True)]
    for tag,path in (("primary",CYCLE),("alternate",ALTERNATE)):
        for edge,(s,t) in enumerate(zip(path,path[1:])):
            s,t=transform(s,branch),transform(t,branch)
            assert sum(a!=b for a,b in zip(s,t))==1
            for j,f in enumerate(STEP_FRACTIONS):
                v=tuple(float(a+(b-a)*f) for a,b in zip(s,t))
                end=j==len(STEP_FRACTIONS)-1
                name=tag+"_"+str(edge+1)+"_"+str(j+1)+"_"+key(t)
                stages.append((name,v,tuple(s),end))
    return stages

def vector(groups,v,n=70):
    if len(v)!=3 or any(not 0<=f<=1 for f in v):raise ValueError("Invalid module multiplier")
    vals=np.ones(n);ids=[]
    for g,f in zip(GROUPS,v,strict=True):
        ids.extend(groups[g]);vals[groups[g]]=float(f)
    if len(ids)!=len(set(ids)) or any(not 0<=i<n for i in ids):raise ValueError("Invalid group indices")
    return vals

def active_species(v,reduced):
    result=set(reduced)
    if v[1]>0:result|=PER_OXY
    if v[2]>0:result|=C2_EXCITED
    return result

def registered(reg, source):
    rs,r,ds,d,common,groups=inventory(source)
    expected=dict(protocol=PROTOCOL,source_sha256={n:sha(Path(source)/n) for n in ("RMech1.inp","RMech2.inp","therm.dat","tran.dat")},reduced_species=rs,donor_species=ds,common_pairs=[[i,j] for i,j in common.items()],changed_shared_source_blocks=[i for i,j in common.items() if d[i]["block"]!=r[j]["block"]],groups=groups,branches=list(BRANCHES),levels=list(LEVELS),steps=list(STEP_FRACTIONS),plans={b:[[s,list(v),list(start) if start is not None else None,end] for s,v,start,end in plan(b)] for b in BRANCHES},expected_slots=10,states_per_slot=114,registered_flame_states=1140,grid_gate=GRID,replay_gate=REPLAY,rate_grid_gate=RATE_GRID,source_closure_gate=CLOSURE)
    if any(reg.get(k)!=v for k,v in expected.items()):raise ValueError("Registered protocol mismatch")
    if len(reg["cases"])!=5 or set(reg["baseline_members"])!={f"{m}__{c}" for m in ("RMech1","RMech2") for c in reg["cases"]}:raise ValueError("Registered baseline slots")
    return rs,r,ds,d,common,groups

def raw_anchor(folder,reg,label,cid,grid):
    folder=Path(folder);pins=reg["baseline_members"][f"{label}__{cid}"]
    for n in ("manifest.json",f"{grid}__baseline.npz"):
        if sha(folder/n)!=pins[n]:raise ValueError("D18 pin mismatch")
    meta=json.loads((folder/"manifest.json").read_text())
    if meta["mechanism"]!=label or meta["case_id"]!=cid or meta["status"]!="pass":raise ValueError("D18 manifest identity")
    with np.load(folder/f"{grid}__baseline.npz",allow_pickle=False) as raw:
        out={k:raw[k] for k in raw.files}
    if out["species"].tolist()!=reg["donor_species" if label=="RMech1" else "reduced_species"]:raise ValueError("D18 species")
    return out,meta

def rel(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape or not a.size or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError("Invalid comparison")
    return float(np.max(abs(a-b))/max(np.max(abs(a)),np.max(abs(b)),1e-8))

def predict(raw,species,z):
    return np.interp(z,raw["z"],raw["X"][raw["species"].tolist().index(species)])

def directional(raw,coeff):
    a,b=np.asarray(coeff,float).T
    f,r=raw["forward"],raw["reverse"]
    p=b[:,None]*f+a[:,None]*r;d=a[:,None]*f+b[:,None]*r
    return p,d,p-d

def rateclosure(raw,coeff):
    p,d,n=directional(raw,coeff)
    actual=raw["species_rates"]
    q=np.stack([p.sum(axis=0),d.sum(axis=0),n.sum(axis=0)])
    if actual.shape!=q.shape or not np.isfinite(q).all() or not np.isfinite(actual).all():raise ValueError("Invalid rate arrays")
    return float(np.max(abs(q-actual))/max(float(np.max(abs(actual[:2]))),1e-30))

def integral(z,v,lo,hi):
    if not z[0]<=lo<hi<=z[-1] or np.any(np.diff(z)<=0):raise ValueError("Invalid rate window")
    nodes=np.r_[lo,z[(z>lo)&(z<hi)],hi]
    return np.trapezoid(np.stack([np.interp(nodes,z,row) for row in v]),nodes,axis=-1)

def budget(raw,coeff,lo,hi):
    p,d,n=directional(raw,coeff)
    return np.stack([integral(raw["z"],x,lo,hi) for x in (p,d,n,np.abs(p)+np.abs(d))],axis=1)
