"""Audit ambiguous CHEMKIN transport records without inventing coefficients."""
from decimal import Decimal
import csv
from pathlib import Path

POLICIES=("first","last")
def parse_transport(text):
    entries={}
    for lineno,line in enumerate(text.splitlines(),1):
        tokens=line.split("!",1)[0].split()
        if not tokens:continue
        if len(tokens)!=7:raise ValueError(f"Malformed transport record at line {lineno}")
        name=tokens[0]
        try: values=tuple(Decimal(v.replace("D","E").replace("d","e")) for v in tokens[1:])
        except Exception as exc:raise ValueError(f"Invalid coefficient at line {lineno}") from exc
        if not all(v.is_finite() for v in values):raise ValueError(f"Nonfinite coefficient at line {lineno}")
        if values[0] not in (0,1,2) or values[1]<=0 or values[2]<=0:raise ValueError(f"Invalid geometry or Lennard-Jones data at line {lineno}")
        entries.setdefault(name,[]).append(dict(line=lineno,values=values,raw=line))
    return entries

def select_transport(text,species,policy):
    if policy not in POLICIES:raise ValueError("Explicit first/last policy required")
    if len(set(species))!=len(species):raise ValueError("Duplicate mechanism species")
    entries=parse_transport(text)
    missing=set(species)-entries.keys()
    if missing:raise ValueError(f"Missing required transport data: {sorted(missing)}")
    selected=[];audit=[];n_duplicate=0;n_conflict=0
    for name in species:
        rows=entries[name]
        conflict=len({r["values"] for r in rows})>1
        n_duplicate+=len(rows)>1;n_conflict+=conflict
        choice=rows[0 if policy=="first" else -1]
        selected.append(choice["raw"])
        for row in rows:
            audit.append(dict(species=name,source_line=row["line"],selected=row is choice,conflicting_species=conflict,geometry=str(row["values"][0]),well_depth_K=str(row["values"][1]),diameter_angstrom=str(row["values"][2]),dipole_D=str(row["values"][3]),polarizability_angstrom3=str(row["values"][4]),rotational_relaxation=str(row["values"][5])))
    summary=dict(required_species=len(species),source_unique_species=len(entries),source_records=sum(map(len,entries.values())),required_with_duplicates=n_duplicate,required_with_conflicts=n_conflict,policy=policy)
    return "\n".join(selected)+"\n",audit,summary

def write_audit(path,rows):
    with Path(path).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
