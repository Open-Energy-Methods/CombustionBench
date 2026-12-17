"""Normalize the pinned author-supplied Table S1 without filling gaps or changing values."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import openpyxl

ROOT = Path(__file__).resolve().parents[1]
WORKBOOK_SHA = "941baf1b30e7870ee6d8d67171548d5656b37866afa68daa294f20f97f46e713"
ARCHIVE_SHA = "0be5d2418621d2c807c64d3a70c5b904de70e12e883e46d93ee164292947829e"
CATALOG = ROOT / "data/benchmarks/gerasimov_table1_cases.csv"
SPECIES = {"H","H2","CH3","CH4","OH","H2O","C2H2","C2H4","CO","CH2O","C2H6","O2","HO2","H2O2","CO2"}
DOI = "10.3390/en16227489"

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def write_csv(p, columns, rows):
    with p.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=columns,lineterminator="\n")
        w.writeheader();w.writerows(rows)

def numeric(v):
    return isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v)

def normalize(source, out):
    source,out=Path(source),Path(out)
    if sha(source)!=WORKBOOK_SHA:raise ValueError("Unexpected original Table S1 SHA256")
    observed=openpyxl.load_workbook(source,data_only=True)
    formulas=openpyxl.load_workbook(source,data_only=False)
    with CATALOG.open(newline="") as f: catalog=list(csv.DictReader(f))
    conditions={(int(float(c["pressure_atm"])),int(float(c["nominal_h2_pct"])),float(c["nominal_phi"])):c["case_id"] for c in catalog}
    if set(observed.sheetnames)!={f"{p}atm_fi={phi}" for p in (1,3,5) for phi in (.8,1.2)}:
        raise ValueError("Unexpected sheet names")
    temp=[]; observations=[]; audit=[]; coverage=[]; visited=set()
    counts=Counter()
    for ws in observed:
        match=re.fullmatch(r"(\d)atm_fi=(\d\.\d)",ws.title)
        p,phi=int(match[1]),float(match[2])
        starts=[r for r in range(1,ws.max_row+1)
                if isinstance(ws.cell(r,1).value,str) and re.fullmatch(r"XH2=\d+%",ws.cell(r,1).value)]
        if len(starts)!=3:raise ValueError("Expected three H2 blocks")
        for a,b in zip(starts,starts[1:]+[ws.max_row+1],strict=True):
            h=int(re.fullmatch(r"XH2=(\d+)%",ws.cell(a,1).value)[1]);cid=conditions[p,h,phi]
            if cid in visited:raise ValueError("Duplicate case")
            visited.add(cid)
            header={i:ws.cell(a+1,i).value for i in range(1,ws.max_column+1) if ws.cell(a+1,i).value is not None}
            if header.get(1)!="Height above the burner (HAB), mm":raise ValueError("Unexpected coordinate column")
            tc=[i for i,v in header.items() if v=="x, mm"]
            if len(tc)!=1 or header.get(tc[0]+1)!="T, K":raise ValueError("Missing temp columns")
            tc=tc[0];sp={i:v for i,v in header.items() if i not in (1,tc,tc+1)}
            if len(set(sp.values()))!=len(sp) or not set(sp.values())<=SPECIES:raise ValueError("Unexpected species column")
            tz=[]; local=[]; missing=0; raw_count=0; local_counts=Counter()
            for r in range(a+2,b):
                vals={i:ws.cell(r,i).value for i in range(1,ws.max_column+1) if ws.cell(r,i).value is not None}
                if not set(vals)<=set(header):raise ValueError(f"Unmapped nonempty cell {ws.title}:{r}")
                coord,T=vals.get(tc),vals.get(tc+1)
                if coord is not None or T is not None:
                    if not numeric(coord) or not numeric(T) or coord<0 or T<=0:raise ValueError("Invalid temperature pair")
                    tz.append(float(coord))
                    temp.append(dict(case_id=cid,hab_mm=coord,T_K=T,
                        source_locator=f"{ws.title}!{ws.cell(r,tc).coordinate}:{ws.cell(r,tc+1).coordinate}"))
                z=vals.get(1)
                for col,name in sp.items():
                    v=vals.get(col)
                    if v is None:
                        if z is not None:missing+=1
                        continue
                    if not numeric(z) or not numeric(v):raise ValueError("Invalid species pair")
                    raw_count+=1
                    cell=ws.cell(r,col)
                    locator=f"{ws.title}!{ws.cell(r,1).coordinate}/{cell.coordinate}"
                    formula=formulas[ws.title][cell.coordinate]
                    # Formula values are retained in audit, not treated as an independent measurement.
                    local.append(dict(case_id=cid,hab_mm=z,species=name,mole_fraction=v,
                                      source_locator=locator,formula=formula.value if formula.data_type=="f" else None))
            if len(tz)<3 or tz[0]!=0 or any(y<=x for x,y in zip(tz,tz[1:])):raise ValueError("Unordered temperature domain")
            duplicates=Counter((r["species"],round(float(r["hab_mm"]),12)) for r in local)
            for record in local:
                formula=record.pop("formula");z=record["hab_mm"];v=record["mole_fraction"]
                # Preserve observed duplicates as separate source rows; no assumed replicate averaging.
                repeated=duplicates[record["species"],round(float(z),12)]>1
                reason=("formula_derived" if formula is not None else
                        "negative_mole_fraction" if v<0 else
                        "invalid_mole_fraction" if v>1 else
                        "outside_temperature_domain" if z<tz[0] or z>tz[-1]+1e-12 else "included")
                local_counts[reason]+=1;counts[reason]+=1
                if reason=="included":observations.append(record)
                if reason!="included" or repeated:
                    audit.append(dict(**record,disposition=reason,duplicate_coordinate=repeated,source_formula=formula or ""))
            coverage.append(dict(case_id=cid,sheet=ws.title,header_row=a+1,source_temperature_rows=len(tz),
                 source_species_cells=raw_count,included_species_cells=local_counts["included"],blank_species_cells=missing,
                 negative_cells=local_counts["negative_mole_fraction"],outside_domain_cells=local_counts["outside_temperature_domain"],
                 formula_cells=local_counts["formula_derived"],duplicate_coordinate_cells=sum(v for v in duplicates.values() if v>1),
                 listed_species=len(sp),max_temperature_hab_mm=tz[-1]))
    if visited!=set(conditions.values()):raise ValueError("Incomplete design")
    out.mkdir(parents=True,exist_ok=True)
    raw=out/"Table_S1.xlsx"
    if source.resolve()!=raw.resolve():shutil.copyfile(source,raw)
    shutil.copyfile(CATALOG,out/"cases.csv")
    write_csv(out/"temperature.csv",("case_id","hab_mm","T_K","source_locator"),temp)
    write_csv(out/"species.csv",("case_id","hab_mm","species","mole_fraction","source_locator"),observations)
    write_csv(out/"source_exceptions.csv",("case_id","hab_mm","species","mole_fraction","source_locator","disposition","duplicate_coordinate","source_formula"),audit)
    write_csv(out/"coverage.csv",tuple(coverage[0]),coverage)
    manifest=dict(source_kind="measured",doi=DOI,table="S1",species_basis="wet_mole_fraction",
        coordinate_basis="height_above_burner_mm",raw_file=raw.name,raw_sha256=sha(raw),
        supplied_archive_sha256=ARCHIVE_SHA,source_url="https://www.mdpi.com/article/10.3390/en16227489/s1",
        normalization_notes="Six pressure/phi worksheets, each three labeled H2 blocks; HAB in mm, T in K, reported species mole fractions including H2O (wet basis as described in article). A and labeled species columns are paired per original row; x, mm and T, K independent temperature columns. Preserve source numbers and original cell locators, exclude negative/fraction>1, outside-temperature-domain and formula-derived values; preserve repeated locations as separate observations with distinct cell locators. Blank cells missing, never zero-filled; explicit zero cells preserved. 368 K at HAB=0 is burner boundary assigned by authors. No shifts or fits.",
        normalized_sha256={k:sha(out/k) for k in ("cases.csv","temperature.csv","species.csv","source_exceptions.csv","coverage.csv")},
        source_temperature_rows=len(temp),source_species_cells=sum(counts.values()),included_species_cells=len(observations),
        dispositions=dict(counts),duplicate_coordinate_cells=sum(r["duplicate_coordinate"] for r in audit))
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return manifest

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    print(json.dumps(normalize(a.source,a.output),indent=2))
