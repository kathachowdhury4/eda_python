"""Independent signed reference-data gate for all 18 actual executable families.

Run the native campaign first. Supply a separately signed reference manifest
and CSV-equivalent JSONL for each family. This gate does not make up golden
data and distinguishes independent-reference conformance from foundry signoff.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import argparse,base64,gzip,hashlib,json,math
from pathlib import Path
from .catalog import ALL_FAMILIES,OSDI_MODELS,device
from ..upgrade078.catalog import LIBRARY_SHA256
from ..signoff import canonical,safe_file
from ..family_grid import allocation_id
from ..spec import require

def digest(path: _EDAAny) -> _EDAAny:
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load(path: _EDAAny) -> _EDAAny:
    def unique(items: _EDAAny) -> dict[_EDAAny, _EDAAny]:
        result={}
        for key,value in items:
            require(key not in result,"Duplicate JSON key");result[key]=value
        return result
    return json.loads(path.read_text(),object_pairs_hook=unique,parse_constant=lambda s:(_ for _ in ()).throw(ValueError("Nonfinite JSON")))

def parse_row(line: _EDAAny) -> _EDAAny:
    def unique(items: _EDAAny) -> dict[_EDAAny, _EDAAny]:
        out={}
        for k,v in items:
            require(k not in out,"Duplicate row key");out[k]=v
        return out
    return json.loads(line,object_pairs_hook=unique,parse_constant=lambda s:(_ for _ in ()).throw(ValueError("Nonfinite row")))

def identity(family: _EDAAny) -> dict[str, _EDAAny]:
    d=device(family)
    return {"family_id":family,"release":d.release,"engine_sha256":LIBRARY_SHA256,"osdi_sha256":OSDI_MODELS[family].sha256 if family in OSDI_MODELS else None,"card_sha256":hashlib.sha256(d.card.encode()).hexdigest(),"instance":d.instance,"gate_range":list(d.gate_range),"drain_range":list(d.drain_range),"temperature_C":27.,"grid_shape":[100,100],"terminals":["g","d","s"]+(["b"] if d.fourth else [])}

def authenticate(manifest: _EDAAny,sig: _EDAAny,trust: _EDAAny,family: _EDAAny) -> None:
    fields={"schema","authority","organization","reference_method","reference_engine","reference_release","benchmark","reference_file","reference_sha256","rtol","atol_A"}
    require(set(manifest)==fields and manifest["schema"]=="eda.compact.independent-reference.v1","Reference manifest schema")
    require(manifest["benchmark"]==identity(family),"Reference benchmark identity mismatch")
    require(manifest["authority"] in trust,"Reference authority not trusted")
    entry=trust[manifest["authority"]]
    require(set(entry)=={"public_key","organization","allowed_families"} and manifest["organization"]==entry["organization"] and family in entry["allowed_families"],"Reference authority scope mismatch")
    require(manifest["reference_method"] in ("independent_simulator","independent_measurement"),"Independent reference method required")
    for k in ("organization","reference_engine","reference_release"):
        require(isinstance(manifest[k],str) and manifest[k].strip() and not any(s in manifest[k].lower() for s in ("ngspice","self-reference","synthetic","test-only","research-only")),"Reference identity must differ from tested engine")
    require(type(manifest["rtol"]) in (int,float) and 0<manifest["rtol"]<=.01 and type(manifest["atol_A"]) in (int,float) and 0<=manifest["atol_A"]<=1e-9,"Reference tolerance outside approved limit")
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    Ed25519PublicKey.from_public_bytes(base64.b64decode(entry["public_key"],validate=True)).verify(base64.b64decode(sig,validate=True),canonical(manifest))

def row_grade(actual: _EDAAny,expected: _EDAAny,rtol: _EDAAny,atol: _EDAAny,terminals: _EDAAny) -> tuple[_EDAAny, ...]:
    require(set(actual)==set(expected)==set(terminals),"All terminal currents required")
    ratios={}
    for k in terminals:
        a,b=actual[k],expected[k]
        require(type(a) in (int,float) and type(b) in (int,float) and math.isfinite(a) and math.isfinite(b),"Nonfinite reference/actual")
        limit=atol+rtol*abs(b);ratio=abs(a-b)/limit if limit else (0. if a==b else math.inf)
        ratios[k]=ratio
    ratio=max(ratios.values())
    return max(0.,100.-5*ratio),ratio<=1

def qualify(campaign_dir: _EDAAny,reference_root: _EDAAny,trust_path: _EDAAny,output: _EDAAny) -> dict[str, _EDAAny]:
    campaign_dir=Path(campaign_dir);reference_root=Path(reference_root);output=Path(output)
    summary=load(campaign_dir/"summary.json");trust=load(Path(trust_path))
    require(isinstance(trust,dict) and trust,"Explicit independent trust keys required")
    output.mkdir(parents=True,exist_ok=False)
    rows=[]
    for family in sorted(ALL_FAMILIES):
        status="missing_reference";passed=0;minimum=None;error=None
        try:
            family_dir=reference_root/family
            if not family_dir.is_dir():raise FileNotFoundError("No independent signed data supplied")
            require(not family_dir.is_symlink(),"Reference family symlink")
            manifest=load(safe_file(family_dir,"manifest.json"));sig=safe_file(family_dir,"signature.txt").read_text().strip()
            authenticate(manifest,sig,trust,family)
            ref=safe_file(family_dir,manifest["reference_file"])
            require(0<ref.stat().st_size<=64*1024*1024 and digest(ref)==manifest["reference_sha256"],"Reference artifact digest")
            campaign=[r for r in summary["rows"] if r["family"]==family and r.get("temperature_C")==27.]
            require(len(campaign)==1,"Expected unique 27 C family result")
            r=campaign[0];require(r["tested"]==r["passed"]==10000 and r["industry_qualified"] is False,"Native 10k conformance prerequisite")
            require(r["native_sha256"]==LIBRARY_SHA256 and r["osdi_sha256"]==identity(family)["osdi_sha256"] and r["release"]==identity(family)["release"],"Native release identity")
            actual_file=safe_file(campaign_dir,r["evidence"]);require(digest(actual_file)==r["sha256"],"Native evidence integrity")
            actual={}
            with gzip.open(actual_file,"rt") as stream:
                for line in stream:
                    v=parse_row(line);idx=tuple(v["index"]);require(len(idx)==2 and all(type(i) is int and 0<=i<100 for i in idx) and idx not in actual,"Native grid identity");actual[idx]=v["primary_A"]
            require(len(actual)==10000,"Native grid coverage")
            seen=set()
            with open(ref) as stream,open(output/(family+".jsonl"),"w") as audit:
                for line in stream:
                    v=parse_row(line);require(set(v)=={"index","expected_A"},"Reference row schema")
                    idx=tuple(v["index"]);require(len(idx)==2 and all(type(i) is int and 0<=i<100 for i in idx) and idx in actual and idx not in seen,"Reference grid coverage")
                    seen.add(idx);grade,ok=row_grade(actual[idx],v["expected_A"],manifest["rtol"],manifest["atol_A"],identity(family)["terminals"])
                    passed+=ok;minimum=grade if minimum is None else min(minimum,grade)
                    audit.write(json.dumps({"allocation_id":allocation_id(family,idx[0]*100+idx[1]+1),"index":idx,"grade":grade,"passed":ok},allow_nan=False)+"\n")
            require(len(seen)==10000,"Incomplete independent reference coverage")
            status="signed_independent_reference_conformance" if passed==10000 and minimum>=95 else "failed_reference"
        except Exception as exc:
            if not isinstance(exc,FileNotFoundError):status="rejected_or_partial"
            error=_eda_handled_error(exc)[:300]
        rows.append({"family":family,"status":status,"passed_complete_family":passed if status=="signed_independent_reference_conformance" else 0,"minimum_grade":minimum,"error":error,"foundry_signoff":False})
    report={"families":18,"reference_conforming_families":sum(r["status"]=="signed_independent_reference_conformance" for r in rows),"reference_conforming_points":sum(r["passed_complete_family"] for r in rows),"foundry_signoff":0,"rows":rows}
    (output/"summary.json").write_text(json.dumps(report,indent=2));return report

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("campaign");p.add_argument("reference_root");p.add_argument("trust");p.add_argument("output");a=p.parse_args();r=qualify(a.campaign,a.reference_root,a.trust,a.output);print(json.dumps(r,indent=2));raise SystemExit(r["reference_conforming_families"]!=18)
