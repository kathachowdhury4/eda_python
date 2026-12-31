"""Re-audit four million distinct allocation IDs without double-counting
revised bindings, research surrogates, exact native integration, or corners.
Historical numeric runs are re-audited, not re-executed by this command.
"""
from typing import Any as _EDAAny
import concurrent.futures,gzip,json,math,hashlib,time
from pathlib import Path
from ..spec import require
from ..upgrade076.binding import bindings
from ..upgrade079.catalog import ALL_FAMILIES
from ..upgrade079.audit import audit
from ..family_grid import all_families
from ..catalog import hash_value

def family(job: '_EDAAny') -> 'dict[str, _EDAAny]':
    # Existing checkpoint audit parses every record and verifies each chunk hash,
    # ID, uniqueness, minimum numerical grade and physical predicates.
    from finalize_upgrade061 import audit_one,data_rows,ROOT
    from ..upgrade054.reference import KERNELS as EXT
    fid,v=job;r=audit_one(job)
    require(r["attempted"]==10000 and not r["issues"],"Canonical family record integrity")
    old=set();missing=set();hashes=set()
    def add(path: '_EDAAny',overlay: 'bool'=False) -> None:
        for x in data_rows(path):
            slot=x["slot"]
            if x["status"]=="passed":
                require(slot not in old and x["input_hash"] not in hashes,"Duplicate canonical point")
                old.add(slot);missing.discard(slot);hashes.add(x["input_hash"])
            elif not overlay:missing.add(slot)
    add(ROOT/f'upgrade{v:03d}'/'campaign'/fid)
    if fid in EXT:add(ROOT/'upgrade054'/'campaign'/fid,True)
    if fid in ('D01-F06','D02-F03'):add(ROOT/'upgrade065'/'campaign'/fid,True)
    require(len(old)==r["exact_passed"] and len(missing)+len(old)==10000,"Original ledger coverage")
    revised=bindings(fid) if missing else {}
    require(set(revised)==missing,"Revised binding ID coverage")
    min_revised=None
    for slot,entry in revised.items():
        require(entry["input_hash"] not in hashes and entry["grade"]>=95 and entry["binding_revision"]=="U076","Revised point unique and qualified internally")
        hashes.add(entry["input_hash"]);min_revised=entry["grade"] if min_revised is None else min(min_revised,entry["grade"])
    return {"family_id":fid,"historical":len(old),"revised":len(revised),"native":0,"minimum_internal_grade":min(r["min_grade"],min_revised if min_revised is not None else 100),"external_qualified":0}
def run(root: '_EDAAny',output: '_EDAAny',workers: 'int'=6) -> 'dict[str, _EDAAny]':
    from finalize_upgrade061 import provenance
    start=time.monotonic();root=Path(root);output=Path(output)
    # The historical audit's source paths are project-relative.
    require(root.resolve()==Path("reports").resolve(),"Run from EDA project directory")
    jobs=sorted(provenance().items());require(len(jobs)==382 and not (set(dict(jobs))&ALL_FAMILIES),"Disjoint historical/native families")
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[]
        for i,r in enumerate(pool.map(family,jobs),1):
            rows.append(r)
            if i%25==0:print("Audited historical family ledgers",i,flush=True)
    native=audit(root/"upgrade079");summary=json.loads((root/"upgrade079/dc180k/summary.json").read_text())
    for r in summary["rows"]:
        rows.append({"family_id":r["family"],"historical":0,"revised":0,"native":r["passed"],"minimum_internal_grade":r["minimum_integration_grade"],"external_qualified":0})
    require({r["family_id"] for r in rows}==set(all_families()) and len(rows)==400 and all(r["historical"]+r["revised"]+r["native"]==10000 for r in rows),"Four-million distinct coverage")
    report={"families":len(rows),"historical_exact":sum(r["historical"] for r in rows),"revised_planning_bindings":sum(r["revised"] for r in rows),"native_upstream_integration":sum(r["native"] for r in rows),"total_distinct_scoped_points":sum(r["historical"]+r["revised"]+r["native"] for r in rows),"minimum_internal_grade":min(r["minimum_internal_grade"] for r in rows),"native_additional_corner_dynamic":native,"external_industry_qualified":0,"foundry_signed":0,"elapsed_s":time.monotonic()-start,"scope":"Record-level re-audit of prior actual runs; 19,755 revised substitutes not original profiles; native conformance same-engine, not independent; no new 4M solver execution","rows":sorted(rows,key=lambda r:r["family_id"])}
    output.write_text(json.dumps(report,indent=2));return report
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("output");p.add_argument("--workers",type=int,default=6);a=p.parse_args();r=run("reports",a.output,a.workers);print(json.dumps({k:v for k,v in r.items() if k!="rows"},indent=2))
