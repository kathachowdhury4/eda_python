"""Independent reference gate for historical 382-family exact-output evidence,
plus native family coverage from the signed 18-family gate. Revised bindings
are deliberately not represented as original-profile qualification.
Exact hashes are intentionally stricter than tolerance comparisons; outputs
with different rounding require fresh numerical comparison by an authority.
Operator-provisioned trust file, never accept keys from reference bundles.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import base64,gzip,json,hashlib,collections
from pathlib import Path
from ..spec import require
from ..signoff import canonical,safe_file,file_digest
from .pdk import load
from ..family_grid import all_families,allocation_id
from ..upgrade079.catalog import ALL_FAMILIES
from ..upgrade076.binding import bindings

def historical(fid: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from finalize_upgrade061 import provenance,data_rows,ROOT
    from ..upgrade054.reference import KERNELS as EXT
    v=provenance()[fid];accepted={}
    paths=[ROOT/f"upgrade{v:03d}"/"campaign"/fid]
    if fid in EXT:paths.append(ROOT/"upgrade054"/"campaign"/fid)
    if fid in ("D01-F06","D02-F03"):paths.append(ROOT/"upgrade065"/"campaign"/fid)
    for path in paths:
        for r in data_rows(path):
            if r["status"]!="passed":continue
            s=r["slot"];require(s not in accepted and r["id"]==allocation_id(fid,s) and r["grade"]>=95 and all(r["physical_checks"].values()),"Local exact proof")
            accepted[s]={"allocation_id":r["id"],"input_hash":r["input_hash"],"actual_sha256":r["actual_sha256"],"solver_output_sha256":r["solver_output_sha256"]}
    return accepted
def compare_family(root: '_EDAAny',trust: '_EDAAny',fid: '_EDAAny',actual: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    root=Path(root);m=load(safe_file(root,"manifest.json"))
    require(set(m)=={"schema","family","authority","organization","method","engine","engine_release","file","sha256","count","output_canonicalization"} and m["schema"]=="eda.independent.exact-output.v1" and m["family"]==fid,"Independent reference manifest")
    require(m["method"] in ("independent_simulator","independent_measurement") and m["output_canonicalization"]=="eda-canonical-full-and-observed-output-sha256-v1" and all(isinstance(m[k],str) and m[k].strip() for k in ("engine","engine_release","organization")),"Reference method and identity")
    require(m["authority"] in trust,"Untrusted external authority");t=trust[m["authority"]]
    require(set(t)=={"organization","public_key","allowed_families"} and t["organization"]==m["organization"] and fid in t["allowed_families"],"External authority scope")
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    Ed25519PublicKey.from_public_bytes(base64.b64decode(t["public_key"],validate=True)).verify(base64.b64decode(safe_file(root,"signature.txt").read_text().strip(),validate=True),canonical(m))
    p=safe_file(root,m["file"]);require(p.stat().st_size<=32*1024*1024 and file_digest(p)==m["sha256"],"Reference digest or size")
    a=historical(fid) if actual is None else actual;seen=set();passed=0
    # rows use slot IDs explicitly, no array position assumptions.
    with p.open() as stream:
        for line in stream:
            require(len(line)<=4096,"Reference row size")
            r=json.loads(line);require(set(r)=={"slot","allocation_id","input_hash","expected_sha256","expected_solver_output_sha256"} and type(r["slot"]) is int and r["slot"] in a and r["slot"] not in seen,"Reference allocation coverage")
            s=r["slot"];v=a[s];require(r["allocation_id"]==v["allocation_id"] and r["input_hash"]==v["input_hash"],"Input binding drift")
            seen.add(s);passed+=int(r["expected_sha256"]==v["actual_sha256"] and r["expected_solver_output_sha256"]==v["solver_output_sha256"])
    require(len(seen)==m["count"],"Reference row count")
    return {"family":fid,"tested":len(seen),"passed":passed,"exact_local":len(a),"complete_exact":len(seen)==passed==len(a),"revised_or_missing_original":10000-len(a),"minimum_grade":(100. if passed==len(seen) else 0.) if seen else None}
def coverage(reference_root: '_EDAAny',trust_path: '_EDAAny',native_reference_root: '_EDAAny'=None,native_trust_path: '_EDAAny'=None,native_output: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    root=Path(reference_root);trust=load(trust_path);rows=[]
    for fid in sorted(set(all_families())-ALL_FAMILIES):
        try:r=compare_family(root/fid,trust,fid)
        except Exception as e:r={"family":fid,"tested":0,"passed":0,"complete_exact":False,"error":_eda_handled_error(e)[:200]}
        rows.append(r)
    native=0
    if native_reference_root is not None:
        require(native_trust_path and native_output,"Native external intake configuration")
        from ..upgrade079.qualification import qualify
        n=qualify(Path("reports/upgrade079/dc180k"),native_reference_root,native_trust_path,native_output)
        native_result=n
    else:native_result=None
    total=sum(r["passed"] for r in rows)
    if native_result:
        native_rows=native_result.get("rows",[])
        for r in native_rows:
            if r.get("status")=="signed_independent_reference_conformance":native+=r.get("passed_complete_family",0)
    return {"target_original_allocations":4000000,"historical_signed_exact_passed":total,"native_signed_passed":native,"qualified_original_allocations":total+native,"remaining_original_allocations":4000000-total-native,"fully_qualified":total+native==4000000,"rows":rows,"native":native_result,"scope":"signed exact-output digest comparisons and native numerical reference gate; never grants foundry certification"}

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("reference_root");p.add_argument("trust_path");p.add_argument("output");p.add_argument("--native-reference-root");p.add_argument("--native-trust-path");p.add_argument("--native-output");a=p.parse_args()
    report=coverage(a.reference_root,a.trust_path,a.native_reference_root,a.native_trust_path,a.native_output);Path(a.output).write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k not in ("rows","native")}))
