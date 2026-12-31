"""Operator-only signed process-kit intake, with externally provisioned trust.
No bundled keys, no process certification issued by software."""
from typing import Any as _EDAAny
import base64,json,hashlib
from pathlib import Path
from ..spec import require
from ..signoff import canonical,safe_file,file_digest,assess,TrustPolicy
def load(path: '_EDAAny') -> '_EDAAny':
    def unique(pairs: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        d={}
        for k,v in pairs:require(k not in d,"Duplicate JSON key");d[k]=v
        return d
    return json.loads(Path(path).read_text(),object_pairs_hook=unique,parse_constant=lambda s:(_ for _ in ()).throw(ValueError("Nonfinite JSON")))
def verify(root: '_EDAAny',policy_path: '_EDAAny') -> 'dict[str, _EDAAny]':
    root=Path(root);trust=load(policy_path);m=load(safe_file(root,"pdk_manifest.json"))
    require(set(m)=={"schema","authority","organization","process","revision","artifacts"} and m["schema"]=="eda.pdk.v1","PDK manifest")
    require(m["authority"] in trust and trust[m["authority"]]["organization"]==m["organization"],"Untrusted PDK issuer")
    entry=trust[m["authority"]];require(set(entry)=={"organization","public_key","approved_processes"} and m["process"] in entry["approved_processes"],"PDK process authority")
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    Ed25519PublicKey.from_public_bytes(base64.b64decode(entry["public_key"],validate=True)).verify(base64.b64decode(safe_file(root,"signature.txt").read_text().strip(),validate=True),canonical(m))
    roles={"technology","drc","lvs","models","liberty","pex","corners"};seen=set();paths=set();require(7<=len(m["artifacts"])<=2000,"PDK artifact coverage")
    for a in m["artifacts"]:
        require(set(a)=={"role","path","sha256"} and a["role"] in roles and a["path"] not in paths,"PDK artifact role/path");paths.add(a["path"]);seen.add(a["role"])
        require(file_digest(safe_file(root,a["path"]))==a["sha256"],"PDK digest mismatch")
    require(seen==roles,"Mandatory PDK content missing")
    return {"status":"authenticated_pdk_package","process":m["process"],"revision":m["revision"],"manifest_sha256":hashlib.sha256(canonical(m)).hexdigest(),"roles":sorted(seen),"authority":m["authority"],"foundry_certification_issued":False}

def signed_layout(root: '_EDAAny',policy_path: '_EDAAny',design_path: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Execute supported typed process deck after full authentication.
    Proprietary executable decks are explicitly not interpreted."""
    from .device_extract import extract
    root=Path(root);identity=verify(root,policy_path);m=load(safe_file(root,"pdk_manifest.json"))
    def role(k: '_EDAAny') -> '_EDAAny':
        entries=[a for a in m["artifacts"] if a["role"]==k];require(len(entries)==1,"One executable typed artifact per role")
        return load(safe_file(root,entries[0]["path"]))
    tech=role("technology");drc=role("drc");lvs=role("lvs")
    require(set(tech)=={"schema","layers","dbu_m"} and tech["schema"]=="eda.planar-mos.technology.v1","Unsupported technology deck")
    require(set(drc)=={"schema","gate_extension","contact_enclosure","minimum_channel","minimum_width","gate_spacing","metal_spacing"} and drc["schema"]=="eda.planar-mos.drc.v1","Unsupported DRC deck")
    require(lvs=={"schema":"eda.planar-mos.lvs.v1","source_drain_symmetric":True},"Unsupported LVS deck")
    design=load(design_path);require(set(design)=={"shapes","ports","schematic"},"Typed design")
    process={k:v for m in (tech,drc) for k,v in m.items() if k!="schema"}
    r=extract(**design,process=process)
    return {"pdk":identity,"design_sha256":file_digest(Path(design_path)),"verification":r,"foundry_signoff_issued":False,"scope":"authenticated process identity and execution of supported typed planar research rules; separate foundry authority reports required"}
if __name__=="__main__":
    import argparse
    a=argparse.ArgumentParser();a.add_argument("root");a.add_argument("trust");a.add_argument("--design");a.add_argument("--output");v=a.parse_args()
    r=signed_layout(v.root,v.trust,v.design) if v.design else verify(v.root,v.trust)
    raw=json.dumps(r,indent=2,allow_nan=False)
    if v.output:Path(v.output).write_text(raw)
    print(raw)
