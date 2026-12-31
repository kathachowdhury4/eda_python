"""Foundry evidence intake and fail-closed signoff gate.
No synthetic signoff: only authority-signed evidence from an explicitly trusted key.
The local gate verifies integrity and completeness, not the physical truth of external results.
"""
from typing import Any as _EDAAny
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping
import base64, hashlib, json, logging, re

from .spec import require
from .errors import ValidationError

LOG = logging.getLogger(__name__)
REQUIRED_CHECKS = frozenset({"DRC","LVS","ERC","ANTENNA","PEX","STA_SETUP","STA_HOLD","EM","IR_DROP","THERMAL","DFT","MODEL_CARD_REGRESSION"})
HEX=re.compile(r"^[0-9a-f]{64}$")

def _digest(data:bytes)->str:return hashlib.sha256(data).hexdigest()
def canonical(payload: '_EDAAny') -> '_EDAAny':return json.dumps(payload,sort_keys=True,separators=(",",":"),allow_nan=False,ensure_ascii=True).encode()
def file_digest(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for c in iter(lambda:f.read(1024*1024),b""):h.update(c)
    return h.hexdigest()
def safe_file(root:Path,name:str)->Path:
    require(isinstance(name,str) and len(name)<=512 and not Path(name).is_absolute() and ".." not in Path(name).parts,"Invalid evidence path")
    p=root/name
    require(p.is_file() and p.resolve().is_relative_to(root.resolve()) and not p.is_symlink(),"Missing or unsafe evidence artifact")
    return p

@dataclass(frozen=True)
class TrustPolicy:
    authorized_keys: Mapping[str,bytes]   # explicit local authority public keys, not supplied by evidence bundle
    approved_pdk_hashes: frozenset[str]
    required_checks: frozenset[str]=REQUIRED_CHECKS
    def __post_init__(self: 'TrustPolicy') -> None:
        require(set(self.required_checks)>=REQUIRED_CHECKS,"Cannot weaken mandatory checks")
        require(all(HEX.fullmatch(s) for s in self.approved_pdk_hashes),"Malformed PDK approval hashes")

def assess(root:Path,payload:dict,signature_b64:str,policy:TrustPolicy)->dict:
    """Return eligibility only if every signed check is present and linked to
    the exact same design/PDK and artifacts; never use an evidence-supplied key."""
    errors=[]
    try:
        require(type(payload) is dict and set(payload)=={"schema","authority","pdk","design","reviewer","toolchain","checks"},"Incorrect signoff manifest")
        require(payload["schema"]=="eda.foundry.evidence.v1","Unknown signoff schema")
        authority=payload["authority"];require(authority in policy.authorized_keys,"No trusted foundry/independent authority")
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
        from cryptography.exceptions import InvalidSignature
        try:Ed25519PublicKey.from_public_bytes(policy.authorized_keys[authority]).verify(base64.b64decode(signature_b64,validate=True),canonical(payload))
        except (ValueError,InvalidSignature,TypeError) as exc:raise ValidationError("Invalid evidence signature") from exc
        require(isinstance(payload["reviewer"],str) and bool(payload["reviewer"].strip()),"Missing independent reviewer")
        require(isinstance(payload["toolchain"],dict) and bool(payload["toolchain"]) and all(isinstance(k,str) and isinstance(v,str) and k and v for k,v in payload["toolchain"].items()),"Versioned toolchain required")
        artifacts={}
        for key in ("pdk","design"):
            rec=payload[key];require(type(rec) is dict and set(rec)=={"path","sha256","version"} and bool(rec["version"]),"Artifact identity missing")
            require(HEX.fullmatch(rec["sha256"]) is not None,"Invalid artifact digest")
            require(file_digest(safe_file(root,rec["path"]))==rec["sha256"],"Artifact digest mismatch")
            artifacts[key]=rec["sha256"]
        require(artifacts["pdk"] in policy.approved_pdk_hashes,"PDK revision is not locally approved")
        rows=payload["checks"];require(type(rows) is list and 1<=len(rows)<=500,"Check list budget")
        seen=set()
        for r in rows:
            require(type(r) is dict and set(r)=={"check","status","pdk_sha256","design_sha256","tool","version","path","sha256"},"Check contract")
            require(r["check"] not in seen,"Duplicate signoff check");seen.add(r["check"])
            require(r["status"]=="passed" and r["pdk_sha256"]==artifacts["pdk"] and r["design_sha256"]==artifacts["design"],"Failed/stale design evidence")
            require(r["tool"] in payload["toolchain"] and payload["toolchain"][r["tool"]]==r["version"],"Unlisted or mismatched tool version")
            require(file_digest(safe_file(root,r["path"]))==r["sha256"],"Check artifact digest mismatch")
        require(policy.required_checks<=seen,"Mandatory verification reports missing")
        return {"status":"authority_evidence_eligible","manifest_sha256":_digest(canonical(payload)),"authority":authority,"verified_checks":sorted(seen),"foundry_signoff_issued_by_platform":False,"errors":[]}
    except (ValueError,KeyError,TypeError,OSError,AttributeError) as exc:
        LOG.info("Foundry evidence held: %s",type(exc).__name__)
        errors.append(str(exc)[:200])
    return {"status":"blocked_missing_or_invalid_evidence","foundry_signoff_issued_by_platform":False,"errors":errors}
