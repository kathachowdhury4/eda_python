"""Strict, authority-signed exact compact-model release intake.

The signed manifest and locally trusted allowlist are explicit inputs. A
successful admission proves integrity and authorization against that local
policy, not foundry certification. Missing equation sources, model-card
artifacts or reference evidence fail closed. Research models are never admitted.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
from typing import Mapping
import base64,hashlib,json
from .spec import require
from .signoff import canonical,safe_file,file_digest,HEX
from .compact_provider import BLOCKED_FAMILIES
from .compact_grid import CompactGridBundle,MAX_BUNDLE_BYTES
from .errors import ValidationError
from .observability import instrument

MAX_ARTIFACT_BYTES=128*1024*1024
@dataclass(frozen=True)
class ReleaseTrust:
    """Locally configured keys/allowlist; never inferred from the manifest."""
    keys:Mapping[str,bytes]
    permitted:frozenset[tuple[str,str,str]]
    def __post_init__(self: ReleaseTrust) -> None:
        keys=dict(self.keys)
        require(keys and all(isinstance(k,str) and k and isinstance(v,bytes) and len(v)==32 for k,v in keys.items()),
                "Trusted authority public keys required")
        require(all(isinstance(x,tuple) and len(x)==3 and x[0] in BLOCKED_FAMILIES and
                    isinstance(x[1],str) and bool(x[1]) and isinstance(x[2],str) and HEX.fullmatch(x[2]) for x in self.permitted),
                "Explicit permitted family/release/deck digest")
        object.__setattr__(self,"keys",MappingProxyType(keys))
        object.__setattr__(self,"permitted",frozenset(self.permitted))

def _artifact(root: _EDAAny,row: _EDAAny) -> _EDAAny:
    require(isinstance(row,dict) and set(row)=={"path","sha256"} and isinstance(row["sha256"],str)
            and HEX.fullmatch(row["sha256"]) is not None,"Signed release artifact record")
    p=safe_file(root,row["path"])
    require(0<p.stat().st_size<=MAX_ARTIFACT_BYTES,"Release artifact size")
    require(file_digest(p)==row["sha256"],"Release artifact digest mismatch")
    return p

@instrument("compact_release_admit")
def admit(root: _EDAAny,manifest: _EDAAny,signature_b64: _EDAAny,trust: _EDAAny) -> tuple[_EDAAny, ...]:
    require(isinstance(trust,ReleaseTrust),"Explicit local trust policy required")
    keys={"schema","authority","family_id","release","deck_sha256","bundle_digest",
          "equation_source","model_card","reference_source","bundle","license_id"}
    require(isinstance(manifest,dict) and set(manifest)==keys and manifest["schema"]=="eda.compact.release.v1","Release metadata schema")
    authority=manifest["authority"];family=manifest["family_id"];release=manifest["release"]
    require(authority in trust.keys,"Untrusted release signer")
    require((family,release,manifest["deck_sha256"]) in trust.permitted,"Exact release not locally allowed")
    require(all(isinstance(manifest[k],str) and manifest[k].strip() for k in ("license_id","release")),"Release and license identity")
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    from cryptography.exceptions import InvalidSignature
    try:Ed25519PublicKey.from_public_bytes(trust.keys[authority]).verify(base64.b64decode(signature_b64,validate=True),canonical(manifest))
    except (InvalidSignature,ValueError,TypeError) as exc:raise ValidationError("Invalid release manifest signature") from exc
    path={k:_artifact(Path(root),manifest[k]) for k in ("equation_source","model_card","reference_source","bundle")}
    require(len({v.resolve() for v in path.values()})==4,"Separate source, model-card, reference and bundle artifacts required")
    require(path["bundle"].stat().st_size<=MAX_BUNDLE_BYTES,"Bundle size budget")
    bundle=CompactGridBundle.load(path["bundle"],manifest["bundle_digest"])
    inv=bundle.inventory()
    require(inv["family_id"]==family and inv["version"]==release and inv["deck_digest"]==manifest["deck_sha256"],"Signed release identity mismatch")
    labels=" ".join(str(v) for v in (release,inv["source"],manifest["license_id"])).lower()
    require(not any(word in labels for word in ("test-only","test_only","synthetic-test","rcd-native","research-only","research_only")),"Research/test fixture cannot be admitted as exact")
    require(inv["source"]["release"]==release and inv["source"]["license"]==manifest["license_id"],"Source release/license metadata mismatch")
    return bundle,{"family_id":family,"release":release,"authority":authority,"fixture_slots":inv["fixture_slots"],
                   "missing_slots":inv["missing_slots"],"bundle_digest":inv["bundle_digest"],
                   "manifest_sha256":hashlib.sha256(canonical(manifest)).hexdigest(),
                   "authentication":"locally_trusted_authority_signature_and_artifact_integrity",
                   "qualification":"external_release_admitted_not_independently_certified"}

@instrument("compact_release_validate")
def validate_admitted(root: _EDAAny,manifest: _EDAAny,signature_b64: _EDAAny,trust: _EDAAny) -> dict[_EDAAny, _EDAAny]:
    bundle,receipt=admit(root,manifest,signature_b64,trust)
    results=[]
    for slot in range(1,10001):
        row=bundle.validate(slot)
        if row["passed"] is not None:results.append(row)
    passes=sum(x["passed"] is True for x in results)
    return {**receipt,"validated":len(results),"passed":passes,"failed":len(results)-passes,
            "all_10000_supplied_references_passed":passes==10000 and receipt["missing_slots"]==0,
            "results":results,"automatic_global_qualification":False}

@_eda_instrument("compact_release.main")
def main(argv: _EDAAny=None) -> int:
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("manifest");p.add_argument("signature");p.add_argument("trust")
    p.add_argument("--validate-all",action="store_true");p.add_argument("--output")
    a=p.parse_args(argv);manifest=Path(a.manifest)
    policy=json.loads(Path(a.trust).read_text())
    trust=ReleaseTrust({k:base64.b64decode(v,validate=True) for k,v in policy["keys"].items()},frozenset(tuple(x) for x in policy["permitted"]))
    args=(manifest.parent,json.loads(manifest.read_text()),Path(a.signature).read_text().strip(),trust)
    out=validate_admitted(*args) if a.validate_all else admit(*args)[1]
    serialized=json.dumps(out,indent=2,allow_nan=False)
    if a.output:Path(a.output).write_text(serialized)
    else:print(serialized)
    return int(a.validate_all and not out["all_10000_supplied_references_passed"])
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
