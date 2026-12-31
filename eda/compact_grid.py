"""Versioned compact-device configuration bundles for the 18 exact-family gaps.

The engine accepts only explicit local data, with a caller-pinned bundle digest,
equation source digest, release identity, and per-slot independent references.
No claim of model authenticity follows from a hash or successful comparison.
Unprovided configurations remain blocked. No network access or dynamic imports.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import hashlib,json,math
from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
from .compact_equations import EquationDeckBackend
from .compact_provider import CompactProviderRegistry,KnownReference,BLOCKED_FAMILIES
from .catalog import hash_value
from .spec import require,finite_tree
from .errors import UnsupportedError,ValidationError
from .observability import instrument
from .patterns import OUTPUT_PIPELINE

MAX_BUNDLE_BYTES=64*1024*1024

@dataclass(frozen=True)
class SlotReference:
    slot:int
    reference:KnownReference
    reference_hash:str

class CompactGridBundle:
    """Immutable-by-interface, validated indexed bundle for one family/release."""
    def __init__(self: CompactGridBundle,payload: _EDAAny,approved_bundle_digest: _EDAAny) -> None:
        require(isinstance(payload,dict) and set(payload)=={"schema_version","deck","approved_deck_digest","source","fixtures"},"Compact bundle schema")
        require(payload["schema_version"]==1,"Compact bundle schema version")
        require(isinstance(approved_bundle_digest,str) and len(approved_bundle_digest)==64,"Pinned bundle SHA256 required")
        data=json.dumps(payload,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
        require(len(data)<=MAX_BUNDLE_BYTES,"Compact bundle resource budget")
        self.bundle_digest=hashlib.sha256(data).hexdigest()
        require(self.bundle_digest==approved_bundle_digest,"Compact bundle digest mismatch")
        payload=deepcopy(payload)
        self._backend=EquationDeckBackend(payload["deck"])
        self.family_id=self._backend.family_id;self.version=self._backend.implementation_version
        require(self.family_id in BLOCKED_FAMILIES and self._backend.source_digest==payload["approved_deck_digest"],"Pinned equation deck digest mismatch")
        source=payload["source"]
        require(isinstance(source,dict) and set(source)=={"publisher","release","license","locator"} and
                all(isinstance(x,str) and 0<len(x.strip())<=2000 for x in source.values()),"Equation source provenance")
        self._source=source
        rows=payload["fixtures"]
        require(isinstance(rows,list) and 3<=len(rows)<=10000,"Three to 10,000 distinct compact fixtures required")
        self._slots={};seen=set()
        for row in rows:
            require(isinstance(row,dict) and set(row)=={"slot","parameters","expected","reference_source","rtol","atol"},"Compact reference row schema")
            slot=row["slot"]
            require(type(slot)is int and 1<=slot<=10000 and slot not in self._slots,"Unique allocated compact slot")
            p=row["parameters"];e=row["expected"];ref=row["reference_source"]
            finite_tree(p);finite_tree(e)
            require(isinstance(p,dict) and set(p)==set(self._backend.parameters),"Complete compact parameters")
            for k,val in p.items():self._backend.parameters[k].validate(val)
            require(isinstance(e,dict) and bool(e) and set(e)<=set(self._backend.outputs) and
                    all(type(x) in (float,int) and math.isfinite(x) for x in e.values()),"Reference output metrics")
            require(isinstance(ref,str) and 0<len(ref.strip())<=2000,"Independent reference provenance required")
            rt,at=row["rtol"],row["atol"]
            require(type(rt) in (int,float) and type(at) in (int,float) and 0<rt<=.01 and 0<=at<=1e-6,"Reference tolerance budget")
            h=hash_value(p);require(h not in seen,"Duplicate compact operating point");seen.add(h)
            self._slots[slot]=SlotReference(slot,KnownReference(p,e,ref,rt,at),hash_value(row))
        # A bounded admission check, not a replacement for per-slot validation.
        picks=[self._slots[x].reference for x in sorted(self._slots)[:3]]
        self._registry=CompactProviderRegistry()
        self._registry.register(self._backend,picks,payload["approved_deck_digest"])

    @classmethod
    def load(cls: type[CompactGridBundle],path: _EDAAny,approved_bundle_digest: _EDAAny) -> _EDAAny:
        p=Path(path)
        require(p.is_file() and p.stat().st_size<=MAX_BUNDLE_BYTES,"Local bundle file or size")
        def pairs(items: _EDAAny) -> dict[_EDAAny, _EDAAny]:
            out={}
            for key,value in items:
                require(key not in out,"Duplicate JSON field");out[key]=value
            return out
        try:
            with p.open("rb") as reader:
                raw=reader.read(MAX_BUNDLE_BYTES+1)
            require(len(raw)<=MAX_BUNDLE_BYTES,"Compact bundle size")
            data=json.loads(raw,object_pairs_hook=pairs,parse_constant=lambda _:(_ for _ in ()).throw(ValidationError("Nonfinite bundle number")))
        except (OSError,json.JSONDecodeError,UnicodeError) as exc:raise ValidationError("Invalid compact bundle") from exc
        return cls(data,approved_bundle_digest)

    def inventory(self: CompactGridBundle) -> dict[str, _EDAAny]:
        return {"family_id":self.family_id,"version":self.version,"bundle_digest":self.bundle_digest,
                "deck_digest":self._backend.source_digest,"source":deepcopy(self._source),"fixture_slots":len(self._slots),
                "missing_slots":10000-len(self._slots),"qualification":"supplied_reference_not_independent_certification"}

    def configuration(self: CompactGridBundle,slot: _EDAAny) -> dict[_EDAAny, _EDAAny]:
        from .family_grid import metadata
        base=metadata(self.family_id,slot);row=self._slots.get(slot)
        if row is None:return {**base,"status":"blocked_missing_reference_slot","parameters":None,"expected":None}
        r=row.reference
        return {**base,"status":"provided_exact_deck_candidate","parameters":deepcopy(r.parameters),
                "expected":deepcopy(dict(r.expected)),"input_hash":hash_value(r.parameters),"reference_hash":row.reference_hash,
                "reference_source":r.source,"bundle_digest":self.bundle_digest,"provider_version":self.version,
                "rtol":r.rtol,"atol":r.atol}

    @instrument("compact_grid_solve")
    def solve(self: CompactGridBundle,slot: _EDAAny) -> dict[str, _EDAAny]:
        cfg=self.configuration(slot)
        if cfg["parameters"] is None:raise UnsupportedError("No explicit reference for compact allocation")
        out=OUTPUT_PIPELINE.validate(self._registry.evaluate(self.family_id,cfg["parameters"]))
        return {"configuration":cfg,"execution_kind":"user_supplied_versioned_deck","result":out,"output_hash":hash_value(out)}

    @instrument("compact_grid_validate")
    def validate(self: CompactGridBundle,slot: _EDAAny) -> dict[str, _EDAAny]:
        cfg=self.configuration(slot)
        if cfg["parameters"] is None:return {"id":cfg["id"],"passed":None,"status":cfg["status"],"qualification":"not_qualified"}
        run=self.solve(slot);metrics=run["result"]["metrics"];checks={}
        for k,e in cfg["expected"].items():
            a=metrics.get(k);numeric=type(a) in (int,float) and math.isfinite(a)
            ok=numeric and math.isclose(a,e,rel_tol=cfg["rtol"],abs_tol=cfg["atol"])
            checks[k]=grade_check(a,e,ok)
        return {"id":cfg["id"],"family_id":self.family_id,"input_hash":cfg["input_hash"],"output_hash":run["output_hash"],
                "reference_hash":cfg["reference_hash"],"bundle_digest":self.bundle_digest,"checks":checks,
                "passed":all(x["passed"] for x in checks.values()),"grade":grade_checks(checks),"minimum_grade_required":MIN_REFERENCE_GRADE,"qualification":"supplied_reference_not_independent_certification"}

@_eda_instrument("compact_grid.main")
def main(argv: _EDAAny=None) -> int:
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("bundle");p.add_argument("approved_digest")
    p.add_argument("operation",choices=("inventory","configuration","solve","validate"));p.add_argument("--slot",type=int)
    a=p.parse_args(argv);bundle=CompactGridBundle.load(a.bundle,a.approved_digest)
    if a.operation=="inventory":out=bundle.inventory()
    else:
        require(a.slot is not None,"Slot required");out=getattr(bundle,a.operation)(a.slot)
    print(json.dumps(out,indent=2,allow_nan=False))
    return int(a.operation=="validate" and out["passed"] is not True)

if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
