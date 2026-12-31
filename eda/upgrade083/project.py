"""Integrated competitive-depth project entry point, sealed result evidence."""
from typing import Any as _EDAAny
import argparse
import base64
import hashlib
import json
from importlib import import_module
from pathlib import Path
from dataclasses import dataclass
from ..spec import require, clean
from ..architecture import OperationRegistry, invoke, run_cli
from ..observability import instrument
from . import sta, layout, spice, ams

@dataclass(frozen=True)
class LazyOperation:
    """Adapter keeps heavyweight optional physics imports lazy and allowlisted."""
    module: str
    attribute: str
    normalize: bool = False
    def __call__(self: 'LazyOperation', **parameters: '_EDAAny') -> '_EDAAny':
        target = getattr(import_module(self.module), self.attribute)
        out = invoke(target, parameters, self.attribute)
        return clean(out) if self.normalize else out

def _gds_layout(**q: '_EDAAny') -> '_EDAAny':
    require(set(q)=={"gds_base64","top","rules","terminals","schematic"},"GDS layout project")
    g=layout.read_gds(base64.b64decode(q["gds_base64"],validate=True),q["top"])
    return clean({"geometry":g,"verification":layout.check(g["shapes"],q["rules"],q["terminals"],q["schematic"])})

def _spice(**q: '_EDAAny') -> '_EDAAny':
    return spice.run(q)

def _clean_adapter(fn: '_EDAAny') -> '_EDAAny':
    def execute(**q: '_EDAAny') -> '_EDAAny':
        return clean(invoke(fn,q,fn.__name__))
    return execute

# Composition root: extension by registry entry rather than a conditional chain.
_ROUTES={
    **{f"depth{i}":LazyOperation(f"eda.upgrade{i:03}.project","execute") for i in range(86,94)},
    "coverage85":LazyOperation("eda.upgrade085.project","execute"),
    "sequential":LazyOperation("eda.upgrade084.sequential","close",True),
    "layout_spice":LazyOperation("eda.upgrade084.device_extract","simulate_layout",True),
    "device_lvs":LazyOperation("eda.upgrade084.device_extract","extract",True),
    "waveguide_ports":LazyOperation("eda.upgrade084.rf_ports","waveguide",True),
    "dipole":LazyOperation("eda.upgrade084.rf_ports","dipole",True),
    "radiation":LazyOperation("eda.upgrade084.rf_ports","radiation",True),
    "implementation":LazyOperation("eda.upgrade083.implementation","implement",True),
    "liberty":LazyOperation("eda.upgrade083.liberty","import_nldm"),
    "sta":_clean_adapter(sta.analyze),
    "sizing":_clean_adapter(sta.optimize),
    "gds_layout":_gds_layout,
    "layout":_clean_adapter(layout.check),
    "spice":_spice,
    "spice_corners":spice.corners,
    "ams":_clean_adapter(ams.simulate),
}
REGISTRY=OperationRegistry(_ROUTES)

@instrument("competitive_project_dispatch")
def dispatch(p: 'dict[_EDAAny, _EDAAny]', *, registry: '_EDAAny'=REGISTRY) -> '_EDAAny':
    require(type(p) is dict and set(p)=={"kind","parameters"},"Competitor depth schema")
    return registry.execute(p["kind"],p["parameters"])

@instrument("competitive_project_cli")
def main(argv: '_EDAAny'=None) -> 'int':
    a=argparse.ArgumentParser();a.add_argument("project",type=Path);a.add_argument("output",type=Path);v=a.parse_args(argv)
    raw=v.project.read_bytes();p=json.loads(raw);result=dispatch(p);v.output.mkdir(parents=True,exist_ok=False)
    (v.output/"project.json").write_bytes(raw);(v.output/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    (v.output/"manifest.json").write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in v.output.iterdir()},indent=2))
    print(json.dumps(result,allow_nan=False));return 0

if __name__=="__main__":
    raise SystemExit(run_cli(main))
