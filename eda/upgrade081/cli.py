from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,json
from pathlib import Path
from .runtime import execute,CFD_DEFAULT
from .electrothermal import DEFAULT
from .maxwell_runtime import DEFAULT as EM_DEFAULT
from .tetra_runtime import DEFAULT as TET_DEFAULT
from ..upgrade082.mhd import DEFAULT as MHD_DEFAULT
from ..upgrade083.rf_runtime import DEFAULT as RF_DEFAULT

@_eda_instrument("upgrade081.cli.main")
def main(argv: '_EDAAny'=None) -> 'int':
    p=argparse.ArgumentParser(description="3D runtime electrothermal/CFD project")
    s=p.add_subparsers(dest="cmd",required=True)
    d=s.add_parser("template");d.add_argument("engine",choices=["electrothermal","cfd","maxwell","tetra_cfd","mhd","edge_rf"])
    q=s.add_parser("depth");q.add_argument("project",type=Path);q.add_argument("--levels",type=int,nargs=3,default=[1,2,3]);q.add_argument("--tolerance",type=float,default=.05)
    x=s.add_parser("export");x.add_argument("frame",type=Path);x.add_argument("output",type=Path);x.add_argument("--geometry",type=Path)
    r=s.add_parser("run");r.add_argument("project",type=Path);r.add_argument("output",type=Path)
    a=p.parse_args(argv)
    if a.cmd=="template":print(json.dumps({"engine":a.engine,"parameters":{"electrothermal":DEFAULT,"cfd":CFD_DEFAULT,"maxwell":EM_DEFAULT,"tetra_cfd":TET_DEFAULT,"mhd":MHD_DEFAULT,"edge_rf":RF_DEFAULT}[a.engine]},indent=2));return 0
    if a.cmd=="depth":
        from .depth import study
        project=json.loads(a.project.read_text())
        if project["engine"]!="electrothermal":raise ValueError("Depth gate currently covers electrothermal")
        r=study(project["parameters"],a.levels,a.tolerance);print(json.dumps(r,indent=2));return int(not r["released"])
    if a.cmd=="export":
        from .vtk import export
        ext,data=export(a.frame,a.geometry)
        if a.output.suffix!=ext:raise ValueError("Output extension must be "+ext)
        with a.output.open("xb") as f:f.write(data)
        return 0
    result=execute(json.loads(a.project.read_text()),a.output);print(json.dumps(result,indent=2));return int(result["status"]!="completed")
