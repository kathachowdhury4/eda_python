"""Local deterministic CAD and simulation workflow command line."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,json
from pathlib import Path
from .runtime import restartable
from .brep import compare
from .export import vtk_cell_data

@_eda_instrument("upgrade092.cli.main")
def main(argv: '_EDAAny'=None) -> 'int':
    a=argparse.ArgumentParser(description=__doc__)
    modes=a.add_subparsers(dest='mode',required=True)
    r=modes.add_parser('run');r.add_argument('project',type=Path);r.add_argument('destination',type=Path);r.add_argument('--stop-after',type=int)
    c=modes.add_parser('cad');c.add_argument('project',type=Path);c.add_argument('destination',type=Path)
    v=modes.add_parser('vtk');v.add_argument('frame',type=Path);v.add_argument('output',type=Path)
    args=a.parse_args(argv)
    if args.mode=='vtk':
        with args.output.open('xb') as f:f.write(vtk_cell_data(args.frame))
        return 0
    doc=json.loads(args.project.read_text())
    if args.mode=='run':result=restartable(doc,args.destination,args.stop_after)
    else:
        result=compare(doc['shape'],doc['size'],doc['regions'],args.destination)
        (args.destination/'comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,allow_nan=False));return 0
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
