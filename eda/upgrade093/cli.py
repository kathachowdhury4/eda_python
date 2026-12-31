from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,json
from pathlib import Path
from .workflow import run
from .mesh import mesh_step
import numpy as np

@_eda_instrument("upgrade093.cli.main")
def main(argv: '_EDAAny'=None) -> 'int':
    a=argparse.ArgumentParser(description="U093 conformal CAD meshing and FEM");m=a.add_subparsers(dest='command',required=True)
    p=m.add_parser('project');p.add_argument('file',type=Path);p.add_argument('output',type=Path)
    s=m.add_parser('step');s.add_argument('file',type=Path);s.add_argument('output',type=Path);s.add_argument('--size',type=float,required=True);s.add_argument('--order',type=int,choices=[1,2],default=2)
    b=m.add_parser('partition');b.add_argument('mesh',type=Path);b.add_argument('physics',type=Path);b.add_argument('output',type=Path);b.add_argument('--ranks',type=int,required=True)
    v=a.parse_args(argv)
    if v.command=='project':result=run(json.loads(v.file.read_text()),v.output)
    elif v.command=='partition':
        from .distributed_fem import prepare
        with np.load(v.mesh,allow_pickle=False) as f:mesh={k:f[k] for k in f.files}
        result=prepare(mesh,**json.loads(v.physics.read_text()),ranks=v.ranks,destination=v.output)
    else:
        data=mesh_step([(1,v.file)],v.size,v.order);v.output.mkdir(parents=True,exist_ok=False)
        np.savez_compressed(v.output/'mesh.npz',**{k:x for k,x in data.items() if isinstance(x,np.ndarray)})
        result=data['metrics'];(v.output/'report.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,allow_nan=False));return 0
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
