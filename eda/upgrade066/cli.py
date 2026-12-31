from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,json,pathlib
from .compiler import compile_project,export_project,check_manifest
@_eda_instrument("upgrade066.cli.main")
def main(argv: '_EDAAny'=None) -> 'int':
    p=argparse.ArgumentParser(description="EDA bounded hardware compiler")
    sub=p.add_subparsers(dest='command',required=True)
    c=sub.add_parser('compile');c.add_argument('source',type=pathlib.Path);c.add_argument('--language',choices=('python','cpp'),default='python');c.add_argument('--output',type=pathlib.Path);c.add_argument('--require-proof',action='store_true');c.add_argument('--no-proof',action='store_true');c.add_argument('--analyze-gates',action='store_true');c.add_argument('--layout-preview',action='store_true');c.add_argument('--timing-corners',type=pathlib.Path);c.add_argument('--route-grid',action='store_true');c.add_argument('--routing-rules',type=pathlib.Path);c.add_argument('--interconnect-options',type=pathlib.Path);c.add_argument('--thermal-options',type=pathlib.Path)
    m=sub.add_parser('verify-manifest');m.add_argument('directory',type=pathlib.Path)
    a=p.parse_args(argv)
    if a.command=='verify-manifest':
        r=check_manifest(a.directory);print(json.dumps(r,indent=2));return int(not all(r.values()))
    source=a.source.read_text(encoding='utf-8');options=dict(language=a.language,gate_proof=not a.no_proof,require_proof=a.require_proof,analyze_gates=a.analyze_gates,layout_preview=a.layout_preview,timing_corners=json.loads(a.timing_corners.read_text()) if a.timing_corners else None,route_grid=a.route_grid,routing_rules=json.loads(a.routing_rules.read_text()) if a.routing_rules else None,interconnect_options=json.loads(a.interconnect_options.read_text()) if a.interconnect_options else None,thermal_options=json.loads(a.thermal_options.read_text()) if a.thermal_options else None)
    r=export_project(source,a.output,**options) if a.output else compile_project(source,**options)
    print(json.dumps(r,indent=2));return 0
