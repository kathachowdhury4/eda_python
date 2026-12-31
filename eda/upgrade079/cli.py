from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,json
from .campaign import inventory,run_dc,run_dynamic
from ..upgrade078.native import solve
@_eda_instrument("upgrade079.cli.main")
def main(argv: '_EDAAny'=None) -> 'int':
    p=argparse.ArgumentParser(description="All 18 native/upstream compact family selectors")
    s=p.add_subparsers(dest="command",required=True);s.add_parser("inventory")
    x=s.add_parser("point");x.add_argument("family");x.add_argument("--gate",type=float,required=True);x.add_argument("--drain",type=float,required=True);x.add_argument("--temperature",type=float,default=27.)
    for name in ("dc","dynamic"):
        x=s.add_parser(name);x.add_argument("output");x.add_argument("--temperatures",type=float,nargs="+",default=[27.])
        if name=="dc":x.add_argument("--n",type=int,default=100)
    a=p.parse_args(argv)
    if a.command=="inventory":r=inventory();ok=True
    elif a.command=="point":r=solve(a.family,point=[a.gate,a.drain],temperature=a.temperature,upstream=True);ok=True
    elif a.command=="dc":r=run_dc(a.output,a.n,a.temperatures);ok=r["target_points"]==r["passed"]
    else:r=run_dynamic(a.output,a.temperatures);ok=r["cases"]==r["passed_cases"]
    print(json.dumps(r,indent=2,allow_nan=False));return int(not ok)
