"""Separate native research selector; never changes industry qualification."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,json
from .catalog import DEVICES,UNAVAILABLE
from .native import solve
from .campaign import run_campaign
from .dynamic import campaign

@_eda_instrument("upgrade078.cli.main")
def main(argv: '_EDAAny'=None) -> 'int':
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest="command",required=True)
    s.add_parser("inventory")
    point=s.add_parser("point");point.add_argument("family");point.add_argument("--gate",type=float,required=True);point.add_argument("--drain",type=float,required=True)
    dc=s.add_parser("dc");dc.add_argument("output");dc.add_argument("--n",type=int,default=100)
    dynamic=s.add_parser("dynamic");dynamic.add_argument("output")
    a=p.parse_args(argv)
    if a.command=="inventory":
        r={f:{"native_candidate":True,"name":v.name,"release":v.release,"industry_qualified":False} for f,v in DEVICES.items()}
        r.update({f:{"native_candidate":False,"reason":v,"industry_qualified":False} for f,v in UNAVAILABLE.items()})
    elif a.command=="point":r=solve(a.family,point=[a.gate,a.drain])
    elif a.command=="dc":r=run_campaign(a.output,a.n)
    else:r=campaign(a.output)
    print(json.dumps(r,indent=2,allow_nan=False))
    if a.command=="dc":return int(r["native_dc_passed"]!=r["native_candidate_families"]*a.n*a.n)
    if a.command=="dynamic":return int(r["passed_cases"]!=r["cases"])
    return 0
