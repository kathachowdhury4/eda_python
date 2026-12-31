"""Command line entry for U096."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from eda.architecture import run_cli
from eda.artifacts import atomic_json
from eda.observability import instrument
from .qualification import run
from .workflow import execute,available

@instrument("upgrade096.cli.main")
def main(argv: list[str]|None=None) -> int:
    parser=argparse.ArgumentParser(description="U096 engineering operations")
    sub=parser.add_subparsers(dest="command",required=True)
    sub.add_parser("list")
    q=sub.add_parser("qualify");q.add_argument("--output",type=Path)
    p=sub.add_parser("project");p.add_argument("input",type=Path);p.add_argument("output",type=Path)
    args=parser.parse_args(argv)
    if args.command=="list":
        result=available()
    elif args.command=="qualify":
        result=run()
        if args.output:
            atomic_json(args.output,result,indent=2)
    else:
        result=execute(**json.loads(args.input.read_text()))
        atomic_json(args.output,result,indent=2)
    print(json.dumps(result,allow_nan=False))
    return 1 if result.get("status") in ("FAIL","REJECTED") else 0

if __name__=="__main__":
    raise SystemExit(run_cli(main))
