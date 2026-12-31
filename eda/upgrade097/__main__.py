"""CLI for U097."""
from __future__ import annotations
import argparse,json
from pathlib import Path
from eda.architecture import run_cli
from eda.artifacts import atomic_json
from eda.observability import instrument
from .qualification import run
from .workflow import execute,available

@instrument("upgrade097.cli.main")
def main(argv: list[str]|None=None) -> int:
    parser=argparse.ArgumentParser()
    subs=parser.add_subparsers(dest="command",required=True)
    subs.add_parser("list")
    q=subs.add_parser("qualify");q.add_argument("--output",type=Path)
    p=subs.add_parser("project");p.add_argument("input",type=Path);p.add_argument("output",type=Path)
    args=parser.parse_args(argv)
    if args.command=="list":
        r=available()
    elif args.command=="qualify":
        r=run()
        if args.output:
            atomic_json(args.output,r,indent=2)
    else:
        r=execute(**json.loads(args.input.read_text()));atomic_json(args.output,r,indent=2)
    print(json.dumps(r,allow_nan=False))
    return int(r.get("status") in ("FAIL","REJECTED"))

if __name__=="__main__":
    raise SystemExit(run_cli(main))
