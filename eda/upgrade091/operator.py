"""Local-only signed artifact workflows. No arbitrary URLs or executable decks."""
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,json
from .foundry import licensed_layout
from .assessment import review_release

@_eda_instrument("upgrade091.operator.main")
def main() -> None:
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='action',required=True)
    a=sub.add_parser('deck');a.add_argument('root');a.add_argument('trust_path');a.add_argument('design_path');a.add_argument('authorization_root');a.add_argument('authorization_trust');a.add_argument('expected_revision')
    b=sub.add_parser('review');b.add_argument('root');b.add_argument('trust_path');b.add_argument('requirement');b.add_argument('design_sha256');b.add_argument('trace_path')
    v=vars(p.parse_args());action=v.pop('action');r=(licensed_layout if action=='deck' else review_release)(**v);print(json.dumps(r,allow_nan=False,indent=2))
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
