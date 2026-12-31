"""Isolated numerical subprocess. JSON-only input/output, no dynamic execution."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json,sys,os,logging
from .observability import configure_logging,context,emit
from .errors import public_error
from .models import MODELS
from .spec import require
def main() -> '_EDAAny':
    configure_logging()
    with context(os.environ.get("EDA_CORRELATION_ID")):
        return execute()
@_eda_instrument("worker.execute")
def execute() -> None:
    try:
        raw=sys.stdin.read(1000001);require(len(raw)<=1000000,"Worker request exceeds limit")
        d=json.loads(raw);require(set(d)=={"family","params"} and d["family"] in MODELS,"Unknown solver route")
        emit(logging.INFO,"worker_started",family=d["family"]);r=MODELS[d["family"]].run(d["params"])
        out=json.dumps({"ok":True,"result":r},allow_nan=False,separators=(",",":"));require(len(out)<=20_000_000,"Output budget exceeded");emit(logging.INFO,"worker_finished",family=d["family"],status="succeeded");print(out)
    except Exception as e:
        problem=public_error(e);emit(logging.ERROR,"worker_failed",error_code=problem["code"],error_type=type(e).__name__);print(json.dumps({"ok":False,**problem}))
if __name__=="__main__":main()
