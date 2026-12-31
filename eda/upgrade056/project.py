from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
from ..spec import require
from .device import evaluate
from .coupled import run
from .reference import check,coupled_check
from ..compact_research import MODELS
@_eda_instrument("upgrade056.project.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)=={'mode','parameters'} and project['mode'] in ('dc_ac','electrothermal_transient'),'Research device project')
    p=project['parameters']
    if project['mode']=='dc_ac':
        r=evaluate(**p);c=check(p['fid'],MODELS[p['fid']].params(p.get('parameters')),r)
    else:r=run(**p);c=coupled_check(p,r)
    require(c['passed'],'Independent reduced device check failed')
    d=Path(dest);d.mkdir();(d/'results.json').write_text(json.dumps(r,allow_nan=False));(d/'verification.json').write_text(json.dumps(c,allow_nan=False));seal(d);return dict(family_id=r['family_id'],qualification=r['qualification'],verification=c)
