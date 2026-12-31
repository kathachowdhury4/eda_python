"""Runnable upgraded compact model configurations and independent check."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
from ..spec import require
from ..compact_research import configuration
from .device import evaluate
from .reference import check
@_eda_instrument("upgrade077.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    from ..workflow031 import seal
    require(type(project) is dict and {'family_id','slot'}<=set(project)<={'family_id','slot','frequency_hz','parameters','parasitics'},'U077 compact project schema')
    cfg=configuration(project['family_id'],project['slot'])
    from ..compact_research import MODELS
    p=MODELS[cfg['family_id']].params(project.get('parameters',cfg['parameters']))
    result=evaluate(cfg['family_id'],p,project.get('frequency_hz',1e6),project.get('parasitics'))
    ref=check(cfg['family_id'],p,result);require(ref['passed'],'U077 independent compact model grade below 95')
    d=Path(dest);d.mkdir();(d/'model.json').write_text(json.dumps({'configuration':cfg,'actual_parameters':p,'result':result,'reference':ref},indent=2,allow_nan=False));seal(d)
    return {'family_id':cfg['family_id'],'linked_allocation_id':cfg['linked_allocation_id'],'revision':'RCD-U077','grade':ref['grade'],'checks':ref['checks'],'metrics':result['metrics'],'scope':result['qualification']}
