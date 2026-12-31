"""Schema-aware model selection; never silently substitute a different model."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
import json,time
from pathlib import Path
import numpy as np
from ..spec import clean,require
from ..family_grid_extended import STRATEGIES
from ..upgrade053 import unified as previous
from .reference import KERNELS,verify
REPORT=Path(__file__).resolve().parents[2]/'reports'/'upgrade054'
def admitted() -> '_EDAAny':
    p=REPORT/'admissions.json'
    return json.loads(p.read_text()) if p.exists() else {}
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None) -> '_EDAAny':
    if fid not in STRATEGIES or parameters is None or set(parameters)!=set(STRATEGIES[fid].defaults):return previous.compare(fid,parameters)
    s=STRATEGIES[fid];p=s.parameters(parameters);rows=[];outputs={}
    for option,fn in [('core',s.solver),('upgrade',KERNELS[fid])]:
        try:
            timings=[]
            for _ in range(3):
                t=time.perf_counter();o=clean(fn(**p));timings.append(time.perf_counter()-t)
            ok=verify(fid,p,o);rows.append(dict(option=option,eligible=ok,grade=100. if ok else 0.,error=0. if ok else 1.,seconds=float(np.median(timings)),checks={'extended_contract':ok}));outputs[option]=o
        except Exception as e:rows.append(dict(option=option,eligible=False,grade=None,failure=type(e).__name__,message=_eda_handled_error(e)[:180]))
    c,u=rows;accept=fid in admitted();pick='upgrade' if accept and u['eligible'] else 'core' if c['eligible'] else None
    return dict(family_id=fid,upgrade_id=fid+'-U054-EXT',schema='extended-v1',comparison=rows,material_improvement=u['eligible'] and not c['eligible'],family_admitted=fid in previous.cumulative_admissions(),extended_admitted=accept,selected=pick,output=outputs.get(pick),scope=s.scope)
def catalog(query: 'str'='') -> '_EDAAny':
    rows=previous.catalog(query)
    for r in rows:
        if r['family_id'] in STRATEGIES:r.update(extended_schema_upgrade_admitted=r['family_id'] in admitted(),extended_upgrade_id=r['family_id']+'-U054-EXT')
    return rows
def cumulative_admissions() -> '_EDAAny':return previous.cumulative_admissions()
@_eda_instrument("upgrade054.unified.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)<={'family_id','parameters','query','extension'} and sum(x in project for x in ('family_id','query','extension'))==1,'selection request')
    if 'extension' in project:return previous.execute(project,dest)
    d=Path(dest);d.mkdir();r=compare(project['family_id'],project.get('parameters')) if 'family_id' in project else dict(families=catalog(project['query']))
    (d/'model_selection.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
refine_project=previous.refine_project
