"""Qualified corrected family dispatch, retaining earlier schema-aware selector."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
import json,time
from pathlib import Path
import numpy as np
from ..models import MODELS
from ..spec import clean,require
from ..upgrade054 import unified as previous
from ..upgrade057.array import farfield
from ..upgrade045.more_reference import certify as rf_verify
from .reference import KERNELS,verify
R=Path(__file__).resolve().parents[2]/'reports'
def _admitted(fid: '_EDAAny') -> '_EDAAny':
    file=R/('upgrade057' if fid=='D14-F20' else 'upgrade059')/'campaign_summary.json'
    if not file.exists():return False
    j=json.loads(file.read_text());c=j['counts'] if fid=='D14-F20' else j['families'][fid]
    return c.get('passed',0)>0 and not c.get('failed_grade_or_physics',0) and not c.get('execution_or_reference_rejection',0)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None) -> '_EDAAny':
    if fid not in KERNELS and fid!='D14-F20':return previous.compare(fid,parameters)
    m=MODELS[fid];p=m.parameters(parameters);fn=farfield if fid=='D14-F20' else KERNELS[fid];check=rf_verify if fid=='D14-F20' else verify;rows=[];outputs={}
    for option,f in [('core',m.solver),('upgrade',fn)]:
        try:
            timings=[]
            for _ in range(3):
                t=time.perf_counter();o=clean(f(**p));timings.append(time.perf_counter()-t)
            ok=bool(check(fid,p,o));outputs[option]=o;rows.append(dict(option=option,eligible=ok,grade=100. if ok else 0.,error=0. if ok else 1.,seconds=float(np.median(timings)),checks={'independent_verification':ok}))
        except Exception as e:rows.append(dict(option=option,eligible=False,grade=None,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;admission=_admitted(fid);pick='upgrade' if u['eligible'] and admission and (not c['eligible'] or u['seconds']<=2*c['seconds'] or fid=='D14-F20') else 'core' if c['eligible'] else None
    return clean(dict(family_id=fid,upgrade_id=fid+('-U057' if fid=='D14-F20' else '-U059'),family_admitted=True,revision_qualified=admission,selected=pick,comparison=rows,material_improvement=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds']),output=outputs.get(pick),scope=m.scope))
def catalog(query: 'str'='') -> '_EDAAny':
    rows=previous.catalog(query)
    for r in rows:
        f=r['family_id']
        if f in KERNELS or f=='D14-F20':r.update(upgrade_id=f+('-U057' if f=='D14-F20' else '-U059'),candidate_status='validated_corrected' if _admitted(f) else 'correction_campaign_pending')
    return rows
@_eda_instrument("upgrade059.unified.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)<={'family_id','parameters','query','extension'} and sum(x in project for x in ('family_id','query','extension'))==1,'selection request')
    if 'extension' in project:return previous.execute(project,dest)
    d=Path(dest);d.mkdir();r=compare(project['family_id'],project.get('parameters')) if 'family_id' in project else dict(families=catalog(project['query']))
    (d/'model_selection.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
cumulative_admissions=previous.cumulative_admissions
refine_project=previous.refine_project
