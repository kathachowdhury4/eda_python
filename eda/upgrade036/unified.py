"""CFD-style selector across 035 and 036; only measured candidates may replace core."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
import numpy as np
from ..spec import require,clean
from ..models import MODELS
from ..upgrade035 import registry as old
from ..upgrade035.or14 import select
from . import registry,scaled,discrete,geometry

ADMISSIONS=Path(__file__).resolve().parents[2]/'reports'/'upgrade036'/'admissions.json'

def admissions() -> '_EDAAny':
    return json.loads(ADMISSIONS.read_text()) if ADMISSIONS.exists() else {}

def catalog(query: 'str'='') -> 'list[_EDAAny]':
    require(type(query)is str and len(query)<=200,'query bounds')
    rows=old.catalog();a=admissions();all_new={**registry.CANDIDATES,**scaled.S,**discrete.D,**geometry.G}
    for row in rows:
        fid=row['family_id']
        if fid in all_new:
            row['candidate_status']='validated_improved_036' if fid in a else 'implemented_pending_admission_036'
            row['upgrade_id']=fid+'-U036';row['method']=all_new[fid][0].__name__
    words=query.lower().split()
    return [r for r in rows if all(w in ' '.join(str(v) for v in r.values()).lower() for w in words)]

def compare(fid: '_EDAAny',parameters: '_EDAAny'=None) -> '_EDAAny':
    m=registry if fid in registry.CANDIDATES else scaled if fid in scaled.S else discrete if fid in discrete.D else geometry if fid in geometry.G else None
    if m is None:return old.compare(fid,parameters)
    r=m.compare(fid,parameters);r['family_admitted']=fid in admissions()
    c,u=r['comparison']
    if not r['family_admitted'] and r['selected']=='upgrade':
        r['selected']='core' if c['eligible'] else None;r['output']=MODELS[fid].run(parameters) if c['eligible'] else None
    elif r['selected']=='upgrade' and c['eligible'] and u['eligible']:
        # OR compares verified options only; performance and reference accuracy are benefits.
        secs=np.array([max(1e-9,x['seconds']) for x in (c,u)])
        e=np.array([x.get('error',0.) or 0. for x in (c,u)])
        X=np.column_stack((1-e/max(1e-12,e.max()), np.array([c['grade'],u['grade']])/100,secs.min()/secs))
        r['or_selection']=select(X,np.array([.6,.2,.2]),secs,['accuracy','grade','speed'],float(secs.max()*1.01))
        if r['or_selection']['pick']==0:
            r['selected']='core';r['output']=MODELS[fid].run(parameters)
    return clean(r)

@_eda_instrument("upgrade036.unified.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)<={'family_id','parameters','query','extension'} and sum(x in project for x in ('family_id','query','extension'))==1,'selection request')
    if 'extension' in project:return old.execute(project,dest)
    dest=Path(dest);dest.mkdir();r=compare(project['family_id'],project.get('parameters')) if 'family_id' in project else dict(families=catalog(project['query']))
    (dest/'model_selection.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(dest);return r
