"""Versioned selection and independently qualified upgrade admission."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
import numpy as np
from ..spec import clean,require
from ..models import MODELS
from ..upgrade035.or14 import select
from ..upgrade048 import unified as previous
from . import registry
from ..upgrade037 import mesh
ADMISSIONS=Path(__file__).resolve().parents[2]/'reports'/'upgrade049'/'admissions.json'
def admissions() -> '_EDAAny':return json.loads(ADMISSIONS.read_text()) if ADMISSIONS.exists() else {}
def cumulative_admissions() -> 'set[_EDAAny]':
    from ..upgrade035.registry import UPGRADES
    root=ADMISSIONS.parent.parent
    a=set(UPGRADES)
    for i in range(36,50):
        p=root/f'upgrade{i:03d}'/'admissions.json'
        if p.exists():a.update(json.loads(p.read_text()))
    return a
def catalog(query: 'str'='') -> 'list[_EDAAny]':
    require(type(query)is str and len(query)<=200,'query bounds')
    rows=previous.catalog();a=admissions();all_admitted=cumulative_admissions();cs={**registry.N,**registry.D}
    for r in rows:
        fid=r['family_id'];r['upgrade_admitted']=fid in all_admitted
        if fid in cs:r.update(candidate_status='validated_improved_049' if fid in a else 'implemented_pending_admission_049',upgrade_id=fid+'-U049',method=cs[fid][0].__name__)
    return [r for r in rows if all(w in ' '.join(str(v) for v in r.values()).lower() for w in query.lower().split())]
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None) -> '_EDAAny':
    if fid not in registry.N and fid not in registry.D:return previous.compare(fid,parameters)
    r=registry.compare(fid,parameters);r['family_admitted']=fid in admissions();c,u=r['comparison']
    if r['selected']=='upgrade' and not r['family_admitted']:
        r['selected']='core' if c['eligible'] else None;r['output']=MODELS[fid].run(parameters) if c['eligible'] else None
    elif r['selected']=='upgrade' and c['eligible'] and u['eligible']:
        sec=np.array([max(1e-9,x['seconds']) for x in (c,u)])
        e=np.array([x['error'] for x in (c,u)])
        X=np.column_stack((1-e/max(1e-12,e.max()),np.array([c['grade'],u['grade']])/100,sec.min()/sec))
        r['or_selection']=select(X,np.array([.6,.2,.2]),sec,['accuracy','grade','speed'],float(sec.max()*1.01))
        if r['or_selection']['pick']==0:r['selected']='core';r['output']=MODELS[fid].run(parameters)
    return clean(r)
@_eda_instrument("upgrade049.unified.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)<={'family_id','parameters','query','extension'} and sum(x in project for x in ('family_id','query','extension'))==1,'selection request')
    if 'extension' in project:return previous.execute(project,dest)
    d=Path(dest);d.mkdir();r=compare(project['family_id'],project.get('parameters')) if 'family_id' in project else dict(families=catalog(project['query']))
    (d/'model_selection.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
def refine_project(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(set(project)<={'vertices','tetrahedra','values','edge'} and {'vertices','tetrahedra','values'}<=set(project),'Refinement contract')
    d=Path(dest);d.mkdir();r=mesh.refine_mesh(**project)
    (d/'mesh.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
