"""Checkpoint 045, independent bounded verification and fail-closed arbitration."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time
import numpy as np
from ..models import MODELS
from ..spec import clean
from . import physics_reference,digital_reference,layout_reference,ml_reference,more_reference
MODULES=(physics_reference,digital_reference,layout_reference,ml_reference,more_reference)
N={}
D={}
for module in MODULES:
    assert not set(D)&set(module.D)
    D.update(module.D)
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'bool':
    for module in MODULES:
        if fid in module.D:return bool(module.certify(fid,p,o))
    raise KeyError(fid)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);v=D[fid];fn=v[0];rows=[];outputs={}
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            ok=certify(fid,p,o);grade=100. if ok else 0.;e=0. if ok else 1.
            rows.append(dict(option=name,grade=grade,error=e,eligible=ok,checks={'independent_verification':ok},seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:180]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U045',principle=v[-1],comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r
