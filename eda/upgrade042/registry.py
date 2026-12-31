from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import time
import numpy as np
from ..models import MODELS
from ..spec import clean
from ..upgrade041.registry import certify, D as prior
from .kernels import arbitrate
N = {}
D = {'D06-F07': (arbitrate, prior['D06-F07'][1], 'Cached active requester lists with cyclic successor search')}
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);fn,_,principle=D[fid];rows=[];outputs={}
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            ok=bool(certify(fid,p,o,candidate=name=='upgrade'));rows.append(dict(option=name,grade=100. if ok else 0.,error=0. if ok else 1.,eligible=ok,checks={'independent_verification':ok},seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U042',principle=principle,comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r
