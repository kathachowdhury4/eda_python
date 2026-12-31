from typing import Any as _EDAAny
import math
import numpy as np
from ..circuits import mna
from . import mna as k
# Parallel conductors form a realistic small-node, many-element stamping stress.
E=[dict(type='V',a='in',b='0',value=5.)]+[dict(type='R',a='in',b='out',value=1000.)]*120+[dict(type='R',a='out',b='0',value=1000.)]*120
D={
'D04-F01':(k.dc,dict(elements=E,probe='out'),'COO-stamped equilibrated DC solve'),
'D04-F02':(k.sparse,dict(elements=E,probe='out'),'Equilibrated sparse LU factorization'),
'D04-F11':(k.ac,dict(elements=E,probe='out',frequencies=[1.,10.,100.,1000.]),'Equilibrated complex AC matrix solve'),
'D12-F14':(k.pdn,dict(elements=E,probe='out',nominal=5.),'Scaled resistive supply-network analysis'),
}
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    if fid=='D04-F11':
        mags=[];ph=[]
        for f in p['frequencies']:
            n,x,_=mna(p['elements'],f);v=x[n.index(p['probe'])];mags.append(abs(v));ph.append(np.angle(v,deg=True))
        return np.allclose(mags,o['series']['magnitude'],rtol=1e-8,atol=1e-12) and np.allclose(ph,o['series']['phase_deg'],rtol=1e-8,atol=1e-8) and math.isclose(mags[0],o['metrics']['first_magnitude'],rel_tol=1e-8,abs_tol=1e-12)
    names,x,_=mna(p['elements']);probe=p['probe'];v=0. if probe=='0' else x[names.index(probe)]
    m=o['metrics'];ok=math.isclose(m['probe_v'],v,rel_tol=1e-8,abs_tol=1e-12) and set(o['node_voltages'])==set(names)|{'0'} and np.allclose([o['node_voltages'][i] for i in names],x[:len(names)],rtol=1e-8,atol=1e-12) and np.allclose(o['source_currents'],x[len(names):],rtol=1e-8,atol=1e-12) and m['residual']<=1e-7*max(1.,max(abs(x)))
    if fid=='D12-F14':ok=ok and math.isclose(m['droop_v'],p['nominal']-v,rel_tol=1e-8,abs_tol=1e-12)
    return ok
