"""Independent homogeneous electric point dipole Green function.
Normalized complex ratios cancel source strength and phase.
"""
from typing import Any as _EDAAny
import math
import numpy as np
C0=299792458.

def dipole_field(source: '_EDAAny',probe: '_EDAAny',h: '_EDAAny',frequency: '_EDAAny',er: 'float'=1.,mr: 'float'=1.) -> 'complex':
    sc=source['component'];pc=probe['component'];delta=(np.asarray(probe['point'],float)-np.asarray(source['point'],float))*h
    # Yee E edges are offset half a cell along their own component.
    delta[pc]+=.5*h[pc];delta[sc]-=.5*h[sc]
    r=float(np.linalg.norm(delta));n=delta/r;p=np.eye(3)[sc];k=2*math.pi*frequency*math.sqrt(er*mr)/C0
    field=np.exp(1j*k*r)*((k*k/r)*(p-n*(n@p))+(1/r**3-1j*k/r**2)*(3*n*(n@p)-p))
    return complex(field[pc])

def grade(result: '_EDAAny',anchor: '_EDAAny',er: 'float'=1.,mr: 'float'=1.) -> 'dict[str, _EDAAny]':
    probes={p['name']:p for p in result['probes']};h=np.array(result['spacing_m']);source=result['source'];rows=[]
    for i,f in enumerate(result['frequencies_hz']):
        def transfer(n: '_EDAAny') -> 'complex':
            p=result['probe_transfer'][n][i];return complex(p['real'],p['imag'])
        measured0=transfer(anchor);reference0=dipole_field(source,probes[anchor],h,f,er,mr)
        for name,p in probes.items():
            if name==anchor:continue
            observed=transfer(name)/measured0;expected=dipole_field(source,p,h,f,er,mr)/reference0
            error=abs(observed-expected)/max(abs(expected),1e-12)
            rows.append({'probe':name,'frequency_hz':f,'actual_real':observed.real,'actual_imag':observed.imag,'reference_real':expected.real,'reference_imag':expected.imag,'grade':float(100*max(0.,1-error))})
    return {'rows':rows,'minimum_grade':min(x['grade'] for x in rows),'scope':'Independent continuum electric dipole complex field ratios; near and intermediate homogeneous region'}
