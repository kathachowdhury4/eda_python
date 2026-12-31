"""Independent series-dielectric plate capacitance matrix."""
from typing import Any as _EDAAny
import numpy as np
EPS0=8.8541878128e-12

def stack_reference(shape: '_EDAAny',spacing: '_EDAAny',layers: '_EDAAny',electrodes: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Parallel cross-section with insulating side walls: exact 1D series
    # dielectric capacitance between electrode surfaces, independent of FV.
    er=[v for count,v in layers for _ in range(count)]
    ordered=sorted(electrodes);order=sorted(label for _,label in ordered);idx={v:i for i,v in enumerate(order)}
    C=np.zeros((len(order),len(order)));area=shape[0]*spacing[0]*shape[1]*spacing[1]
    for (z0,a),(z1,b) in zip(ordered,ordered[1:]):
        gap=sum(spacing[2]/er[k] for k in range(z0+1,z1))
        if gap<=0:raise ValueError('Zero dielectric gap')
        c=EPS0*area/gap;i,j=idx[a],idx[b];C[i,i]+=c;C[j,j]+=c;C[i,j]-=c;C[j,i]-=c
    return order,C

def grade(result: '_EDAAny',reference: '_EDAAny') -> 'dict[str, _EDAAny]':
    order,C=reference
    if result['electrode_order']!=order:raise ValueError('Electrode order mismatch')
    actual=np.array(result['maxwell_matrix_f'])
    error=float(np.max(abs(actual-C)/np.maximum(abs(C),np.max(abs(C))*1e-6)))
    return {'minimum_grade':100*max(0.,1-error),'max_normalized_error':error,'scope':'Exact continuum layered parallel plate Maxwell matrix with insulating side boundaries'}
