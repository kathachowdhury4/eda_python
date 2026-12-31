"""Incremental live viewer/export bridge for matrix-free 3D thermal fields."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from ..spec import require
from .fv3d import solve,FACES
DEFAULT=dict(shape=[12,12,12],size=[.01,.01,.01],conductivity=10.,source=100000.,boundary={f:dict(kind='dirichlet',value=300.) for f in FACES},memory_bytes=100_000_000,backend='cpu',tolerance=1e-9,max_iter=10000,capacity=1000000.,initial=300.,dt=.01,steps=10)
def validate(p: 'dict[_EDAAny, _EDAAny]') -> None:
    require(type(p) is dict and set(p)==set(DEFAULT),"Live diffusion schema")
    require(type(p['shape']) is list and len(p['shape'])==3 and all(type(x) is int and 2<=x<=128 for x in p['shape']) and math.prod(p['shape'])<=350000,"Live shape")
    require(type(p['steps']) is int and 1<=p['steps']<=60 and type(p['memory_bytes']) is int and 0<p['memory_bytes']<=1_000_000_000,"Live runtime budgets")
    require(p['backend'] in ('cpu','cuda') and type(p['max_iter']) is int and 1<=p['max_iter']<=20000,"Live backend")
    for k in ('size','conductivity','source','boundary','capacity','initial','dt','tolerance'):
        require(p[k] is not None,"Live transient parameter "+k)
@_eda_instrument("upgrade091.runtime.run")
def run(p: '_EDAAny',emit: '_EDAAny',check: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    validate(p);axes=[(np.arange(n)+.5)*L/n for n,L in zip(p['shape'],p['size'])]
    def progress(t: '_EDAAny',field: '_EDAAny',metrics: '_EDAAny') -> None:emit(t,{'temperature_K':field},metrics,axes=axes)
    r=solve(**p,return_field=False,_progress=progress,_check=check)
    r.pop('field');return dict(status='completed',time_s=p['dt']*p['steps'],**r)
