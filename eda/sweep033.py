"""Bounded batch LEFM design sweep; no spatial crack-growth solver."""
from typing import Any as _EDAAny
from .reliability030 import fracture
from .spec import require

def fracture_sweep(spec: '_EDAAny', crack_lengths_m: '_EDAAny') -> 'list[_EDAAny]':
    require(isinstance(crack_lengths_m,(list,tuple)) and 1<=len(crack_lengths_m)<=100000,'Crack sweep size must be 1..100000')
    return [dict(crack_half_length_m=a,**fracture(dict(spec,crack_half_length_m=a))) for a in crack_lengths_m]
