"""Curated new original profile fixtures (scale and numerical control).
Independent expected metrics, not extension recipes. Registration is gated
by cross-catalogue uniqueness and executed reference evidence.
"""
from typing import Any as _EDAAny
import math
import numpy as np

def rc_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    p=m.parameters({"steps":s+5,"dt":.000137,"v":1.13})
    h=p["dt"]/(p["r"]*p["c"]);n=p["steps"];x0=p["x0"]-p["v"]
    if m.family_id=="D04-F06":e=p["v"]+x0/(1+h)**n
    elif m.family_id=="D04-F07":e=p["v"]+x0*((1-h/2)/(1+h/2))**n
    else:
        # BDF2 homogeneous companion-matrix propagation after BE startup.
        A=np.array([[4.,-1.],[3+2*h,0.]])/(3+2*h)
        e=p["v"]+float((np.linalg.matrix_power(A,n-1)@np.array([x0/(1+h),x0]))[0])
    return p,{"final_v":e}
def rc_exact_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    p=m.parameters({"n":131+3*s,"duration":.000271*(s+2)})
    return p,{"final_v":p["v"]+(p["x0"]-p["v"])*math.exp(-p["duration"]/(p["r"]*p["c"]))}
def tet_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    a=.317+s*.023;b=.493;c=.817
    return {"vertices":[[0.,0.,0.],[a,0.,0.],[0.,b,0.],[0.,0.,c]]},{"children":2,"volume":a*b*c/6}
def heal_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Scale number of separate clusters, each containing a known close pair.
    n=s+3;v=[[i*.137+d,0.,0.] for i in range(n) for d in (0.,.000013)]
    return {"vertices":v,"tolerance":.000101},{"unique":n}
def heal_control(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Increasing merge threshold crosses precisely s isolated within-pair gaps.
    v=[[i*.1+d,0.,0.] for i in range(21) for d in (0.,.00017*(i+1))]
    return {"vertices":v,"tolerance":.00017*(s+.5)},{"unique":42-s}
def fdtd_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    return {"cells":125+3*s,"courant":1.,"steps":11,"mode":2},{"phase_shift_cells":11.,"relative_error":0.}
RECIPES={**{(f,"P05"):(rc_scale,1e-7,1e-12) for f in ("D04-F06","D04-F07","D04-F08")},
         ("D04-F12","P05"):(rc_exact_scale,1e-7,1e-12),
         ("D18-F09","P05"):(tet_scale,1e-7,1e-12),
         ("D18-F10","P05"):(heal_scale,1e-7,1e-12),
         ("D18-F10","P06"):(heal_control,1e-7,1e-12),
         ("D14-F02","P05"):(fdtd_scale,1e-7,1e-8)}
