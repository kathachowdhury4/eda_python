"""Additional meaningful scale and resolution profiles; independent analytic oracles."""
from typing import Any as _EDAAny
import math
def adaptive(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    duration=.002+s*.000071
    return {"duration":duration,"tol":2e-7,"dt_initial":.00013},{"final_v":1-math.exp(-duration/.001)}
def ac_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    f=135.7+s*.37
    return {"frequencies":[f+i*13.7 for i in range(30+s)]},{"first_magnitude":1/math.hypot(1,2*math.pi*f*.001)}
def pwl_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=40+s;sample=[.317+i*.031 for i in range(n)]
    return {"times":[float(i) for i in range(n)],"values":[3.*i+1 for i in range(n)],"sample":sample},{"first":1+3*.317}
def pwl_resolution(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=101+s;sample=[.271+i*1.5/n for i in range(n)]
    return {"sample":sample},{"first":.542}
def bv_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=24+s;boxes=[[2.*i,0.,0.,2.*i+1,1.,1.] for i in range(n)]
    return {"boxes":boxes,"query":[.25,.25,.25,2.*(s-1)+.75,.75,.75]},{"matches":s}
def transfer_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=12+s;edges=[float(i) for i in range(n+1)]
    return {"source_edges":edges,"source_values":[2.]*n,"target_edges":[i*.5 for i in range(2*n+1)]},{"integral":2.*n,"conservation_error":0.}
def transfer_refine(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=41+s
    return {"source_edges":[0.,1.,2.],"source_values":[2.,4.],"target_edges":[2*i/n for i in range(n+1)]},{"integral":6.,"conservation_error":0.}
def transfer_coupled(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=7+s;edges=[i/n for i in range(n+1)]+[2.]
    return {"source_edges":edges,"source_values":[2.]*n+[5.],"target_edges":[0.,.25,1.25,2.]},{"integral":7.,"conservation_error":0.}
RECIPES={
    ("D04-F09","P05"):(adaptive,1e-5,1e-10),
    ("D04-F11","P05"):(ac_scale,1e-7,1e-12),
    ("D04-F23","P05"):(pwl_scale,1e-7,1e-12),
    ("D04-F23","P06"):(pwl_resolution,1e-7,1e-12),
    ("D18-F12","P05"):(bv_scale,1e-7,1e-12),
    ("D15-F20","P05"):(transfer_scale,1e-7,1e-12),
    ("D15-F20","P06"):(transfer_refine,1e-7,1e-12),
    ("D15-F20","P09"):(transfer_coupled,1e-7,1e-12)}
