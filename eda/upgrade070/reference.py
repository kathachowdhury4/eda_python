"""Independent scalar load-line, frequency and time references.
No imports from the candidate MNA or its automatic differentiation kernels.
The supported benchmark topology is driven control, resistor-loaded output,
grounded return and explicit shunt capacitance.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from ..compact_research import MODELS
from ..compact_research_reference import oracle

def bias_names(p: '_EDAAny') -> 'tuple[_EDAAny, ...]':return ('vbe','vce') if 'vbe' in p else ('vgs','vds')

def observables(fid: '_EDAAny',p: '_EDAAny',g: '_EDAAny',v: '_EDAAny') -> '_EDAAny':
    a,b=bias_names(p)
    r=oracle(fid,dict(p,**{a:float(g),b:float(v)}))
    # Reduced terminal charge partition defined in specification.
    return np.array([r['output_current_a'],0. if a=='vbe' else -.5*r['stored_charge_c']],dtype=float)

def dc(fid: '_EDAAny',p: '_EDAAny',g: '_EDAAny',supply: '_EDAAny',r: '_EDAAny',bracket: '_EDAAny') -> '_EDAAny':
    return brentq(lambda v:(v-supply)/r+observables(fid,p,g,v)[0],*bracket,xtol=1e-13,rtol=1e-13)

def jacobian(fid: '_EDAAny',p: '_EDAAny',g: '_EDAAny',v: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    hg=1e-5*max(abs(g),1.);hv=1e-5*max(abs(v),1.)
    def deriv(a: '_EDAAny',b: '_EDAAny',step: '_EDAAny',axis: '_EDAAny') -> '_EDAAny':
        # Five-point symmetric derivative with independent high precision oracle.
        off=lambda x:observables(fid,p,a+x*step if axis==0 else a,b+x*step if axis==1 else b)
        return (-off(2)+8*off(1)-8*off(-1)+off(-2))/(12*step)
    return deriv(g,v,hg,0),deriv(g,v,hv,1)

def ac(fid: '_EDAAny',p: '_EDAAny',g: '_EDAAny',v: '_EDAAny',r: '_EDAAny',cap: '_EDAAny',frequencies: '_EDAAny',g_ac: 'float'=1.,supply_ac: 'float'=0.) -> 'list[_EDAAny]':
    dg,dv=jacobian(fid,p,g,v)
    return [(supply_ac/r-(dg[0]+2j*math.pi*f*dg[1])*g_ac)/(1/r+dv[0]+2j*math.pi*f*(cap+dv[1])) for f in frequencies]

def transient(fid: '_EDAAny',p: '_EDAAny',g0: '_EDAAny',g1: '_EDAAny',supply: '_EDAAny',r: '_EDAAny',cap: '_EDAAny',t_ramp: '_EDAAny',t_end: '_EDAAny',initial: '_EDAAny',points: '_EDAAny') -> '_EDAAny':
    def rhs(t: '_EDAAny',y: '_EDAAny') -> 'list[_EDAAny]':
        g=g0+(g1-g0)*min(t/t_ramp,1.)
        gd=(g1-g0)/t_ramp if t<t_ramp else 0.
        v=float(y[0]);i,_=observables(fid,p,g,v);dg,dv=jacobian(fid,p,g,v)
        return [((supply-v)/r-i-dg[1]*gd)/(cap+dv[1])]
    # Split at the waveform kink. Never interpolate across a derivative jump.
    first=solve_ivp(rhs,[0,t_ramp],[initial],rtol=2e-9,atol=1e-12,dense_output=True,max_step=t_ramp/10)
    if not first.success:raise RuntimeError(first.message)
    second=solve_ivp(rhs,[t_ramp,t_end],first.y[:,-1],rtol=2e-9,atol=1e-12,dense_output=True,max_step=(t_end-t_ramp)/20)
    if not second.success:raise RuntimeError(second.message)
    return np.array([first.sol(t)[0] if t<=t_ramp else second.sol(t)[0] for t in points])

def grade(actual: '_EDAAny',reference: '_EDAAny',floor: '_EDAAny') -> 'float':
    a=np.asarray(actual);b=np.asarray(reference)
    e=np.max(abs(a-b)/np.maximum(abs(b),floor))
    return float(100*max(0.,1-e))
