"""Explicit numerical mathematical rules; each applicable only to the indicated model.
No claim of quantum tunnelling or universal applicability is made.
"""
from typing import Any as _EDAAny
from . import kernels as k
import math
import numpy as np
from scipy.optimize import brentq
from .or14 import select

def probes() -> 'dict[_EDAAny, _EDAAny]':
    result={}
    # Group action: (R,C)->(aR,C/a) preserves the time constant and solution.
    a=k.rc_exp(1000.,1e-6,1.,.0001,20,0.)['metrics']['final_v']
    b=k.rc_exp(10000.,1e-7,1.,.0001,20,0.)['metrics']['final_v']
    result['scaling_group_rc']=math.isclose(a,b,rel_tol=1e-14)
    # Affine/additive ring: same RC operator, superposition of source and initial condition.
    f=lambda v,x:k.rc_pade(1000.,1e-6,v,.0001,20,x)['metrics']['final_v']
    result['affine_superposition_rc']=math.isclose(f(3.,5.),f(1.,2.)+f(2.,3.),rel_tol=1e-13)
    # Monotone inverse: solve activation for time, reconstruct independent target.
    g=lambda t:k.activation(1e20,0.,.8,2.,t)['metrics']['active_m3']/1e20
    root=brentq(lambda t:g(t)-.4,0,5)
    result['monotone_inverse_activation']=abs(root-math.log(2)/2)<1e-12
    # Cyclic graph incidence conserves total carrier count absent generation/recombination.
    x=np.array([10.,12.,14.]);j=np.array([.2,.1,.3])
    n=k.continuity(x.tolist(),j.tolist(),1.,0.,1e12,.1,1)['series']['density_m3']
    expected=x.sum()*math.exp(-.1/1e12)
    result['graph_incidence_conservation']=math.isclose(sum(n),expected,rel_tol=1e-13)
    # Topological invariant: a single periodic sine has twice mode sign crossings.
    e=np.asarray(k.maxwell(128,.7,13,4)['series']['electric'])
    result['periodic_topology_sign_crossings']=int(np.sum(e*np.roll(e,1)<0))==8
    # Deterministic bounded barrier search: classical multistart, no quantum claim.
    # Nonconvex target has one global basin at +2 and local alternatives.
    from scipy.optimize import minimize_scalar
    obj=lambda x:(x*x-4)**2+.1*(x-2)**2
    candidates=[minimize_scalar(obj,bounds=(a,b),method='bounded') for a,b in [(-3,-.5),(-.5,.5),(.5,3)]]
    result['classical_basin_search']=abs(min(candidates,key=lambda o:o.fun).x-2)<1e-4
    # OR consensus on independently assessed eligible options.
    o=select(np.array([[.2,.9,1.],[1.,1.,1.]]),np.array([.7,.2,.1]),np.array([.1,.1]),['accuracy','grade','physics'],.11)
    result['or_consensus']=o['pick']==1 and len(o['method_picks'])==14
    return {k:bool(v) for k,v in result.items()}
