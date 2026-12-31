"""Padded-domain independent reference and embedded travelling-pulse tests."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..upgrade058 import yee
from .pml import solve

def pulse_case(n: 'int'=96,thick: 'int'=12,target: 'float'=1e-6,courant: 'float'=.8,steps: 'int'=230,transverse: 'int'=5,width: 'float'=5.) -> 'dict[_EDAAny, _EDAAny]':
    shape=[n,transverse,transverse];spacing=[.002]*3;dx=spacing[0];dt=courant/(yee.C0*math.sqrt(sum(1/x**2 for x in spacing)))
    x=np.arange(n);centre=n*.32;Ey=np.exp(-.5*((x-centre)/width)**2);Hz=np.exp(-.5*((x+.5+yee.C0*dt/(2*dx)-centre)/width)**2)/yee.Z0
    E=np.zeros((3,*shape));H=E.copy();E[1]=Ey[:,None,None];H[2]=Hz[:,None,None]
    p=dict(shape=shape,spacing=spacing,epsilon_r=1.,mu_r=1.,courant=courant,steps=steps,thickness=[thick,0,0],target_reflection=target,initial_e=E,initial_h_a_m=H)
    A=solve(**p);B=solve(**dict(p,thickness=[0,0,0]))
    ratio=A['interior_energy_j'][-1]/max(A['interior_energy_j'][0],1e-300);periodic=B['interior_energy_j'][-1]/max(B['interior_energy_j'][0],1e-300)
    return dict(passed=bool(ratio<.01 and periodic>.9),grade=float(100*(1-min(1,math.sqrt(ratio)))),interior_energy_ratio=ratio,periodic_energy_ratio=periodic,target_reflection=target,steps=steps,scope='normal-incidence outgoing wave; residual energy includes numerical pulse dispersion')

def padded_case(n: 'int'=30,thick: 'int'=7,steps: 'int'=35,width: 'float'=2.5,offset: 'int'=10) -> 'dict[_EDAAny, _EDAAny]':
    shape=[n]*3;spacing=[.002]*3;centre=(n-1)/2
    grid=np.indices(shape,dtype=float);phi=np.exp(-sum((grid[i]-centre)**2 for i in range(3))/(2*width**2));A=np.zeros((3,*shape));A[2]=phi
    # Discrete divergence-free electric field generated from vector potential.
    E=yee.curl(A,spacing,False);E/=max(abs(E).max(),1e-30);H=np.zeros_like(E)
    p=dict(shape=shape,spacing=spacing,epsilon_r=1.,mu_r=1.,courant=.75,steps=steps,thickness=[thick]*3,target_reflection=1e-5,initial_e=E,initial_h_a_m=H)
    out=solve(**p)
    big=[n+2*offset]*3;EE=np.zeros((3,*big));HH=EE.copy();s=(slice(None),slice(offset,offset+n),slice(offset,offset+n),slice(offset,offset+n));EE[s]=E
    ref=yee.solve(big,spacing,1.,1.,0.,.75,steps,EE,HH)
    inside=(slice(None),)+(slice(thick,n-thick),)*3;target=(slice(None),)+(slice(offset+thick,offset+n-thick),)*3
    actual=np.asarray(out['electric_v_m'])[inside];oracle=np.asarray(ref['electric_v_m'])[target];actualH=np.asarray(out['magnetic_a_m'])[inside]*yee.Z0;oracleH=np.asarray(ref['magnetic_a_m'])[target]*yee.Z0
    err=math.sqrt(float(np.sum((actual-oracle)**2)+np.sum((actualH-oracleH)**2))/max(float(np.sum(oracle**2)+np.sum(oracleH**2)),1e-300))
    # Absolute norm relative to initial pulse is also reported; far post-pulse
    # the relative field error may be ill-conditioned.
    absolute=math.sqrt(float(np.sum((actual-oracle)**2)+np.sum((actualH-oracleH)**2))/float(np.sum(E**2)))
    return dict(passed=bool(absolute<.05),grade=float(100*(1-absolute)),relative_interior_l2=err,initial_field_normalized_error=absolute,interior_energy_ratio=out['interior_energy_j'][-1]/out['interior_energy_j'][0],scope='3D localized pulse compared to independently padded unabsorbed Yee domain')
