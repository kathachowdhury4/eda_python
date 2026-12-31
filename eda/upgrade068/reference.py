"""Independent continuum 1D bipolar drift-diffusion collocation reference.
Uses a smooth doping junction and scipy solve_bvp, unlike the 3D FV Gummel solver.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.integrate import solve_bvp,quad
from ..upgrade063.poisson_boltzmann import Q,KB,EPS0
from .bipolar import neutrality
from ..spec import require

def smooth_junction(shape: '_EDAAny',lengths_m: '_EDAAny',*,doping_amplitude: 'float'=2e19,transition: 'float | int'=.08,ni: 'float'=1e16,bias: 'float'=.025,temperature_k: 'float'=300.,mu_n: 'float'=.14,mu_p: 'float'=.045,epsilon_r: 'float'=11.7) -> 'tuple[_EDAAny, ...]':
    require(type(transition) in (int,float) and 0.01<=transition<=.4 and doping_amplitude>0,'Smooth junction reference scope')
    vt=KB*temperature_k/Q;length=lengths_m[0]
    dop=lambda x:doping_amplitude*np.tanh((x-.5)/transition)
    d0,d1=float(dop(0.)),float(dop(1.));n0,p0=neutrality(d0,ni);n1,p1=neutrality(d1,ni)
    u0=math.asinh(d0/(2*ni));u1=math.asinh(d1/(2*ni))+bias/vt
    f0,f1=float(n0/ni*math.exp(-u0)),float(n1/ni*math.exp(-u1))
    g0,g1=float(p0/ni*math.exp(u0)),float(p1/ni*math.exp(u1))
    coef=Q*length**2*ni/(EPS0*epsilon_r*vt)
    def ode(x: '_EDAAny',y: '_EDAAny',pars: '_EDAAny') -> '_EDAAny':
        u,du,f,g=y;jn,jp=pars
        return np.vstack((du,coef*(f*np.exp(u)-g*np.exp(-u)-dop(x)/ni),-jn*np.exp(-u),-jp*np.exp(u)))
    def bc(a: '_EDAAny',b: '_EDAAny',pars: '_EDAAny') -> '_EDAAny':return np.array([a[0]-u0,b[0]-u1,a[2]-f0,b[2]-f1,a[3]-g0,b[3]-g1])
    x=np.linspace(0,1,201);u=u0+(u1-u0)*x;f=f0+(f1-f0)*x;g=g0+(g1-g0)*x
    jn=(f0-f1)/quad(lambda z:math.exp(-(u0+(u1-u0)*z)),0,1)[0];jp=(g0-g1)/quad(lambda z:math.exp(u0+(u1-u0)*z),0,1)[0]
    r=solve_bvp(ode,bc,x,np.vstack((u,np.full_like(x,u1-u0),f,g)),p=[jn,jp],tol=1e-9,max_nodes=25000)
    require(r.success and np.min(r.y[2:])>0,'Independent continuum junction collocation failed')
    nx,ny,nz=shape;xx=(np.arange(nx)+.5)/nx;reference=r.sol(xx);area=lengths_m[1]*lengths_m[2]
    jn,jp=r.p;I=Q*ni*vt/length*area*(-mu_n*jn+mu_p*jp)
    spec={'shape':list(shape),'lengths_m':list(lengths_m),'epsilon_r':epsilon_r,'intrinsic_density_m3':ni,'doping_m3':np.broadcast_to(dop(xx)[:,None,None],shape).tolist(),'temperature_k':temperature_k,'electron_mobility_m2_vs':mu_n,'hole_mobility_m2_vs':mu_p,'contacts':{'x_min':{'potential_v':u0*vt,'electron_density_m3':float(n0),'hole_density_m3':float(p0)},'x_max':{'potential_v':u1*vt,'electron_density_m3':float(n1),'hole_density_m3':float(p1)}}}
    return spec,{'potential_v':reference[0]*vt,'n_m3':ni*reference[2]*np.exp(reference[0]),'p_m3':ni*reference[3]*np.exp(-reference[0]),'x_max_current_a':float(I),'collocation_nodes':len(r.x),'max_collocation_residual':float(np.max(r.rms_residuals))}
