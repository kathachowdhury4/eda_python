"""Independent continuum intrinsic illuminated slab with recombination.
Equal mobilities, equal intrinsic contact densities, zero field, n=p.
The candidate solves full 3D Poisson and both SG continuity equations;
the independent reference uses only 1D nonlinear collocation.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy.integrate import solve_bvp
from ..upgrade063.poisson_boltzmann import Q,KB
from ..spec import require

def illuminated_slab(shape: '_EDAAny',lengths_m: '_EDAAny',ni: 'float'=1e18,generation_m3_s: 'float'=1e25,temperature_k: 'float'=300.,mobility: 'float'=.1,tau_s: 'float'=1e-7,radiative_m3_s: 'float'=1e-17,auger_m6_s: 'float'=1e-43) -> 'tuple[_EDAAny, ...]':
    require(ni>0 and tau_s>0 and mobility>0 and generation_m3_s>=0 and radiative_m3_s>=0 and auger_m6_s>=0,'Slab reference parameters')
    L=lengths_m[0];area=lengths_m[1]*lengths_m[2];D=mobility*KB*temperature_k/Q
    material={'tau_n_s':tau_s,'tau_p_s':tau_s,'n1_m3':ni,'p1_m3':ni,'radiative_m3_s':radiative_m3_s,'auger_n_m6_s':auger_m6_s,'auger_p_m6_s':auger_m6_s}
    def reaction(y: '_EDAAny') -> '_EDAAny':
        # With n=p, intrinsic trap, equal lifetimes:
        # SRH=(n-ni)/(2*tau), plus B(n²-ni²)+2C n(n²-ni²).
        n=ni*y
        return (n-ni)/(2*tau_s)+radiative_m3_s*(n*n-ni*ni)+2*auger_m6_s*n*(n*n-ni*ni)
    factor=L*L/(D*ni)
    def ode(x: '_EDAAny',y: '_EDAAny') -> '_EDAAny':return np.vstack((y[1],factor*(reaction(y[0])-generation_m3_s)))
    def bc(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return np.array([a[0]-1.,b[0]-1.])
    x=np.linspace(0,1,201);guess=1+factor*generation_m3_s*x*(1-x)/2
    r=solve_bvp(ode,bc,x,np.vstack([guess,factor*generation_m3_s*(1-2*x)/2]),tol=1e-9,max_nodes=20000)
    require(r.success and np.all(r.y[0]>0),'Independent illuminated slab collocation failed')
    xx=(np.arange(shape[0])+.5)/shape[0];dens=ni*r.sol(xx)[0]
    flux_left=D*ni/L*r.sol(0.)[1]*area;flux_right=-D*ni/L*r.sol(1.)[1]*area
    spec={'shape':list(shape),'lengths_m':list(lengths_m),'epsilon_r':11.7,'intrinsic_density_m3':ni,'doping_m3':0.,'temperature_k':temperature_k,'electron_mobility_m2_vs':mobility,'hole_mobility_m2_vs':mobility,'contacts':{k:{'potential_v':0.,'electron_density_m3':ni,'hole_density_m3':ni} for k in ('x_min','x_max')},'generation_m3_s':generation_m3_s,'recombination':material,'max_iterations':200}
    reference={'density_m3':dens,'rate_m3_s':reaction(dens/ni),'electron_contact_current_a':{'x_min':-Q*flux_left,'x_max':-Q*flux_right},'hole_contact_current_a':{'x_min':Q*flux_left,'x_max':Q*flux_right},'integrated_recombination_particles_s':generation_m3_s*L*area-flux_left-flux_right,'max_collocation_residual':float(np.max(r.rms_residuals))}
    return spec,reference

def recombining_junction(shape: '_EDAAny',lengths_m: '_EDAAny',doping_amplitude: 'float'=2e19,transition: 'float'=.12,ni: 'float'=1e17,bias: 'float'=.03,temperature_k: 'float'=300.,mu_n: 'float'=.14,mu_p: 'float'=.045,generation_m3_s: 'float'=1e23,tau_s: 'float'=1e-7,radiative_m3_s: 'float'=1e-17,auger_m6_s: 'float'=1e-43) -> 'tuple[_EDAAny, ...]':
    from ..upgrade063.poisson_boltzmann import EPS0
    from scipy.integrate import quad
    import math
    require(doping_amplitude>0 and .02<=transition<=.4 and ni>0 and tau_s>0,'Recombining junction reference envelope')
    L=lengths_m[0];area=lengths_m[1]*lengths_m[2];vt=KB*temperature_k/Q;Dn=mu_n*vt;Dp=mu_p*vt
    dop=lambda x:doping_amplitude*np.tanh((x-.5)/transition)
    def neutral(d: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        major=(abs(d)+math.hypot(d,2*ni))/2;minor=ni*ni/major
        return (major,minor) if d>=0 else (minor,major)
    d0,d1=float(dop(0)),float(dop(1));n0,p0=neutral(d0);n1,p1=neutral(d1)
    u0=math.asinh(d0/(2*ni));u1=math.asinh(d1/(2*ni))+bias/vt
    f0,f1=n0/ni*math.exp(-u0),n1/ni*math.exp(-u1);g0,g1=p0/ni*math.exp(u0),p1/ni*math.exp(u1)
    coef=Q*L**2*ni/(EPS0*11.7*vt)
    def react(n: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
        return (n*p-ni*ni)*(1/(tau_s*(n+p+2*ni))+radiative_m3_s+auger_m6_s*(n+p))
    def ode(x: '_EDAAny',y: '_EDAAny') -> '_EDAAny':
        u,du,f,g,jn,jp=y;n=ni*f*np.exp(u);p=ni*g*np.exp(-u);R=react(n,p)
        return np.vstack((du,coef*((n-p-dop(x))/ni),-jn*np.exp(-u),-jp*np.exp(u),(generation_m3_s-R)*L*L/(Dn*ni),(generation_m3_s-R)*L*L/(Dp*ni)))
    def bc(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return np.array([a[0]-u0,b[0]-u1,a[2]-f0,b[2]-f1,a[3]-g0,b[3]-g1])
    x=np.linspace(0,1,201);u=u0+(u1-u0)*x;f=f0+(f1-f0)*x;g=g0+(g1-g0)*x
    jn=(f0-f1)/quad(lambda z:math.exp(-(u0+(u1-u0)*z)),0,1)[0];jp=(g0-g1)/quad(lambda z:math.exp(u0+(u1-u0)*z),0,1)[0]
    r=solve_bvp(ode,bc,x,np.vstack((u,np.full_like(x,u1-u0),f,g,np.full_like(x,jn),np.full_like(x,jp))),tol=1e-8,max_nodes=25000)
    require(r.success and np.min(r.y[2:4])>0,'Independent recombining junction continuum reference failed')
    xx=(np.arange(shape[0])+.5)/shape[0];y=r.sol(xx);n=ni*y[2]*np.exp(y[0]);p=ni*y[3]*np.exp(-y[0])
    ec={};hc={}
    for label,pos,sign in [('x_min',0.,-1),('x_max',1.,1)]:
        state=r.sol(pos);ec[label]=float(-Q*sign*state[4]*Dn*ni*area/L);hc[label]=float(Q*sign*state[5]*Dp*ni*area/L)
    spec={'shape':list(shape),'lengths_m':list(lengths_m),'epsilon_r':11.7,'intrinsic_density_m3':ni,'doping_m3':np.broadcast_to(dop(xx)[:,None,None],shape).tolist(),'temperature_k':temperature_k,'electron_mobility_m2_vs':mu_n,'hole_mobility_m2_vs':mu_p,'contacts':{'x_min':{'potential_v':u0*vt,'electron_density_m3':n0,'hole_density_m3':p0},'x_max':{'potential_v':u1*vt,'electron_density_m3':n1,'hole_density_m3':p1}},'generation_m3_s':generation_m3_s,'recombination':{'tau_n_s':tau_s,'tau_p_s':tau_s,'n1_m3':ni,'p1_m3':ni,'radiative_m3_s':radiative_m3_s,'auger_n_m6_s':auger_m6_s,'auger_p_m6_s':auger_m6_s},'max_iterations':200}
    total=quad(lambda x:float(react(ni*r.sol(x)[2]*math.exp(r.sol(x)[0]),ni*r.sol(x)[3]*math.exp(-r.sol(x)[0]))),0,1,epsabs=1e-6,epsrel=1e-8)[0]*L*area
    return spec,{'potential_v':y[0]*vt,'electron_density_m3':n,'hole_density_m3':p,'rate_m3_s':react(n,p),'electron_contact_current_a':ec,'hole_contact_current_a':hc,'integrated_recombination_particles_s':float(total),'max_collocation_residual':float(np.max(r.rms_residuals))}
