"""Independent voltage-biased analytic constant-field and equilibrium checks."""
from typing import Any as _EDAAny
import numpy as np
from .transport import solve
from ..upgrade063.poisson_boltzmann import KB,Q
def analytic(shape: 'tuple[_EDAAny, ...]'=(12,6,7),voltage: 'float'=.03,carrier: 'str'='electron',nleft: 'float'=1e18,nright: 'float'=3e18,mu: 'float'=.04) -> 'dict[_EDAAny, _EDAAny]':
    L=1e-6;T=300.;vt=KB*T/Q;u=(1 if carrier=='electron' else -1)*voltage/vt;nx=shape[0];x=(np.arange(nx)+.5)/nx
    B=(nright-nleft)/np.expm1(u) if u else 0.;A=nleft-B;ref=A+B*np.exp(u*x) if u else nleft+(nright-nleft)*x;potential=np.broadcast_to((voltage*x)[:,None,None],shape)
    p=dict(shape=list(shape),lengths_m=[L,.7e-6,.9e-6],potential_v=potential.tolist(),temperature_k=T,mobility_m2_vs=mu,carrier=carrier,contacts={'x_min':dict(potential_v=0.,density_m3=nleft),'x_max':dict(potential_v=voltage,density_m3=nright)})
    o=solve(**p);actual=np.array(o['density_m3'])[:,0,0];err=np.linalg.norm(actual-ref)/np.linalg.norm(ref)
    flux=mu*vt*u/L*A if u else -mu*vt*(nright-nleft)/L;expected=flux*p['lengths_m'][1]*p['lengths_m'][2];e=abs(o['contact_outward_particles_s']['x_max']-expected)/max(abs(expected),mu*vt*nleft/L*p['lengths_m'][1]*p['lengths_m'][2]*1e-8);maxerr=max(float(err),float(e))
    return dict(passed=bool(maxerr<=1e-6),grade=100*(1-maxerr),density_l2=float(err),flux_error=float(e),linear_residual=o['linear_relative_residual'],dofs=o['dofs'])
def equilibrium(shape: 'tuple[_EDAAny, ...]'=(8,9,10),carrier: 'str'='electron') -> 'dict[_EDAAny, _EDAAny]':
    x,y,z=np.indices(shape);u=.8*np.sin(np.pi*(x+.5)/shape[0])*np.sin(np.pi*(y+.5)/shape[1])*np.sin(np.pi*(z+.5)/shape[2]);vt=KB*300/Q;sgn=1 if carrier=='electron' else -1;N=1e18
    p=dict(shape=list(shape),lengths_m=[1e-6]*3,potential_v=(sgn*vt*u).tolist(),temperature_k=300.,mobility_m2_vs=.04,carrier=carrier,contacts={'x_min':dict(potential_v=0.,density_m3=N),'x_max':dict(potential_v=0.,density_m3=N)})
    o=solve(**p);ref=N*np.exp(u);e=float(np.linalg.norm(np.array(o['density_m3'])-ref)/np.linalg.norm(ref));return dict(passed=e<1e-9,grade=100*(1-e),density_l2=e,dofs=o['dofs'])
