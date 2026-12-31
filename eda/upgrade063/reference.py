"""Independent exact continuous manufactured field and carrier statistics."""
from typing import Any as _EDAAny
import numpy as np
from .poisson_boltzmann import manufactured,solve,KB,Q
def case(shape: '_EDAAny',lengths_m: '_EDAAny',amplitude: 'float'=.4,offset: 'float'=.1,epsilon_r: 'float'=11.7,ni: 'float'=1e16,temperature_k: 'float'=300.) -> 'dict[_EDAAny, _EDAAny]':
    p,ref=manufactured(shape,lengths_m,amplitude,offset,epsilon_r,ni,temperature_k);o=solve(**p);a=np.array(o['potential_v']);u=ref/(KB*temperature_k/Q);err=np.linalg.norm(a-ref)/max(np.linalg.norm(ref-offset*KB*temperature_k/Q),1e-300);nerr=np.linalg.norm(np.array(o['electron_density_m3'])-ni*np.exp(u))/np.linalg.norm(ni*np.exp(u));perr=np.linalg.norm(np.array(o['hole_density_m3'])-ni*np.exp(-u))/np.linalg.norm(ni*np.exp(-u));maxerr=max(err,nerr,perr,o['gauss_relative_error'])
    return dict(passed=bool(maxerr<=.05 and o['normalized_residual_history'][-1]<=1e-9),grade=float(100*(1-maxerr)),potential_relative_l2=float(err),electron_relative_l2=float(nerr),hole_relative_l2=float(perr),gauss_error=o['gauss_relative_error'],dofs=o['cell_dofs'],iterations=o['newton_iterations'])
def uniform(shape: 'tuple[_EDAAny, ...]'=(8,9,10),doping: 'float'=1e20,ni: 'float'=1e16) -> 'dict[_EDAAny, _EDAAny]':
    u=float(np.arcsinh(doping/(2*ni)));v=u*KB*300/Q;p=dict(shape=list(shape),lengths_m=[1e-6]*3,epsilon_r=11.7,intrinsic_density_m3=ni,doping_m3=doping,temperature_k=300.,contacts_v={'x_min':v,'x_max':v});o=solve(**p);err=float(np.max(abs(np.array(o['potential_v'])-v)));return dict(passed=err<=1e-12,grade=100. if err<=1e-12 else 0.,max_potential_error_v=err,dofs=o['cell_dofs'])
def layered(shape: 'tuple[_EDAAny, ...]'=(12,7,8),voltage: 'float'=.01,epsilon: 'tuple[_EDAAny, ...]'=(4.,12.)) -> 'dict[_EDAAny, _EDAAny]':
    from .poisson_boltzmann import EPS0
    N=shape[0];assert N%2==0;length=1e-6;dx=length/N;er=np.ones(shape)*epsilon[0];er[N//2:]=epsilon[1]
    p=dict(shape=list(shape),lengths_m=[length,8e-7,9e-7],epsilon_r=er.tolist(),intrinsic_density_m3=1.,doping_m3=0.,temperature_k=300.,contacts_v={'x_min':0.,'x_max':voltage},initial_potential_v=voltage/2)
    o=solve(**p);x=(np.arange(N)+.5)*dx;d=voltage/(length/2/epsilon[0]+length/2/epsilon[1]);ref=d*(np.minimum(x,length/2)/epsilon[0]+np.maximum(x-length/2,0)/epsilon[1]);err=np.linalg.norm(np.array(o['potential_v'])[:,0,0]-ref)/np.linalg.norm(ref);flux=EPS0*d*p['lengths_m'][1]*p['lengths_m'][2];ef=abs(abs(o['contact_flux_c']['x_min'])-flux)/abs(flux);e=max(float(err),float(ef),o['gauss_relative_error'])
    return dict(passed=e<=1e-6,grade=100*(1-e),potential_relative_l2=float(err),displacement_flux_relative_error=float(ef),gauss_error=o['gauss_relative_error'],dofs=o['cell_dofs'])
def junction(nx: 'int'=32,ny: 'int'=5,nz: 'int'=6,doping: 'float'=1e18,ni: 'float'=1e16) -> 'dict[_EDAAny, _EDAAny]':
    from scipy.integrate import solve_bvp
    from .poisson_boltzmann import EPS0
    L=4e-7;vt=KB*300/Q;epsilon=11.7*EPS0;scale=L*L*Q/(epsilon*vt);x=(np.arange(nx)+.5)/nx;profile=lambda z:doping*np.tanh((z-.5)/.09);D=np.broadcast_to(profile(x)[:,None,None],(nx,ny,nz));a,b=np.arcsinh(profile(np.array([0.,1.]))/(2*ni))
    p=dict(shape=[nx,ny,nz],lengths_m=[L,2e-7,2e-7],epsilon_r=11.7,intrinsic_density_m3=ni,doping_m3=D.tolist(),temperature_k=300.,contacts_v={'x_min':float(vt*a),'x_max':float(vt*b)})
    out=solve(**p)
    grid=np.linspace(0,1,501);u=np.arcsinh(profile(grid)/(2*ni));init=np.vstack([u,np.gradient(u,grid)])
    def ode(z: '_EDAAny',y: '_EDAAny') -> '_EDAAny':return np.vstack([y[1],scale*(2*ni*np.sinh(y[0])-profile(z))])
    def bc(ya: '_EDAAny',yb: '_EDAAny') -> '_EDAAny':return np.array([ya[0]-a,yb[0]-b])
    ref=solve_bvp(ode,bc,grid,init,tol=1e-8,max_nodes=12000);assert ref.success
    target=ref.sol(x)[0]*vt;actual=np.array(out['potential_v'])[:,ny//2,nz//2];err=float(np.linalg.norm(actual-target)/np.linalg.norm(target));monotone=bool(np.min(np.diff(actual))>=-1e-12)
    return dict(passed=err<=.05 and monotone,grade=100*(1-err),potential_relative_l2=err,monotone=monotone,gauss_error=out['gauss_relative_error'],dofs=out['cell_dofs'])
