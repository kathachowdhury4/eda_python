"""Independent-reference, bounded optical, TCAD, RLGC and absorbing-wave models."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from .spec import require,clean
EPS0=8.8541878128e-12;MU0=1.25663706212e-6
def positive(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x) and x>0
def grade(actual: '_EDAAny',reference: '_EDAAny') -> '_EDAAny':
    require(math.isfinite(actual) and math.isfinite(reference),'Finite reference');return None if reference==0 else max(0.,100*(1-abs(actual-reference)/abs(reference)))
def optical(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'core_index','clad_index','core_width_m','wavelength_m','clad_extent_m','nodes'},'Optical schema')
    n1,n2,w,lam,ext,N=(spec[k] for k in ('core_index','clad_index','core_width_m','wavelength_m','clad_extent_m','nodes'))
    require(all(positive(x) for x in (n1,n2,w,lam,ext)) and n1>n2 and type(N)is int and 101<=N<=10001 and N%2==1,'Slab model bounds')
    k0=2*math.pi/lam;a=w/2;V=k0*a*math.sqrt(n1*n1-n2*n2)
    require(.1<V<math.pi/2 and ext>=4*w,'Single-mode symmetric TE slab with sufficient cladding')
    L=a+ext;x=np.linspace(-L,L,N);dx=x[1]-x[0];require(dx<=w/10,'Resolve core thickness')
    # finite-volume averaged index squared at the discontinuity, centered second difference
    frac=np.maximum(0,np.minimum(x[1:-1]+dx/2,a)-np.maximum(x[1:-1]-dx/2,-a))/dx
    index2=n2*n2+(n1*n1-n2*n2)*frac
    vals,vecs=eigh_tridiagonal(k0*k0*index2-2/dx**2,np.full(N-3,1/dx**2),select='i',select_range=(N-3,N-3))
    beta=math.sqrt(vals[0]);neff=beta/k0;require(n2<neff<n1,'Bound fundamental optical mode')
    u=brentq(lambda u:u*math.tan(u)-math.sqrt(V*V-u*u),1e-12,min(V,math.pi/2)-1e-12)
    exact=math.sqrt(n1*n1-(u/(a*k0))**2);g=grade(neff-n2,exact-n2);require(g is not None and g>=95,'Optical reference relative to confinement offset')
    field=np.r_[0.,vecs[:,0],0.];field=np.abs(field)/math.sqrt(np.sum(field**2)*dx)
    return clean(dict(scope='symmetric step-index planar TE0 finite-difference eigenmode; no 3D photonics',effective_index=neff,reference_effective_index=exact,grade=g,normalization=float(np.sum(field**2)*dx),x_m=x,mode=field))
def tcad(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'length_m','relative_permittivity','nodes','doping_m3','voltage_left_v','voltage_right_v'},'TCAD Poisson schema')
    L,er,N=(spec[k] for k in ('length_m','relative_permittivity','nodes'));d=spec['doping_m3'];lo,hi=(spec[k] for k in ('voltage_left_v','voltage_right_v'))
    require(positive(L) and positive(er) and type(N)is int and 5<=N<=100001 and isinstance(d,list) and len(d)==N-1 and all(type(v) in (int,float) and math.isfinite(v) for v in d) and all(type(v) in (int,float) and math.isfinite(v) for v in (lo,hi)),'Poisson inputs')
    dx=L/(N-1);eps=er*EPS0;rho=np.asarray(d)*1.602176634e-19;rhs=(rho[:-1]+rho[1:])/2*dx**2/eps;rhs[0]+=lo;rhs[-1]+=hi
    z=spsolve(diags([-np.ones(N-3),2*np.ones(N-2),-np.ones(N-3)],[-1,0,1],format='csc'),rhs);v=np.r_[lo,z,hi]
    require(np.isfinite(v).all(),'Poisson result');E=-np.diff(v)/dx;err=np.max(abs(eps*np.diff(E)/dx-(rho[:-1]+rho[1:])/2))
    require(err<=1e-6*max(np.max(abs(rho)),1e-12)+1e-12,'Discrete Gauss law')
    return clean(dict(scope='1D fixed ionized doping electrostatic Poisson; no mobile-carrier self-consistent transport',potential_v=v,electric_field_v_m=E,gauss_law_residual_c_m3=err,x_m=np.linspace(0,L,N)))
def rlgc(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'inner_radius_m','outer_radius_m','conductivity_s_m','relative_permittivity','relative_permeability','loss_tangent','length_m','frequencies_hz'},'RLGC coax schema')
    a,b,sigma,er,mur,tan,L,fs=(spec[k] for k in ('inner_radius_m','outer_radius_m','conductivity_s_m','relative_permittivity','relative_permeability','loss_tangent','length_m','frequencies_hz'))
    require(all(positive(x) for x in (a,b,sigma,er,mur,L)) and a<b and type(tan) in (int,float) and 0<=tan<1 and isinstance(fs,list) and 1<=len(fs)<=10000 and all(positive(f) for f in fs),'Coax bounds')
    mu=MU0*mur;eps=EPS0*er;log=math.log(b/a);ind=mu/(2*math.pi)*log;cap=2*math.pi*eps/log;rows=[]
    for f in fs:
        w=2*math.pi*f;skin=math.sqrt(2/(w*mu*sigma));require(skin<=a/10 and skin<=b/10,'High-frequency skin-effect approximation domain')
        surface=1/(sigma*skin);R=surface/(2*math.pi)*(1/a+1/b);G=w*cap*tan;Z=R+1j*w*ind;Y=G+1j*w*cap
        gamma=np.sqrt(Z*Y);zc=np.sqrt(Z/Y);require(gamma.real>=0 and zc.real>0,'Passive line')
        transfer=np.exp(-gamma*L)
        rows.append(dict(frequency_hz=f,resistance_ohm_m=R,inductance_h_m=ind,conductance_s_m=G,capacitance_f_m=cap,attenuation_np_m=gamma.real,phase_rad_m=gamma.imag,impedance_real_ohm=zc.real,impedance_imag_ohm=zc.imag,matched_transfer_magnitude=abs(transfer),skin_depth_m=skin))
    return clean(dict(scope='TEM coax high-frequency skin limit, thick conductors, homogeneous dielectric; not arbitrary 3D extraction',rows=rows))
def wave(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'length_m','speed_m_s','nodes','courant','steps','boundary','pulse_center_m','pulse_width_m'},'Wave schema')
    L,c,N,S,steps,bound,x0,width=(spec[k] for k in ('length_m','speed_m_s','nodes','courant','steps','boundary','pulse_center_m','pulse_width_m'))
    require(positive(L) and positive(c) and type(N)is int and 101<=N<=20001 and positive(S) and S<=1 and type(steps)is int and 1<=steps<=100000 and steps*N<=2e7 and bound in ('mur','dirichlet') and positive(x0) and positive(width) and 5*width<x0<L-5*width,'Wave domain')
    dx=L/(N-1);dt=S*dx/c;x=np.linspace(0,L,N);u0=np.exp(-((x-x0)/width)**2);prev=np.exp(-((x-x0+c*dt)/width)**2);u=u0.copy();k=(S-1)/(S+1)
    if bound=='dirichlet':prev[[0,-1]]=0;u[[0,-1]]=0
    peak=0.
    for i in range(steps):
        y=np.empty_like(u);y[1:-1]=2*u[1:-1]-prev[1:-1]+S*S*(u[2:]-2*u[1:-1]+u[:-2])
        if bound=='mur':y[0]=u[1]+k*(y[1]-u[0]);y[-1]=u[-2]+k*(y[-2]-u[-1])
        else:y[[0,-1]]=0
        prev,u=u,y;peak=max(peak,float(np.max(abs(u))))
    require(np.isfinite(u).all() and peak<3,'Wave stability');exact=np.exp(-((x-x0-c*steps*dt)/width)**2)
    return clean(dict(scope='1D scalar wave Mur ABC; no 3D Maxwell PML',time_s=steps*dt,x_m=x,field=u,exact_free_space=exact,normalized_rms_error=float(np.linalg.norm(u-exact)/max(np.linalg.norm(u0),1e-30)),residual_energy_ratio=float(np.sum(u*u)/np.sum(u0*u0))))
@_eda_instrument("field_models030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'analysis','controls'} and spec['analysis'] in ('optical','tcad','rlgc','wave'),'Field project schema')
    r={'optical':optical,'tcad':tcad,'rlgc':rlgc,'wave':wave}[spec['analysis']](spec['controls']);dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',r)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
@_eda_instrument("field_models030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
