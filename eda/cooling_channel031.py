"""Bounded fully-developed eddy-viscosity channel heat and homogeneous equilibrium boiling."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,json,hashlib,argparse
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
from .spec import require,clean
def pos(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x) and x>0
def nonneg(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x) and x>=0
def channel(s: '_EDAAny') -> '_EDAAny':
    require(set(s)=={'half_gap_m','rho_kg_m3','nu_m2_s','cp_j_kgk','conductivity_w_mk','pressure_gradient_pa_m','heat_w_m3','wall_temperature_k','eddy_viscosity_m2_s','eddy_profile','turbulent_prandtl','nodes'},'Channel schema')
    h,rho,nu,cp,k,G,q,Tw,nt,profile,Pr,N=(s[x] for x in ('half_gap_m','rho_kg_m3','nu_m2_s','cp_j_kgk','conductivity_w_mk','pressure_gradient_pa_m','heat_w_m3','wall_temperature_k','eddy_viscosity_m2_s','eddy_profile','turbulent_prandtl','nodes'))
    require(all(pos(x) for x in (h,rho,nu,cp,k,Tw,Pr)) and all(nonneg(x) for x in (G,q,nt)) and profile in ('constant','wall_damped') and type(N)is int and 11<=N<=100001,'Channel input')
    y=np.linspace(0,h,N);et=np.full(N,nt) if profile=='constant' else nt*(1-y/h)**2
    # center y=0 symmetry, no-slip and isothermal at wall y=h.
    dv=G*y/(rho*(nu+et));dT=q*y/(k+rho*cp*et/Pr)
    U=cumulative_trapezoid(dv[::-1],y[::-1],initial=0)[::-1]*-1
    temp=Tw-cumulative_trapezoid(dT[::-1],y[::-1],initial=0)[::-1]
    wall_heat=q*h;wall_shear=G*h;require(np.min(U)>=-1e-14 and np.min(temp)>=Tw and abs(U[-1])<1e-14,'Channel boundary')
    return clean(dict(scope='1D fully developed planar channel with prescribed eddy viscosity and turbulent Prandtl, uniform volumetric heating; not general RANS CFD',y_m=y,velocity_m_s=U,temperature_k=temp,wall_heat_flux_w_m2=wall_heat,wall_shear_pa=wall_shear,mean_velocity_m_s=float(np.trapezoid(U,y)/h),momentum_residual_pa=float(np.max(abs(rho*(nu+et)*dv-G*y))),heat_flux_residual_w_m2=float(np.max(abs((k+rho*cp*et/Pr)*dT-q*y)))))
def boiling(s: '_EDAAny') -> '_EDAAny':
    require(set(s)=={'length_m','area_m2','mass_flow_kg_s','inlet_enthalpy_j_kg','saturated_liquid_enthalpy_j_kg','latent_heat_j_kg','rho_liquid_kg_m3','rho_vapor_kg_m3','heat_per_length_w_m','cells'},'Boiling schema')
    L,A,m,hin,hf,latent,rl,rv,q,N=(s[x] for x in ('length_m','area_m2','mass_flow_kg_s','inlet_enthalpy_j_kg','saturated_liquid_enthalpy_j_kg','latent_heat_j_kg','rho_liquid_kg_m3','rho_vapor_kg_m3','heat_per_length_w_m','cells'))
    require(all(pos(x) for x in (L,A,m,latent,rl,rv)) and rl>rv and nonneg(hin) and nonneg(hf) and nonneg(q) and type(N)is int and 1<=N<=100000,'Boiling bounds')
    require(hf<=hin<=hf+latent and hin+q*L/m<=hf+latent,'Saturated two-phase envelope; superheat/subcooling excluded')
    x=np.linspace(0,L,N+1);h=hin+q*x/m;quality=np.clip((h-hf)/latent,0,1);rho=1/((1-quality)/rl+quality/rv);vel=m/(A*rho);alpha=(quality/rv)/((1-quality)/rl+quality/rv)
    return clean(dict(scope='1D homogeneous equilibrium saturated boiling, prescribed heat, no slip/pressure-drop/boiling correlations',x_m=x,enthalpy_j_kg=h,vapor_mass_fraction=quality,void_fraction=alpha,mixture_density_kg_m3=rho,velocity_m_s=vel,energy_residual_w=abs(m*(h[-1]-hin)-q*L),mass_residual_kg_s=float(np.max(abs(A*rho*vel-m)))))
@_eda_instrument("cooling_channel031.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'analysis','controls'} and spec['analysis'] in ('channel','boiling'),'Cooling project')
    r={'channel':channel,'boiling':boiling}[spec['analysis']](spec['controls']);dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',r)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
