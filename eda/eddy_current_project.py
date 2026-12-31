"""Time-harmonic magnetoquasistatic conductive slab, 3D scalar tetrahedral diffusion.
Tangential E field, prescribed opposite planar amplitudes E(0)=E0, E(L)=0.
Lateral symmetry (natural conditions); no coils, general vector fields or exterior domain.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import cmath,math
import numpy as np
from scipy.constants import mu_0,epsilon_0
from scipy.sparse.linalg import spsolve
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .spec import require,clean,result
from .geometry import geo

@_eda_instrument("eddy_current_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True,max_nx=160)
    require(not c['is_import'] and len(c['ls'])==1,'Homogeneous rectangular slab only')
    require(set(d)=={'frequency_hz','relative_permeability','drive_v_m','analytic_reference'} and type(d['analytic_reference']) is bool,'Skin effect control schema')
    f=number(d['frequency_hz']);mur=number(d['relative_permeability']);amp=number(d['drive_v_m'])
    require(f>0 and mur>0 and amp>=0,'Positive frequency/permeability, nonnegative drive')
    sigma=float(c['ls'][0]['sigma_s_m']);mu=mu_0*mur;omega=2*math.pi*f
    require(omega*epsilon_0/sigma<.001,'Outside magnetoquasistatic approximation')
    L,W,H=c['extent'];A=W*H;beta=omega*mu*sigma*L**2
    require(0<beta<=512,'Dimensionless skin diffusion range (0,512]')
    v,t,vol,g,_=tetra_data(c['v'],c['t']);n=len(v)
    # Physical assembly scaled by L to keep units of the numerical reaction well-conditioned.
    K=assemble(t,np.einsum('tij,tkj->tik',g,g)*vol[:,None,None]*L,n)
    M=assemble(t,vol[:,None,None]*(np.ones((4,4))+np.eye(4))/20/L,n)
    B=K+1j*beta*M
    lo=np.where(v[:,0]==0)[0];hi=np.where(v[:,0]==L)[0];fixed=np.r_[lo,hi];free=np.setdiff1d(np.arange(n),fixed)
    require(len(lo)>0 and len(hi)>0 and len(free)>0,'Slab requires interior and boundary nodes')
    # Unit solution preserves meaningful verification even at zero operating amplitude.
    E=np.zeros(n,complex);E[lo]=1.;E[free]=spsolve(B[free][:,free],-B[free][:,fixed]@E[fixed])
    r=B@E;require(np.isfinite(E).all(),'Non-finite diffusion solution')
    reaction=sum(r[lo]);stiff=float(np.vdot(E,K@E).real);mass=float(np.vdot(E,M@E).real)
    residual=float(np.max(np.abs(r[free])));balance=abs(reaction-complex(stiff,beta*mass))
    require(residual<=1e-8*max(abs(reaction),1e-20) and balance<=1e-8*max(abs(reaction),1e-20),'Complex residual/energy balance')
    power=.5*sigma*mass*L*amp**2
    boundary_power=reaction.imag*amp**2/(2*omega*mu*L)
    require(abs(power-boundary_power)<=1e-8*max(power,1e-20)+1e-15,'Joule loss / boundary flux balance')
    refs={}
    if d['analytic_reference']:
        a=math.sqrt(beta/2);k=complex(a,a)
        exact_reaction=A*k*cmath.cosh(k)/cmath.sinh(k)
        # Integral of |sinh(k(1-x/L))/sinh(k)|^2 over normalized thickness.
        exact_mass=A/3 if a<1e-4 else A*(math.sinh(2*a)-math.sin(2*a))/(2*a*(math.cosh(2*a)-math.cos(2*a)))
        # For extremely small beta avoid cancellation of cosh minus cos.
        err_r=abs(reaction/exact_reaction-1);err_m=abs(mass/exact_mass-1)
        grade=100*max(0.,1-max(err_r,err_m));require(grade>=95,'Skin diffusion analytical reference below grade 95')
        refs=dict(grade=grade,reference_loss_w=.5*sigma*L*exact_mass*amp**2,relative_reaction_error=err_r,relative_loss_integral_error=err_m,reference_normalized_reaction=[exact_reaction.real,exact_reaction.imag])
    metrics=dict(frequency_hz=f,skin_depth_m=math.sqrt(2/(omega*mu*sigma)),dimensionless_diffusion=beta,joule_loss_w=power,boundary_power_w=boundary_power,unit_reaction_real=float(reaction.real),unit_reaction_imag=float(reaction.imag),unit_energy_balance=float(balance),unit_free_residual=residual)
    field=result(metrics,geometry=geo(v,t),field={'name':'Tangential AC electric field magnitude','unit':'V/m','nodal_values':abs(E)*amp,'real_v_m':E.real*amp,'imag_v_m':E.imag*amp,'current_density_a_m2':sigma*abs(E)*amp})
    return clean(dict(metrics=metrics,analytic_references=refs,field=field,qualification='not_industry_qualified'))
