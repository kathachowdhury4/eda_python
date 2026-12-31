"""Rectangular PEC guide TE10 port FEM and lossless uniform-section scattering.
2D Neumann scalar modal eigenproblem; transmission matrices for same-section isotropic
dielectric layers. No general port discontinuity, conductor loss or radiation.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,cmath
import numpy as np
from scipy.constants import mu_0,epsilon_0,c as light_speed
from scipy.linalg import eigh
from .simulation_project import prepare_project,number
from .mesh_solver import assemble
from .spec import require,clean,result
from .geometry import geo
def cross_section(width: '_EDAAny',depth: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    x=np.linspace(0,width,nx+1);y=np.linspace(0,depth,ny+1)
    v=np.array([(a,b) for b in y for a in x]);tri=[]
    for j in range(ny):
        for i in range(nx):
            a=j*(nx+1)+i;b=a+1;c=a+nx+1;d=c+1;tri.extend([[a,b,d],[a,d,c]])
    t=np.array(tri);edges=v[t[:,1:]]-v[t[:,:1]];area=np.linalg.det(edges)/2
    require(min(area)>0,"Cross-section triangle orientation")
    inv=np.linalg.inv(edges.transpose(0,2,1));g=np.concatenate([-inv.sum(axis=1)[:,None,:],inv],axis=1)
    K=assemble(t,np.einsum("eia,eja,e->eij",g,g,area),len(v)).toarray()
    M=assemble(t,area[:,None,None]*(np.ones((3,3))+np.eye(3))/12,len(v)).toarray()
    lam,u=eigh(K,M);require(abs(lam[0])<1e-8*max(lam[-1],1.),"Neumann constant mode")
    ref=np.cos(math.pi*v[:,0]/width);mode=u[:,1];mac=float((mode@(M@ref))**2/(ref@(M@ref)))
    if mode@(M@ref)<0:mode=-mode
    require(mac>.90 and lam[1]>0,"Fundamental TE10 shape")
    res=np.linalg.norm(K@mode-lam[1]*M@mode)/max(np.linalg.norm(K@mode),1e-30)
    require(res<1e-6 and abs(mode@(M@mode)-1)<1e-8,"Port modal normalization")
    return lam[1],mode.reshape(ny+1,nx+1),mac,float(res),lam[2]
@_eda_instrument("waveguide_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,ls,mat=c["v"],c["t"],c["ls"],c["mat"]
    require(not c["is_import"] and p["width_m"]>p["depth_m"],"Rectangular guide with unique broad dimension")
    require(set(d)=={"relative_permittivity","relative_permeability","frequency_hz","port_epsilon_r","port_mu_r","analytic_reference"} and type(d["analytic_reference"]) is bool,"Waveguide controls")
    vals=[]
    for key in ("relative_permittivity","relative_permeability"):
        require(isinstance(d[key],dict) and set(d[key])=={l["name"] for l in ls},"EM layer properties")
        a=np.array([number(d[key][l["name"]]) for l in ls]);require(min(a)>0,"Positive guide medium");vals.append(a)
    er,mur=vals;ef=number(d["port_epsilon_r"]);mf=number(d["port_mu_r"]);require(ef>0 and mf>0,"Positive port medium")
    freq=d["frequency_hz"];require(isinstance(freq,list) and 1<=len(freq)<=100,"Frequency sweep size");freq=np.array([number(x) for x in freq]);require(min(freq)>0 and np.all(np.diff(freq)>0),"Positive increasing frequency")
    width=p["width_m"];depth=p["depth_m"];nx,ny,_=p["mesh"];lam,mode,mac,res,next_lam=cross_section(width,depth,nx,ny)
    exact_lam=(math.pi/width)**2;grade=100*max(0.,1-abs(math.sqrt(lam/exact_lam)-1));require(grade>=95,"TE10 cutoff reference")
    def params(w: '_EDAAny',e: '_EDAAny',m: '_EDAAny',kc: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        z=w*w*mu_0*epsilon_0*e*m-kc;require(z>0,"Section and port TE10 must propagate")
        beta=math.sqrt(z);return beta,w*mu_0*m/beta
    def response(w: '_EDAAny',kc: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        beta0,Z0=params(w,ef,mf,kc);A=np.eye(2,dtype=complex)
        for l,e,m in zip(ls,er,mur):
            beta,Z=params(w,e,m,kc);phase=beta*l["thickness_m"];cs=math.cos(phase);sn=math.sin(phase);A=A@np.array([[cs,1j*Z*sn],[1j*sn/Z,cs]])
        x,y,z,u=A.ravel();den=x+y/Z0+z*Z0+u;s11=(x+y/Z0-z*Z0-u)/den;s21=2/den;s22=(-x+y/Z0-z*Z0+u)/den;s12=2*np.linalg.det(A)/den
        require(abs(abs(s11)**2+abs(s21)**2-1)<1e-8 and abs(abs(s22)**2+abs(s12)**2-1)<1e-8 and abs(s12-s21)<1e-8,"Lossless scattering power/reciprocity")
        return s11,s21,s22,s12,Z0
    history=[]
    for f in freq:
        w=2*math.pi*f;require(w*w*mu_0*epsilon_0*ef*mf<next_lam,"Port above next numerical mode cutoff")
        s11,s21,s22,s12,Z=response(w,lam)
        def pair(x: '_EDAAny') -> 'list[_EDAAny]':return [float(x.real),float(x.imag)]
        row=dict(frequency_hz=f,s11=pair(s11),s21=pair(s21),s22=pair(s22),s12=pair(s12),reflection_power=abs(s11)**2,transmission_power=abs(s21)**2,port_impedance_ohm=Z,power_balance_error=abs(abs(s11)**2+abs(s21)**2-1))
        if d["analytic_reference"]:
            require(len(ls)==1,"Independent exact reference uses one uniform dielectric section")
            _,Z0=params(w,ef,mf,exact_lam);beta,Z1=params(w,er[0],mur[0],exact_lam)
            r=(Z1-Z0)/(Z1+Z0);prop=cmath.exp(-1j*beta*ls[0]["thickness_m"]);den=1-r*r*prop*prop
            r11=r*(1-prop*prop)/den;r21=(1-r*r)*prop/den
            error=max(abs(s11-r11),abs(s21-r21));sg=100*max(0.,1-error);require(sg>=95,"Independent multiple-reflection scattering reference")
            row.update(reference_s11=pair(r11),reference_s21=pair(r21),scattering_grade=sg)
        history.append(row)
    # Duplicate cross-section modal values along the geometric guide for display.
    ix=np.rint(v[:,0]/width*nx).astype(int);iy=np.rint(v[:,1]/depth*ny).astype(int);amp=mode[iy,ix];amp/=max(abs(amp))
    metrics=dict(numerical_cutoff_hz=math.sqrt(lam)*light_speed/(2*math.pi*math.sqrt(ef*mf)),analytic_cutoff_hz=light_speed/(2*width*math.sqrt(ef*mf)),cutoff_grade=grade,mode_assurance=mac,modal_residual=res,**history[-1])
    return clean(dict(metrics=metrics,history=history,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"TE10 longitudinal magnetic mode (relative)","unit":"normalized","nodal_values":amp}),qualification="not_industry_qualified"))
