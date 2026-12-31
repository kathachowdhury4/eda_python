"""3D nonlinear semiconductor equilibrium TCAD: cell-centred finite volumes.
Poisson-Boltzmann, nondegenerate equilibrium carrier statistics, heterogeneous
permittivity, fixed signed ionized dopants, Dirichlet contacts and insulating
faces. No transport currents, degeneracy, quantum or transient calibration.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,cg
from ..spec import require
EPS0=8.8541878128e-12
Q=1.602176634e-19
KB=1.380649e-23
FACES=('x_min','x_max','y_min','y_max','z_min','z_max')

def _array(x: '_EDAAny',shape: '_EDAAny',pos: 'bool'=False) -> '_EDAAny':
    a=np.asarray(x,float)
    if a.ndim==0:a=np.full(shape,float(a))
    require(a.shape==tuple(shape) and np.isfinite(a).all() and (not pos or (a>0).all()),'Material or doping shape')
    return a
def solve(shape: '_EDAAny',lengths_m: '_EDAAny',epsilon_r: '_EDAAny',intrinsic_density_m3: '_EDAAny',doping_m3: '_EDAAny',temperature_k: 'float | int',contacts_v: '_EDAAny',initial_potential_v: '_EDAAny'=None,tol: 'float'=1e-9,max_iterations: 'int'=80) -> 'dict[_EDAAny, _EDAAny]':
    require(len(shape)==len(lengths_m)==3 and all(type(n)is int and 3<=n<=128 for n in shape) and math.prod(shape)<=250000 and all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in lengths_m),'3D TCAD grid budget')
    require(type(temperature_k) in (int,float) and 150<=temperature_k<=600 and 1e-12<=tol<=1e-6 and type(max_iterations)is int and 1<=max_iterations<=200,'Thermal/Newton scope')
    require(isinstance(contacts_v,dict) and set(contacts_v)<=set(FACES) and any(x is not None for x in contacts_v.values()),'At least one Dirichlet contact required')
    shape=tuple(shape);h=np.array(lengths_m)/shape;volume=float(np.prod(h));vt=KB*temperature_k/Q;eps=EPS0*_array(epsilon_r,shape,True);ni=_array(intrinsic_density_m3,shape,True);dop=_array(doping_m3,shape);N=math.prod(shape)
    # Normalize the differential operator to a characteristic inverse length².
    scale=float(np.median(eps))/float(max(h))**2;idx=np.arange(N).reshape(shape);rr=[];cc=[];aa=[];rhs=np.zeros(N);diag=np.zeros(N);boundary=[]
    for a in range(3):
        l=[slice(None)]*3;r=l.copy();l[a]=slice(0,-1);r[a]=slice(1,None);l,r=tuple(l),tuple(r)
        el,er=eps[l],eps[r];coef=2*el*er/(el+er)/h[a]**2/scale;I,J=idx[l].ravel(),idx[r].ravel();v=coef.ravel()
        rr.extend([I,J]);cc.extend([J,I]);aa.extend([-v,-v]);np.add.at(diag,I,v);np.add.at(diag,J,v)
        for side in (0,1):
            name=FACES[2*a+side];value=contacts_v.get(name);sl=[slice(None)]*3;sl[a]=0 if side==0 else -1;sl=tuple(sl)
            if value is None:continue
            bc=_array(value,eps[sl].shape)/vt;require(np.max(abs(bc))<=60,'Contact potential outside Boltzmann envelope')
            c=2*eps[sl]/h[a]**2/scale;ids=idx[sl].ravel();np.add.at(diag,ids,c.ravel());rhs[ids]+=c.ravel()*bc.ravel();boundary.append((a,side,sl,bc,c))
    rr.append(np.arange(N));cc.append(np.arange(N));aa.append(diag);A=coo_matrix((np.concatenate(aa),(np.concatenate(rr),np.concatenate(cc))),shape=(N,N)).tocsr();lam=Q*ni.ravel()/(vt*scale);D=Q*dop.ravel()/(vt*scale)
    u=np.arcsinh(dop.ravel()/(2*ni.ravel())) if initial_potential_v is None else _array(initial_potential_v,shape).ravel()/vt
    require(np.max(abs(u))<=60,'Initial potential outside reduced statistics')
    reference_scale=max(float(np.max(abs(rhs))),float(np.max(abs(D))),float(np.max(lam)),1.)
    def residual(x: '_EDAAny') -> '_EDAAny':return A@x-rhs+2*lam*np.sinh(x)-D
    def energy(x: '_EDAAny') -> 'float':
        return float(.5*x@(A@x)-rhs@x+2*lam@np.cosh(x)-D@x)
    hist=[];linear_res=[];line_search=[]
    for it in range(1,max_iterations+1):
        F=residual(u);norm=float(np.linalg.norm(F,np.inf)/reference_scale);hist.append(norm)
        if norm<=tol:break
        J=A+diags(2*lam*np.cosh(u))
        if N<=30000:delta=spsolve(J,-F)
        else:
            from scipy.sparse.linalg import LinearOperator
            dJ=J.diagonal();pre=LinearOperator((N,N),matvec=lambda x:x/dJ);delta,info=cg(J,-F,M=pre,rtol=min(1e-8,tol*.1),maxiter=1500);require(info==0,'TCAD CG convergence')
        require(np.isfinite(delta).all(),'TCAD Jacobian singular')
        linear_res.append(float(np.linalg.norm(J@delta+F)/max(np.linalg.norm(F),1e-300)))
        base=energy(u);slope=float(F@delta);step=1.
        for trial in range(35):
            v=u+step*delta
            if np.max(abs(v))<=60 and (energy(v)<=base+1e-4*step*slope or np.linalg.norm(residual(v),np.inf)<np.linalg.norm(F,np.inf)*(1-1e-4*step)):break
            step*=.5
        else:raise ValueError('TCAD Newton line search failed')
        u=v;line_search.append(step)
    else:raise ValueError('TCAD nonlinear convergence limit')
    u=u.reshape(shape);phi=vt*u;n=ni*np.exp(u);p=ni*np.exp(-u);rho=Q*(p-n+dop);flux=0.;face_flux={};bcmap={(a,side):bc for a,side,sl,bc,c in boundary};E=[]
    for a in range(3):
        # Centered derivative using a reflected ghost at prescribed contact.
        left=np.roll(phi,1,axis=a);right=np.roll(phi,-1,axis=a)
        for side in (0,1):
            sl=[slice(None)]*3;sl[a]=0 if side==0 else -1;sl=tuple(sl);bc=bcmap.get((a,side));ghost=phi[sl] if bc is None else 2*vt*bc-phi[sl]
            if side==0:left[sl]=ghost
            else:right[sl]=ghost
            current=0. if bc is None else float(np.sum(2*eps[sl]*(phi[sl]-vt*bc)/h[a])*(volume/h[a]));face_flux[FACES[2*a+side]]=current;flux+=current
        E.append(-(right-left)/(2*h[a]))
    net=float(rho.sum()*volume);gauss=abs(flux-net)/max(sum(abs(x) for x in face_flux.values()),abs(flux),abs(net),float(np.sum(abs(rho))*volume),1e-30)
    require(gauss<=max(1e-6,10*tol*reference_scale*scale*vt*volume*N/max(float(np.sum(abs(rho))*volume),1e-30)),'Gauss conservation error')
    return dict(scope='3D nondegenerate equilibrium Poisson-Boltzmann, FV, heterogeneous permittivity, fixed ionized dopants; no drift-diffusion transport or foundry qualification',shape=list(shape),lengths_m=list(lengths_m),spacing_m=h.tolist(),temperature_k=temperature_k,thermal_voltage_v=vt,potential_v=phi.tolist(),electron_density_m3=n.tolist(),hole_density_m3=p.tolist(),charge_density_c_m3=rho.tolist(),electric_field_v_m=np.moveaxis(np.array(E),0,-1).tolist(),newton_iterations=it,normalized_residual_history=hist,linear_residual_history=linear_res,line_search_steps=line_search,gauss_relative_error=gauss,total_charge_c=net,outward_displacement_flux_c=flux,contact_flux_c=face_flux,cell_dofs=N)

def manufactured(shape: '_EDAAny',lengths_m: '_EDAAny',amplitude: 'float'=.4,offset: 'float'=.1,epsilon_r: 'float'=11.7,ni: 'float'=1e16,temperature_k: 'float'=300.) -> 'tuple[_EDAAny, ...]':
    h=np.array(lengths_m)/np.array(shape);axes=[(np.arange(n)+.5)*d for n,d in zip(shape,h)];x,y,z=np.meshgrid(*axes,indexing='ij');k=np.pi/np.array(lengths_m);u=offset+amplitude*np.sin(k[0]*x)*np.sin(k[1]*y)*np.sin(k[2]*z);vt=KB*temperature_k/Q
    D=2*ni*np.sinh(u)+EPS0*epsilon_r*vt/Q*float(k@k)*(u-offset)
    spec=dict(shape=list(shape),lengths_m=list(lengths_m),epsilon_r=epsilon_r,intrinsic_density_m3=ni,doping_m3=D.tolist(),temperature_k=temperature_k,contacts_v={f:offset*vt for f in FACES},initial_potential_v=offset*vt)
    return spec,u*vt
