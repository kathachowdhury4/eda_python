"""3D steady Scharfetter-Gummel carrier continuity in prescribed potential.
Slotboom variable produces an SPD system, with electron/hole Einstein
diffusion, heterogeneous mobility, contact densities and linear lifetime.
Not a fully self-consistent nonlinear non-equilibrium TCAD solver.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve,cg,LinearOperator
from ..spec import require
from ..upgrade063.poisson_boltzmann import _array,FACES,KB,Q
def bernoulli(x: '_EDAAny') -> '_EDAAny':
    x=np.asarray(x,float);out=np.empty_like(x);small=abs(x)<1e-4;z=x[small];out[small]=1-z/2+z*z/12-z**4/720;out[~small]=x[~small]/np.expm1(x[~small]);return out
def solve(shape: '_EDAAny',lengths_m: '_EDAAny',potential_v: '_EDAAny',temperature_k: '_EDAAny',mobility_m2_vs: '_EDAAny',carrier: '_EDAAny',contacts: '_EDAAny',generation_m3_s: 'float'=0.,lifetime_s: '_EDAAny'=None,equilibrium_density_m3: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    require(len(shape)==len(lengths_m)==3 and all(type(n)is int and 3<=n<=128 for n in shape) and math.prod(shape)<=250000 and all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in lengths_m),'Transport grid budget')
    require(carrier in ('electron','hole') and 150<=temperature_k<=600 and isinstance(contacts,dict) and set(contacts)<=set(FACES),'Transport physics')
    require(any(c is not None for c in contacts.values()) or lifetime_s is not None,'Carrier boundary or recombination anchor')
    shape=tuple(shape);N=math.prod(shape);h=np.array(lengths_m)/shape;vol=float(np.prod(h));vt=KB*temperature_k/Q;sign=1. if carrier=='electron' else -1.;u=sign*_array(potential_v,shape)/vt;require(np.ptp(u)<=80 and np.max(abs(u))<=80,'Nondegenerate transport voltage envelope')
    center=.5*float(u.min()+u.max());u-=center;D=vt*_array(mobility_m2_vs,shape,True);fac=np.exp(u);gen=_array(generation_m3_s,shape);require(np.min(gen)>=0,'Nonnegative generation')
    life=None if lifetime_s is None else _array(lifetime_s,shape,True);eq=_array(equilibrium_density_m3,shape);require(np.min(eq)>=0,'Nonnegative equilibrium carrier density')
    # Normalize unknown carrier variable and matrix separately to improve scale.
    density_scale=max(float(eq.max()),float(np.max(gen))*(float(np.max(life)) if life is not None else 1.),1.)
    for c in contacts.values():
        if c is not None:
            require(set(c)=={'potential_v','density_m3'},'Transport contact schema');density_scale=max(density_scale,float(np.max(np.asarray(c['density_m3'],float))))
    coef_scale=max(float(D.mean()/min(h)**2),1e-300);idx=np.arange(N).reshape(shape);diag=np.zeros(N);rhs=gen.ravel()/coef_scale/density_scale;rr=[];cc=[];aa=[];edges=[];boundary=[]
    if life is not None:diag+=fac.ravel()/life.ravel()/coef_scale;rhs+=eq.ravel()/life.ravel()/coef_scale/density_scale
    for a in range(3):
        l=[slice(None)]*3;r=l.copy();l[a]=slice(0,-1);r[a]=slice(1,None);l,r=tuple(l),tuple(r)
        da,db=D[l],D[r];coeff=2*da*db/(da+db)/h[a]**2*bernoulli(-(u[r]-u[l]))*fac[l];I,J=idx[l].ravel(),idx[r].ravel();v=coeff.ravel()/coef_scale;rr.extend([I,J]);cc.extend([J,I]);aa.extend([-v,-v]);np.add.at(diag,I,v);np.add.at(diag,J,v);edges.append((a,l,r,coeff))
        for side in (0,1):
            name=FACES[2*a+side];c=contacts.get(name)
            if c is None:continue
            sl=[slice(None)]*3;sl[a]=0 if side==0 else -1;sl=tuple(sl);ub=sign*_array(c['potential_v'],u[sl].shape)/vt-center;nb=_array(c['density_m3'],u[sl].shape);require(np.min(nb)>=0 and np.max(abs(ub))<=80,'Contact bounds')
            k=2*D[sl]/h[a]**2*bernoulli(-(ub-u[sl]))*fac[sl];w=nb*np.exp(-ub)/density_scale;ids=idx[sl].ravel();v=k.ravel()/coef_scale;np.add.at(diag,ids,v);rhs[ids]+=v*w.ravel();boundary.append((a,side,sl,k,w*density_scale))
    rr.append(np.arange(N));cc.append(np.arange(N));aa.append(diag);A=coo_matrix((np.concatenate(aa),(np.concatenate(rr),np.concatenate(cc))),shape=(N,N)).tocsr()
    if N<=30000:w=spsolve(A,rhs)
    else:
        d=A.diagonal();pre=LinearOperator((N,N),matvec=lambda x:x/d);w,info=cg(A,rhs,M=pre,rtol=1e-10,maxiter=2000);require(info==0,'SG carrier CG convergence')
    require(np.isfinite(w).all() and w.min()>=-1e-10*max(1.,abs(w).max()),'Carrier positivity')
    res=float(np.linalg.norm(A@w-rhs)/max(np.linalg.norm(rhs),1e-300));require(res<=1e-7,'SG linear residual')
    w=w.reshape(shape)*density_scale;density=fac*w;F=[];net=0.;contact_flux={f:0. for f in FACES}
    for a,l,r,k in edges:F.append((k*(w[l]-w[r])*h[a]).tolist())
    for a,side,sl,k,wb in boundary:
        val=float(np.sum(k*(w[sl]-wb))*vol);contact_flux[FACES[2*a+side]]=val;net+=val
    recombination=0. if life is None else float(np.sum((density-eq)/life)*vol);generated=float(gen.sum()*vol);balance=abs(net+recombination-generated)/max(sum(abs(v) for v in contact_flux.values()),abs(recombination),abs(generated),1e-30)
    # Tiny equilibrium fluxes have a natural roundoff floor based on all edge
    # conductances times the density scale, not only the near-zero net flux.
    roundoff=1e-11*coef_scale*density_scale*vol*N
    require(abs(net+recombination-generated)<=1e-7*max(sum(abs(v) for v in contact_flux.values()),abs(recombination),abs(generated),1e-30)+roundoff,'Carrier global balance')
    return dict(scope='3D steady carrier continuity in prescribed potential; SG flux, Einstein diffusion, Slotboom SPD, linear recombination; no coupled non-equilibrium Poisson',carrier=carrier,shape=list(shape),spacing_m=h.tolist(),density_m3=density.tolist(),particle_flux_positive_axis_m2_s=F,contact_outward_particles_s=contact_flux,contact_current_a={k:(-Q if carrier=='electron' else Q)*v for k,v in contact_flux.items()},generation_particles_s=generated,recombination_particles_s=recombination,global_balance_residual_particles_s=net+recombination-generated,relative_balance=balance,linear_relative_residual=res,min_density_m3=float(density.min()),dofs=N)
