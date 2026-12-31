"""3D isothermal dimensionless electron drift-diffusion/Poisson Gummel solver.
Orthogonal finite volumes with Scharfetter-Gummel edge flux; x contacts,
insulating y/z boundaries. Nondegenerate one-carrier research envelope.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from ..spec import require

def bernoulli(x: '_EDAAny') -> '_EDAAny':
    x=np.asarray(x,float);require(np.isfinite(x).all() and np.max(abs(x))<=80,"SG potential drop range")
    out=np.empty_like(x);small=abs(x)<1e-5;y=x[small];out[small]=1-y/2+y*y/12-y**4/720
    out[~small]=x[~small]/np.expm1(x[~small]);return out

def solve(shape: 'list[_EDAAny]',doping: '_EDAAny',voltage: '_EDAAny',contact_density: '_EDAAny',poisson_coupling: 'float'=.01,tolerance: 'float'=1e-9,max_iter: 'int'=300) -> 'dict[_EDAAny, _EDAAny]':
    require(type(shape) is list and len(shape)==3 and all(type(i) is int and 3<=i<=70 for i in shape) and np.prod(shape)<=80000,"TCAD grid")
    require(0<=poisson_coupling<=1 and 0<tolerance<=1e-4 and 1<=max_iter<=1000,"TCAD controls")
    V=np.asarray(voltage,float);N=np.asarray(contact_density,float)
    require(V.shape==(2,) and N.shape==(2,) and np.isfinite(V).all() and abs(V).max()<=30 and np.isfinite(N).all() and np.all(N>0),"Contact conditions")
    d=np.broadcast_to(np.asarray(doping,float),shape).ravel();require(np.isfinite(d).all() and np.all(d>=0),"Donor doping")
    ids=np.arange(np.prod(shape)).reshape(shape);count=ids.size;a=[];b=[];weight=[]
    for axis in range(3):
        l=[slice(None)]*3;r=l.copy();l[axis]=slice(None,-1);r[axis]=slice(1,None)
        a.extend(ids[tuple(l)].ravel());b.extend(ids[tuple(r)].ravel());weight.extend([float((shape[axis]-1)**2)]*ids[tuple(l)].size)
    a=np.asarray(a);b=np.asarray(b);w=np.asarray(weight);fixed=np.r_[ids[0].ravel(),ids[-1].ravel()];free=np.setdiff1d(np.arange(count),fixed)
    pbc=np.repeat(V,ids[0].size);nbc=np.repeat(N,ids[0].size)
    def mat(aa: '_EDAAny',bb: '_EDAAny') -> '_EDAAny':return coo_matrix((np.r_[aa,-bb,-aa,bb],(np.r_[a,a,b,b],np.r_[a,b,a,b])),shape=(count,count)).tocsr()
    L=mat(w,w)
    def boundary(A: '_EDAAny',rhs: '_EDAAny',bc: '_EDAAny') -> '_EDAAny':
        x=np.zeros(count);x[fixed]=bc;x[free]=spsolve(A[free][:,free],rhs[free]-A[free][:,fixed]@bc)
        require(np.isfinite(x).all(),"TCAD nonfinite linear residual");return x
    phi=np.broadcast_to(np.linspace(*V,shape[0])[:,None,None],shape).ravel().copy()
    n=np.broadcast_to(np.linspace(*N,shape[0])[:,None,None],shape).ravel().copy();history=[]
    for i in range(max_iter):
        ph=boundary(L,poisson_coupling*(d-n),pbc);delta=ph[b]-ph[a];aa=w*bernoulli(-delta);bb=w*bernoulli(delta)
        C=mat(aa,bb);nn=boundary(C,np.zeros(count),nbc);require(np.min(nn)>0,"Nonpositive carrier density")
        err=max(np.max(abs(ph-phi)),np.max(abs(nn-n))/max(np.max(nn),1e-30));history.append(float(err))
        phi=.5*phi+.5*ph;n=.5*n+.5*nn
        if err<tolerance:phi=ph;n=nn;break
    else:raise ValueError("Gummel iteration not converged")
    delta=phi[b]-phi[a];flux=w*(bernoulli(-delta)*n[a]-bernoulli(delta)*n[b])
    div=np.zeros(count);np.add.at(div,a,flux);np.add.at(div,b,-flux)
    current0=float(div[ids[0].ravel()].sum());current1=float(div[ids[-1].ravel()].sum())
    scale=max(np.linalg.norm(flux),1.)
    pr=float(np.linalg.norm((L@phi-poisson_coupling*(d-n))[free])/max(1,np.linalg.norm(L@phi)))
    cr=float(np.linalg.norm(div[free])/scale)
    require(pr<1e-6 and cr<1e-7,"TCAD conservation gate")
    return dict(potential=phi.reshape(shape).tolist(),electron_density=n.reshape(shape).tolist(),contact_currents=[current0,current1],continuity_residual=cr,poisson_residual=pr,history=history,scope="dimensionless one-carrier nondegenerate research TCAD; not calibrated silicon")

def bipolar(shape: 'list[_EDAAny]',doping: '_EDAAny',voltage: '_EDAAny',electron_contact: '_EDAAny',hole_contact: '_EDAAny',poisson_coupling: 'float'=.01,ni: 'float'=1.,tau_n: 'float'=1.,tau_p: 'float'=1.,auger_n: 'float'=0.,auger_p: 'float'=0.,generation: 'float'=0.,tolerance: 'float'=1e-9,max_iter: 'int'=500) -> 'dict[_EDAAny, _EDAAny]':
    """3D bipolar nondegenerate SG transport with SRH/Auger recombination.
    Dimensionless, charge sign convention -laplacian(phi)=c*(doping+p-n).
    Gummel block iteration uses frozen positive reaction coefficient and damps
    the coupled update. Recombination is recomputed for independent true residual.
    """
    require(type(shape) is list and len(shape)==3 and all(type(i) is int and 3<=i<=60 for i in shape) and np.prod(shape)<=60000,"Bipolar grid budget")
    require(0<=poisson_coupling<=1 and ni>0 and tau_n>0 and tau_p>0 and auger_n>=0 and auger_p>=0 and 0<tolerance<=1e-5 and 1<=max_iter<=1000,"Bipolar material/controls")
    volt=np.asarray(voltage,float);nc=np.asarray(electron_contact,float);pc=np.asarray(hole_contact,float);d=np.broadcast_to(np.asarray(doping,float),shape).ravel();g=np.broadcast_to(np.asarray(generation,float),shape).ravel()
    require(volt.shape==nc.shape==pc.shape==(2,) and np.isfinite(volt).all() and max(abs(volt))<=30 and np.isfinite(nc).all() and np.isfinite(pc).all() and np.all(nc>0) and np.all(pc>0) and np.isfinite(d).all() and np.isfinite(g).all() and np.all(g>=0),"Bipolar contacts/doping/generation")
    ids=np.arange(np.prod(shape)).reshape(shape);count=ids.size;a=[];b=[];weight=[]
    for axis in range(3):
        l=[slice(None)]*3;r=l.copy();l[axis]=slice(None,-1);r[axis]=slice(1,None)
        a.extend(ids[tuple(l)].ravel());b.extend(ids[tuple(r)].ravel());weight.extend([float((shape[axis]-1)**2)]*ids[tuple(l)].size)
    a=np.asarray(a);b=np.asarray(b);w=np.asarray(weight);fixed=np.r_[ids[0].ravel(),ids[-1].ravel()];free=np.setdiff1d(np.arange(count),fixed)
    from scipy.sparse import diags
    def mat(aa: '_EDAAny',bb: '_EDAAny') -> '_EDAAny':return coo_matrix((np.r_[aa,-bb,-aa,bb],(np.r_[a,a,b,b],np.r_[a,b,a,b])),shape=(count,count)).tocsr()
    L=mat(w,w)
    def boundary(A: '_EDAAny',rhs: '_EDAAny',bc: '_EDAAny') -> '_EDAAny':
        x=np.zeros(count);x[fixed]=np.repeat(bc,ids[0].size);x[free]=spsolve(A[free][:,free],rhs[free]-A[free][:,fixed]@x[fixed]);require(np.isfinite(x).all(),"Bipolar finite fields");return x
    def initial(v: '_EDAAny') -> '_EDAAny':return np.broadcast_to(np.linspace(*v,shape[0])[:,None,None],shape).ravel().copy()
    phi=initial(volt);n=initial(nc);p=initial(pc);hist=[]
    def coeff(n: '_EDAAny',p: '_EDAAny') -> '_EDAAny':return 1/(tau_p*(n+ni)+tau_n*(p+ni))+auger_n*n+auger_p*p
    for _ in range(max_iter):
        ph=boundary(L,poisson_coupling*(d+p-n),volt);delta=ph[b]-ph[a];aa=w*bernoulli(-delta);bb=w*bernoulli(delta);Cn=mat(aa,bb);Cp=mat(bb,aa)
        k=coeff(n,p);nn=boundary(Cn+diags(k*p),g+k*ni**2,nc);k=coeff(nn,p);pp=boundary(Cp+diags(k*nn),g+k*ni**2,pc)
        require(np.min(nn)>0 and np.min(pp)>0,"Nonpositive carrier density")
        err=max(np.max(abs(ph-phi)),np.max(abs(nn-n))/max(np.max(nn),1e-30),np.max(abs(pp-p))/max(np.max(pp),1e-30));hist.append(float(err))
        if err<tolerance:phi=ph;n=nn;p=pp;break
        phi=.5*phi+.5*ph;n=.5*n+.5*nn;p=.5*p+.5*pp
    else:raise ValueError("Bipolar Gummel nonconvergence")
    delta=phi[b]-phi[a];aa=w*bernoulli(-delta);bb=w*bernoulli(delta)
    fn=aa*n[a]-bb*n[b];fp=bb*p[a]-aa*p[b]
    dn=np.zeros(count);dp=np.zeros(count);np.add.at(dn,a,fn);np.add.at(dn,b,-fn);np.add.at(dp,a,fp);np.add.at(dp,b,-fp)
    recomb=coeff(n,p)*(n*p-ni**2);scale=max(1.,np.linalg.norm(fn),np.linalg.norm(fp),np.linalg.norm(g),np.linalg.norm(recomb))
    rn=float(np.linalg.norm((dn+recomb-g)[free])/scale);rp=float(np.linalg.norm((dp+recomb-g)[free])/scale);rphi=float(np.linalg.norm((L@phi-poisson_coupling*(d+p-n))[free])/max(1,np.linalg.norm(L@phi)))
    require(max(rn,rp,rphi)<1e-6,"Bipolar true residual")
    return dict(potential=phi.reshape(shape).tolist(),electrons=n.reshape(shape).tolist(),holes=p.reshape(shape).tolist(),recombination=recomb.reshape(shape).tolist(),residuals=[rn,rp,rphi],history=hist,net_contact_current=[float((dn-dp)[ids[0].ravel()].sum()),float((dn-dp)[ids[-1].ravel()].sum())],scope="dimensionless 3D bipolar SG drift diffusion; nondegenerate SRH/Auger, not foundry calibrated")
