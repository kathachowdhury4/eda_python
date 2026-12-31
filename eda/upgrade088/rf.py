"""3D rectangular multimode vector edge-element Maxwell scattering.
Second-order Nedelec tetrahedral FEM, modal DtN ports, PEC sidewalls.
Finite TE/TM modal truncation, not arbitrary waveguide geometry signoff.
"""
from typing import Any as _EDAAny
import itertools,math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from ..spec import require
from ..upgrade083.emfem import EdgeFEM,C0,MU0,box_tets
from ..upgrade083.higher_edge import EdgeFEM2,W
# Degree-four symmetric triangular quadrature, normalized weights.
BARY=np.array([[.445948490915965,.445948490915965,.108103018168070],[.445948490915965,.108103018168070,.445948490915965],[.108103018168070,.445948490915965,.445948490915965],[.091576213509771,.091576213509771,.816847572980459],[.091576213509771,.816847572980459,.091576213509771],[.816847572980459,.091576213509771,.091576213509771]])
BW=np.array([.223381589678011]*3+[.109951743655322]*3)
def mode_field(kind: '_EDAAny',m: '_EDAAny',n: '_EDAAny',a: '_EDAAny',b: '_EDAAny',xyz: '_EDAAny') -> '_EDAAny':
    x=xyz[:,0];y=xyz[:,1];kx=m*math.pi/a;ky=n*math.pi/b;kc=math.hypot(kx,ky)
    norm=math.sqrt(a*b*(1 if m==0 else .5)*(1 if n==0 else .5))*kc
    if kind=='TE':
        xx=ky*np.cos(kx*x)*np.sin(ky*y);yy=-kx*np.sin(kx*x)*np.cos(ky*y)
    else:
        xx=kx*np.cos(kx*x)*np.sin(ky*y);yy=ky*np.sin(kx*x)*np.cos(ky*y)
    return np.column_stack([xx,yy,np.zeros(len(x))])/norm
def multimode(size_m: '_EDAAny',subdivisions: '_EDAAny',frequency_hz: '_EDAAny',modes: '_EDAAny',epsilon_r: 'float'=1.,sigma: 'float'=0.,order: 'int'=2) -> 'dict[_EDAAny, _EDAAny]':
    a,b,L=map(float,size_m);require(a>0 and b>0 and L>0 and frequency_hz>0 and epsilon_r>0 and sigma>=0,"Waveguide inputs")
    require(len(subdivisions)==3 and all(type(n) is int and 2<=n<=18 for n in subdivisions) and math.prod(subdivisions)*6<=3500 and order in (1,2),"Edge mesh budget")
    require(1<=len(modes)<=12 and len({tuple(x) for x in modes})==len(modes),"Modal basis")
    k=2*math.pi*frequency_hz/C0*math.sqrt(epsilon_r);w=2*math.pi*frequency_hz
    betas=[];adm=[]
    for kind,m,n in modes:
        require(kind in ('TE','TM') and type(m) is int and type(n) is int and 0<=m<=8 and 0<=n<=8 and m+n>0 and (kind=='TE' or m*n>0),"Rectangular mode")
        kc=math.hypot(m*math.pi/a,n*math.pi/b);require(k>kc*1.00001,"Propagating modes only")
        beta=math.sqrt(k*k-kc*kc);betas.append(beta);adm.append(beta if kind=='TE' else k*k/beta)
    v,t=box_tets(tuple(subdivisions),(a,b,L));base=EdgeFEM(v,t)
    if order==2:
        f=EdgeFEM2(v,t);ndof=f.ndof;mass=f.mass;stiff=f.stiff;rows=f.rows;cols=f.cols;ids=f.ids;quad=f.N;weights=W
    else:
        f=base;ndof=len(f.edges);mass=f.mass;stiff=f.stiff;rows=f.rows;cols=f.cols;ids=f.edge_ids;quad=f.N;weights=np.full(4,.25)
    A=sparse.coo_matrix(((stiff-(k*k+1j*w*MU0*sigma)*mass).ravel(),(rows,cols)),shape=(ndof,ndof)).tocsr()
    nm=len(modes);g=np.zeros((2*nm,ndof));fixed=set();faces={tuple(x):i for i,x in enumerate(base.faces)};ne=len(base.edges)
    for face,owner in zip(base.boundary,base.boundary_owners):
        p=v[face];side=0 if np.max(abs(p[:,2]))<1e-9*L else 1 if np.max(abs(p[:,2]-L))<1e-9*L else -1
        if side<0:
            for pair in itertools.combinations(face,2):
                ix=base.edge_lookup[tuple(sorted(pair))]
                fixed.update([2*ix,2*ix+1] if order==2 else [ix])
            if order==2:
                ix=2*ne+2*faces[tuple(face)];fixed.update([ix,ix+1])
            continue
        lam=np.zeros((len(BARY),4));local={int(j):i for i,j in enumerate(t[owner])};lam[:,[local[int(j)] for j in face]]=BARY
        ar=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2;xyz=BARY@p;grad=base.grad[owner];N=[]
        if order==2:
            for aa,bb in itertools.combinations(sorted(t[owner]),2):
                ia,ib=local[aa],local[bb];e=lam[:,ia,None]*grad[ib]-lam[:,ib,None]*grad[ia]
                N.extend([lam[:,ia,None]*e,lam[:,ib,None]*e])
            for aa,bb,cc in itertools.combinations(sorted(t[owner]),3):
                ia,ib,ic=local[aa],local[bb],local[cc]
                N.extend([lam[:,ic,None]*(lam[:,ia,None]*grad[ib]-lam[:,ib,None]*grad[ia]),lam[:,ib,None]*(lam[:,ia,None]*grad[ic]-lam[:,ic,None]*grad[ia])])
            N=np.stack(N,axis=1)
        else:
            from ..upgrade083.emfem import EDGES
            aa,bb=EDGES.T;N=(lam[:,aa,None]*grad[bb]-lam[:,bb,None]*grad[aa])*base.sign[owner,:,None]
        for j,(kind,m,n) in enumerate(modes):
            field=mode_field(kind,m,n,a,b,xyz)
            np.add.at(g[side*nm+j],ids[owner],ar*np.einsum('qic,qc,q->i',N,field,BW))
    y=np.tile(adm,2);free=np.setdiff1d(np.arange(ndof),list(fixed));G=g[:,free]
    F=A[free][:,free].astype(complex)
    # Low-rank modal correction via Woodbury on a sparse complex operator.
    # Direct sparse assembly only couples the port DOFs, not all volume DOFs.
    for i,row in enumerate(G):
        ix=np.flatnonzero(row);r=row[ix]
        F+=sparse.coo_matrix(((-1j*y[i]*np.outer(r,r)).ravel(),(np.repeat(ix,len(ix)),np.tile(ix,len(ix)))),shape=F.shape).tocsr()
    rhs=-2j*G.T*np.sqrt(y)[None,:];lu=splu(F.tocsc());u=lu.solve(rhs)
    res=float(np.linalg.norm(F@u-rhs)/np.linalg.norm(rhs));require(res<1e-7 and np.isfinite(u).all(),"Multimode solve convergence")
    S=np.sqrt(y)[:,None]*(G@u)-np.eye(2*nm)
    expected=np.zeros_like(S)
    for j,beta in enumerate(betas):expected[j+nm,j]=expected[j,j+nm]=np.exp(1j*beta*L)
    error=float(np.linalg.norm(S-expected)/np.linalg.norm(expected)) if sigma==0 else None
    return dict(S=np.stack([S.real,S.imag],axis=-1).tolist(),reference_S=np.stack([expected.real,expected.imag],axis=-1).tolist() if sigma==0 else None,grade=100*(1-error) if error is not None else None,relative_error=error,reciprocity=float(np.linalg.norm(S-S.T)),unitarity_error=float(np.linalg.norm(S.conj().T@S-np.eye(2*nm))),linear_residual=res,free_dofs=len(free),cells=len(t),scope="rectangular multimode 3D edge FEM with finite propagating TE/TM modal port basis")
def radiated_power(points: '_EDAAny',current_real: '_EDAAny',current_imag: '_EDAAny',frequency_hz: '_EDAAny',orders: 'tuple[_EDAAny, ...]'=(12,24,48)) -> 'dict[_EDAAny, _EDAAny]':
    p=np.asarray(points,float);J=np.asarray(current_real,float)+1j*np.asarray(current_imag,float)
    require(p.ndim==2 and p.shape==J.shape and p.shape[1]==3 and 1<=len(p)<=10000 and frequency_hz>0 and np.isfinite(p).all() and np.isfinite(J).all(),"Integrated current moments")
    k=2*math.pi*frequency_hz/C0;hist=[]
    for n in orders:
        require(type(n) is int and 4<=n<=100 and n*n*2*len(p)<=10_000_000,"Angular quadrature budget")
        z,w=np.polynomial.legendre.leggauss(n);phi=np.arange(2*n)*math.pi/n;rr=np.sqrt(1-z*z)
        q=np.stack(np.broadcast_arrays(rr[:,None]*np.cos(phi),rr[:,None]*np.sin(phi),z[:,None]),axis=-1).reshape(-1,3)
        I=np.exp(-1j*k*(q@p.T))@J;E=I-q*np.einsum('ij,ij->i',I,q)[:,None]
        U=MU0*C0*k*k/(32*math.pi**2)*np.sum(abs(E)**2,axis=1);P=float(np.sum(U.reshape(n,2*n)*w[:,None])*math.pi/n)
        hist.append(dict(order=n,power_W=P,peak_directivity=float(4*math.pi*np.max(U)/max(P,1e-300))))
    return dict(history=hist,relative_convergence=abs(hist[-1]['power_W']-hist[-2]['power_W'])/max(hist[-1]['power_W'],1e-300) if len(hist)>1 else None,scope="free-space prescribed complex electric current moments; not arbitrary antenna feed solve or external measurement")
