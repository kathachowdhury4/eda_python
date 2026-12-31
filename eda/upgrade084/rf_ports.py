"""3D edge-element waveguide with TE10 modal excitation and scattering.
Single propagating mode, rectangular ports, PEC walls; not an arbitrary-port
multimode signoff solver. Equivalent-current radiation uses far-field integral."""
from typing import Any as _EDAAny
import itertools,math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from ..spec import require
from ..upgrade083.emfem import EdgeFEM,EDGES,C0,MU0,box_tets

def waveguide(size_m: '_EDAAny',subdivisions: '_EDAAny',frequency_Hz: '_EDAAny',epsilon_r: 'float'=1.,sigma_S_m: 'float'=0.,mesh: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    a,b,L=map(float,size_m);n=tuple(subdivisions)
    require(a>b>0 and L>0 and len(n)==3 and all(type(i) is int and i>=2 for i in n) and math.prod(n)*6<=30000 and epsilon_r>0 and sigma_S_m>=0,"Waveguide domain")
    k=2*math.pi*frequency_Hz/C0*math.sqrt(epsilon_r);kc=math.pi/a
    require(kc<k<min(2*kc,math.pi/b),"Single propagating TE10 band")
    beta=math.sqrt(k*k-kc*kc);w=2*math.pi*frequency_Hz
    if mesh is None:v,t=box_tets(n,(a,b,L))
    else:
        require(set(mesh)=={"nodes_m","tets"},"Imported waveguide mesh")
        v=np.asarray(mesh["nodes_m"],float);t=np.asarray(mesh["tets"])
        require(np.allclose(v.min(0),[0,0,0],atol=1e-10) and np.allclose(v.max(0),[a,b,L],atol=1e-10),"Port box bounds")
    f=EdgeFEM(v,t);A=f.assemble(f.stiff-(k*k+1j*w*MU0*sigma_S_m)*f.mass).astype(complex)
    g=np.zeros((2,len(f.edges)));fixed=set();area=[0.,0.];bary=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
    # Normalized TE10 transverse field: integral |e|² dA = 1.
    for face,owner in zip(f.boundary,f.boundary_owners):
        p=f.nodes[face];side=0 if np.max(abs(p[:,2]))<1e-9*L else 1 if np.max(abs(p[:,2]-L))<1e-9*L else -1
        if side<0:
            fixed.update(f.edge_lookup[tuple(sorted((i,j)))] for i,j in itertools.combinations(face,2));continue
        ar=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2;area[side]+=ar
        lam=np.zeros((3,4));local=[int(np.where(f.tets[owner]==i)[0][0]) for i in face];lam[:,local]=bary
        aa,bb=EDGES.T;N=(lam[:,aa,None]*f.grad[owner,bb]-lam[:,bb,None]*f.grad[owner,aa])*f.sign[owner,:,None]
        xyz=bary@p;mode=np.sqrt(2/(a*b))*np.sin(math.pi*xyz[:,0]/a)
        np.add.at(g[side],f.edge_ids[owner],(N[:,:,1]*mode[:,None]).sum(0)*ar/3)
    require(np.allclose(area,[a*b,a*b],rtol=1e-7,atol=1e-14),"Complete planar input/output aperture")
    for row in g:
        ids=np.flatnonzero(row);vals=row[ids];A+=sparse.coo_matrix(((-1j*beta*np.outer(vals,vals)).ravel(),(np.repeat(ids,len(ids)),np.tile(ids,len(ids)))),shape=A.shape).tocsr()
    free=np.setdiff1d(np.arange(len(f.edges)),list(fixed));u=np.zeros(len(f.edges),complex);rhs=-2j*beta*g[0];u[free]=spsolve(A[free][:,free],rhs[free])
    residual=float(np.linalg.norm((A@u-rhs)[free])/np.linalg.norm(rhs[free]));require(np.isfinite(u).all() and residual<1e-7,"Waveport solve")
    s11=g[0]@u-1;s21=g[1]@u;E=np.einsum("eqic,ei->eqc",f.N,u[f.edge_ids]);loss=.5*sigma_S_m*np.sum(np.mean(np.sum(abs(E)**2,axis=2),axis=1)*f.V)
    incident=beta/(2*w*MU0);balance=abs(1-abs(s11)**2-abs(s21)**2-loss/incident)
    ref=np.exp(1j*beta*L);err=float(max(abs(s11),abs(s21-ref))) if sigma_S_m==0 else None
    return {"s11":[float(s11.real),float(s11.imag)],"s21":[float(s21.real),float(s21.imag)],"reference_s21":[float(ref.real),float(ref.imag)] if err is not None else None,"grade":100*max(0.,1-err) if err is not None else None,"power_balance":float(balance),"loss_W":float(loss),"linear_residual":residual,"cells":len(t),"free_dofs":len(free),"beta_rad_m":beta,"scope":"3D first-order edge FEM, single TE10 modal port projection, PEC walls, no higher-mode port termination"}

def radiation(points_m: '_EDAAny',current_vectors_A_m: '_EDAAny',frequency_Hz: '_EDAAny',directions: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Electric-current far-field quadrature. Currents are integrated current
    moments (A m), prescribed by caller; no claim of antenna feed solution."""
    p=np.asarray(points_m,float);J=np.asarray(current_vectors_A_m,float);q=np.asarray(directions,float)
    require(p.ndim==2 and p.shape[1]==3 and p.shape==J.shape and 1<=len(p)<=10000 and q.ndim==2 and q.shape[1]==3 and 1<=len(q)<=20000 and len(p)*len(q)<=5000000 and np.isfinite(p).all() and np.isfinite(J).all() and np.isfinite(q).all() and frequency_Hz>0,"Radiation inputs")
    norm=np.linalg.norm(q,axis=1);require(np.all(norm>0),"Direction nonzero");q=q/norm[:,None];k=2*math.pi*frequency_Hz/C0
    I=np.exp(-1j*k*(q@p.T))@J;trans=I-q*np.sum(I*q,axis=1)[:,None];u=(MU0*C0*k*k/(32*math.pi**2))*np.sum(abs(trans)**2,axis=1)
    return {"radiation_intensity_W_sr":u.tolist(),"normalized_pattern":(u/max(float(u.max()),1e-300)).tolist(),"scope":"prescribed electric current far-field integral; not feed impedance or measured antenna qualification"}

def dipole(length_m: '_EDAAny',radius_m: '_EDAAny',frequency_Hz: '_EDAAny',segments: 'int'=80,voltage_V: 'float'=1.) -> 'dict[str, _EDAAny]':
    """Thin straight center-fed wire EFIE, Galerkin rooftop basis. Regularized
    cylindrical radius kernel, delta-gap source. Free space, not general antenna CAD."""
    require(0<radius_m<length_m/100 and frequency_Hz>0 and 0<voltage_V<=100 and type(segments) is int and 20<=segments<=160 and segments%2==0,"Thin dipole geometry")
    wavelength=C0/frequency_Hz;require(.15<=length_m/wavelength<=1.5,"Thin-wire electrical length")
    w=2*math.pi*frequency_Hz;k=w/C0;eps=1/(MU0*C0*C0);h=length_m/segments
    x,wq=np.polynomial.legendre.leggauss(12);z=(-length_m/2+(np.arange(segments)[:,None]+(x+1)/2)*h).ravel();weights=np.tile(wq*h/2,segments)
    F=np.zeros((len(z),segments-1));D=np.zeros_like(F)
    for s in range(segments):
        sl=slice(s*len(x),(s+1)*len(x))
        if s>0:F[sl,s-1]=(1-x)/2;D[sl,s-1]=-1/h
        if s<segments-1:F[sl,s]=(1+x)/2;D[sl,s]=1/h
    # Reduced thin-wire kernel: separation regularized by conductor radius.
    R=np.sqrt((z[:,None]-z[None,:])**2+radius_m**2);G=np.exp(-1j*k*R)/(4*math.pi*R)
    FW=F*weights[:,None];DW=D*weights[:,None]
    Z=1j*w*MU0*(FW.T@G@FW)+1/(1j*w*eps)*(DW.T@G@DW)
    V=np.zeros(segments-1,complex);V[segments//2-1]=voltage_V;I=np.linalg.solve(Z,V);res=float(np.linalg.norm(Z@I-V)/np.linalg.norm(V))
    feed=I[segments//2-1];zin=voltage_V/feed;pin=.5*float(np.real(voltage_V*np.conj(feed)))
    theta=np.linspace(0,math.pi,361);moments=np.exp(1j*k*np.cos(theta[:,None])*z[None,:])@(FW@I)
    U=MU0*C0*k*k/(32*math.pi**2)*abs(moments*np.sin(theta))**2
    from scipy.integrate import simpson
    Prad=float(2*math.pi*simpson(U*np.sin(theta),x=theta))
    require(np.isfinite(I).all() and pin>0 and res<1e-8,"Thin-wire solution")
    return {"impedance_ohm":[float(zin.real),float(zin.imag)],"input_power_W":pin,"radiated_power_W":Prad,"power_balance":abs(pin-Prad)/pin,"linear_residual":res,"segments":segments,"theta_deg":np.degrees(theta).tolist(),"normalized_pattern":(U/U.max()).tolist(),"current_A":[[float(i.real),float(i.imag)] for i in I],"scope":"center-fed thin straight PEC wire EFIE with reduced radius kernel, not thick antenna, dielectric or measured reference"}
