"""Physics reference algorithms with explicit applicability limits and SI units."""
from typing import Any as _EDAAny
import math,itertools
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import pearson3
from .spec import model,require,positive,nonnegative,result
from .geometry import mesh,geo
Q=1.602176634e-19;HBAR=1.054571817e-34;M0=9.1093837139e-31;EPS=8.8541878128e-12

@model("D01-F08","One-dimensional Schrödinger–Poisson confinement","Hard-wall effective mass well, prescribed sheet carrier occupation, damped self-consistent Hartree iteration; no calibrated device","SI",dict(length=1e-8,mass_ratio=.2,epsilon=12*EPS,sheet_density=0.,nodes=99,iterations=100),dict(ground_ev=(math.pi*HBAR)**2/(2*.2*M0*1e-16*Q)),rtol=.001)
def schrodinger(length: 'float',mass_ratio: 'float',epsilon: '_EDAAny',sheet_density: 'float',nodes: 'int',iterations: 'int') -> 'dict[str, _EDAAny]':
    positive(length=length,mass_ratio=mass_ratio,epsilon=epsilon);nonnegative(sheet_density=sheet_density);require(20<=nodes<=300 and 1<=iterations<=300,"Quantum mesh")
    dx=length/(nodes+1);x=np.linspace(0,length,nodes+2);a=HBAR**2/(2*mass_ratio*M0*Q*dx**2);pot=np.zeros(nodes);d=np.full(nodes,2/dx**2);o=np.full(nodes-1,-1/dx**2)
    from scipy.linalg import solve_banded
    ab=np.zeros((3,nodes));ab[0,1:]=o;ab[1]=d;ab[2,:-1]=o
    for _ in range(iterations):
        e,w=eigh_tridiagonal(2*a+pot,np.full(nodes-1,-a),select="i",select_range=(0,0));prob=w[:,0]**2/dx;rho=-Q*sheet_density*prob;new=-solve_banded((1,1),ab,rho/epsilon);err=np.max(abs(new-pot));pot=.7*pot+.3*new
        if err<1e-8:break
    require(err<1e-6,"Hartree did not converge")
    return result(dict(ground_ev=e[0],normalization=prob.sum()*dx,charge_c_m2=rho.sum()*dx,residual_ev=err),series={"x_m":x,"probability_m_inv":np.r_[0,prob,0],"potential_ev":np.r_[0,pot,0]})
@model("D01-F09","Density-gradient quantum potential","Finite differences of sqrt carrier density with periodic boundary and strictly positive density","eV",dict(density=[1e21]*10,spacing=1e-9,mass_ratio=.2),dict(max_abs_ev=0.))
def density_gradient(density: '_EDAAny',spacing: 'float',mass_ratio: 'float') -> 'dict[str, _EDAAny]':
    positive(spacing=spacing,mass_ratio=mass_ratio);require(3<=len(density)<=10000 and min(density)>0,"Density must be positive");a=np.sqrt(np.array(density));lap=(np.roll(a,1)+np.roll(a,-1)-2*a)/spacing**2;v=-HBAR**2/(2*mass_ratio*M0*Q)*lap/a
    return result(dict(max_abs_ev=np.max(abs(v))),quantum_potential_ev=v)
@model("D01-F17","Two-step trap-assisted tunneling","Steady single trap occupancy with supplied capture and emission attempt rates and WKB barrier attenuation; phenomenological","SI",dict(capture=2e6,emission=2e6,barrier_ev=0.,distance=1e-9,mass_ratio=.2,traps_m2=1e12),dict(current_a_m2=Q*1e18))
def tat(capture: 'float',emission: 'float',barrier_ev: 'float',distance: 'float',mass_ratio: 'float',traps_m2: 'float') -> 'dict[str, _EDAAny]':
    positive(capture=capture,emission=emission,mass_ratio=mass_ratio);nonnegative(barrier_ev=barrier_ev,distance=distance,traps_m2=traps_m2)
    t=math.exp(-2*distance*math.sqrt(2*mass_ratio*M0*Q*barrier_ev)/HBAR);a=capture*t;b=emission;occ=a/(a+b);return result(dict(current_a_m2=Q*traps_m2*b*occ,occupancy=occ))
@model("D01-F20","Lombardi-style surface mobility decomposition","Matthiessen combination of supplied bulk, acoustic surface and roughness mobility terms; not a calibrated named parameter deck","SI",dict(bulk=.1,acoustic=.1,roughness=.1),dict(mobility_m2_vs=1/30))
def surface_mobility(bulk: 'float',acoustic: 'float',roughness: 'float') -> 'dict[str, _EDAAny]':
    positive(bulk=bulk,acoustic=acoustic,roughness=roughness);return result(dict(mobility_m2_vs=1/(1/bulk+1/acoustic+1/roughness)))
@model("D02-F05","Pearson type III implant profile","Moment-parametrized Pearson III density with seeded-free quadrature; positive-depth clipped interval renormalization","SI",dict(mean=1e-7,sigma=2e-8,skew=0.,dose=1e15,depth_max=3e-7,points=501),dict(dose_m2=1e15))
def pearson(mean: 'float',sigma: 'float',skew: 'float',dose: 'float',depth_max: 'float',points: 'int') -> 'dict[str, _EDAAny]':
    positive(mean=mean,sigma=sigma,dose=dose,depth_max=depth_max);require(abs(skew)<=3 and 50<=points<=5000 and mean<depth_max,"Profile bounds")
    x=np.linspace(0,depth_max,points);p=pearson3.pdf(x,skew,loc=mean,scale=sigma);area=np.trapz(p,x);require(math.isfinite(area) and area>0,"Zero or singular clipped PDF");y=p*dose/area
    return result(dict(dose_m2=np.trapz(y,x),centroid_m=np.trapz(y*x,x)/dose),series={"depth_m":x,"concentration_m3":y})
@model("D02-F06","Elastic binary collision energy transfer","Classical two-body head-on elastic collision for a stationary target; energy and momentum conservation","eV",dict(mass_ion=28.,mass_target=28.,energy=1000.),dict(target_energy_ev=1000.,ion_energy_ev=0.))
def collision(mass_ion: 'float',mass_target: 'float',energy: 'float') -> 'dict[str, _EDAAny]':
    positive(mass_ion=mass_ion,mass_target=mass_target,energy=energy);f=4*mass_ion*mass_target/(mass_ion+mass_target)**2
    return result(dict(target_energy_ev=energy*f,ion_energy_ev=energy*(1-f),energy_error_ev=abs(energy-(energy*f+energy*(1-f)))))
@model("D02-F07","Seeded Monte Carlo implantation stopping depth","One-dimensional exponential free path and fixed fractional energy loss per collision; synthetic transport, not process calibrated","SI",dict(energy=100.,cutoff=50.,fraction=.5,mean_free_path=1e-9,ions=2000,seed=3),dict(implanted=2000.))
def implant(energy: 'float',cutoff: 'float',fraction: 'float',mean_free_path: 'float',ions: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    positive(energy=energy,cutoff=cutoff,mean_free_path=mean_free_path);require(0<fraction<1 and cutoff<energy and 1<=ions<=20000,"Stopping scope")
    n=math.ceil(math.log(cutoff/energy)/math.log(1-fraction));require(1<=n<=10000 and ions*n<=2e6,"Trajectory budget");rng=np.random.default_rng(seed);s=rng.gamma(n,mean_free_path,size=ions);counts,bins=np.histogram(s,bins=30)
    return result(dict(implanted=int(counts.sum()),mean_depth_m=s.mean(),analytic_mean_m=n*mean_free_path,collisions=n),histogram=counts,bin_edges_m=bins)
@model("D14-F01","3D edge-element frequency-domain Maxwell FEM","Lowest-order Nedelec tetrahedra, homogeneous normalized material, manufactured tangential boundary and affine rotational electric field; lossy frequency-domain curl-curl","normalized",dict(size=.01,n=2,wavenumber=100.,loss=.1),dict(relative_error=0.),atol=1e-8)
def maxwell(size: 'float',n: 'int',wavenumber: 'float',loss: 'float') -> 'dict[str, _EDAAny]':
    positive(size=size,wavenumber=wavenumber,loss=loss);require(2<=n<=6,"3D edge FEM mesh")
    v,t,_,vol,_,_=mesh(size,size,[dict(name="EM",thickness=size,conductivity=1.)],n,n,n);local=list(itertools.combinations(range(4),2));lookup={};dofs=[];sgn=[]
    for cell in t:
        row=[];sign=[]
        for i,j in local:
            a,b=int(cell[i]),int(cell[j]);k=tuple(sorted([a,b]));row.append(lookup.setdefault(k,len(lookup)));sign.append(1 if a<b else -1)
        dofs.append(row);sgn.append(sign)
    dofs=np.array(dofs);sgn=np.array(sgn);N=len(lookup);ii=[];jj=[];vv=[];mm=[];G=[]
    ga=.5854101966249685;gb=.1381966011250105;quad=np.full((4,4),gb);np.fill_diagonal(quad,ga)
    for k,cell in enumerate(t):
        grad=np.linalg.inv(np.c_[np.ones(4),v[cell]])[1:,:].T;G.append(grad);curl=np.array([2*np.cross(grad[i],grad[j]) for i,j in local])*sgn[k,:,None]
        B=np.array([np.array([q[i]*grad[j]-q[j]*grad[i] for i,j in local])*sgn[k,:,None] for q in quad]);M=vol[k]/4*np.einsum("qia,qja->ij",B,B);K=vol[k]*(curl@curl.T)
        ii.extend(np.repeat(dofs[k],6));jj.extend(np.tile(dofs[k],6));vv.extend(K.ravel());mm.extend(M.ravel())
    K=coo_matrix((vv,(ii,jj)),shape=(N,N)).tocsr();M=coo_matrix((mm,(ii,jj)),shape=(N,N)).tocsr();z=wavenumber**2*(1+1j*loss);A=K-z*M;e=np.zeros(N);boundary=[]
    for (a,b),i in lookup.items():
        x=(v[a]+v[b])/2;E=np.array([-x[1]/size,x[0]/size,0.]);e[i]=E@(v[b]-v[a])
        if any((abs(v[a,j])<1e-12 and abs(v[b,j])<1e-12) or (abs(v[a,j]-size)<1e-12 and abs(v[b,j]-size)<1e-12) for j in range(3)):boundary.append(i)
    fixed=np.array(boundary);free=np.setdiff1d(np.arange(N),fixed);u=e.astype(complex);rhs=-z*(M@e)
    if len(free):u[free]=spsolve(A[free][:,free],rhs[free]-A[free][:,fixed]@u[fixed])
    err=np.linalg.norm(u-e)/np.linalg.norm(e);require(err<1e-6,"Manufactured edge FEM verification")
    nodal=np.zeros((len(v),3),complex);count=np.zeros(len(v))
    for k,cell in enumerate(t):
        grad=G[k];coef=u[dofs[k]]*sgn[k]
        for a,vi in enumerate(cell):
            basis=np.array([(grad[j] if a==i else 0*grad[j])-(grad[i] if a==j else 0*grad[i]) for i,j in local]);nodal[vi]+=coef@basis;count[vi]+=1
    nodal/=count[:,None];mag=np.linalg.norm(nodal,axis=1)
    return result(dict(relative_error=err,edge_dofs=N,free_dofs=len(free),residual=np.linalg.norm((A@u-rhs)[free]),max_field=mag.max()),geometry=geo(v,t),field={"name":"Electric field magnitude (nodal projection)","unit":"normalized","nodal_values":mag})
@model("D14-F04","Electrostatic boundary element sphere","Constant pulse collocation on segmented spherical surface; symmetric integral uses exact self-panel disk approximation, convergence not certified","SI",dict(radius=.01,voltage=1.,panels=160),dict(capacitance_f=4*math.pi*EPS*.01),rtol=.12,atol=1e-15)
def bem(radius: 'float',voltage: 'float',panels: 'int') -> 'dict[str, _EDAAny]':
    positive(radius=radius,voltage=voltage);require(20<=panels<=600,"BEM panels")
    i=np.arange(panels);z=1-2*(i+.5)/panels;angle=math.pi*(3-math.sqrt(5))*i;r=np.sqrt(1-z*z);p=radius*np.c_[r*np.cos(angle),r*np.sin(angle),z];a=4*math.pi*radius**2/panels;d=np.linalg.norm(p[:,None]-p[None,:],axis=2);np.fill_diagonal(d,math.sqrt(a/math.pi)/2);G=a/(4*math.pi*EPS*d);sigma=np.linalg.solve(G,np.full(panels,voltage));q=a*sigma.sum()
    return result(dict(capacitance_f=q/voltage,total_charge_c=q,residual_v=np.linalg.norm(G@sigma-voltage)),points_m=p,charge_density=sigma)
@model("D14-F05","Discrete finite-integration electrostatics","Primal edges and dual flux incidence on uniform 1D grid, exact two-terminal dielectric solution","SI",dict(length=.01,area=1e-4,epsilon=4*EPS,voltage=2.,cells=20),dict(capacitance_f=4*EPS*1e-4/.01),atol=1e-16)
def fit(length: 'float',area: 'float',epsilon: '_EDAAny',voltage: 'float',cells: 'int') -> 'dict[str, _EDAAny]':
    positive(length=length,area=area,epsilon=epsilon,voltage=voltage);require(2<=cells<=1000,"Grid bound");G=np.zeros((cells,cells+1));j=np.arange(cells);G[j,j]=-1;G[j,j+1]=1;K=epsilon*area*cells/length*(G.T@G);p=np.zeros(cells+1);p[-1]=voltage;p[1:-1]=np.linalg.solve(K[1:-1,1:-1],-K[1:-1,-1]*voltage);f=K@p
    return result(dict(capacitance_f=f[-1]/voltage,flux_balance_c=abs(f.sum())),series={"x":np.linspace(0,length,cells+1),"voltage":p})
@model("D14-F10","One-dimensional transmission-line matrix","Matched lossless two-port scattering with periodic propagation; discrete traveling pulse","normalized",dict(cells=20,steps=5,source=2),dict(peak_cell=7.,energy=1.))
def tlm(cells: 'int',steps: 'int',source: 'int') -> 'dict[str, _EDAAny]':
    require(2<=cells<=10000 and 0<=steps<=10000 and 0<=source<cells,"Line scope");a=np.zeros(cells);b=np.zeros(cells);a[source]=1
    for _ in range(steps):a=np.roll(a,1);b=np.roll(b,-1)
    return result(dict(peak_cell=int(np.argmax(a)),energy=np.sum(a*a+b*b)),voltage=a+b)
@model("D14-F11","Homogeneous planar spectral Green function","Transverse Fourier-domain electrostatic Green function for homogeneous dielectric, nonzero transverse wavenumber","SI",dict(k=100.,distance=.01,epsilon=EPS),dict(green=math.exp(-1)/(2*EPS*100)))
def green(k: 'float',distance: 'float',epsilon: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(k=k,epsilon=epsilon);nonnegative(distance=distance);return result(dict(green=math.exp(-k*distance)/(2*epsilon*k)))
@model("D14-F12","Lossless coupled multiconductor modal solve","Symmetric positive definite per-unit-length inductance and capacitance matrices; real modal phase velocities","SI",dict(inductance=[[4e-7,0.],[0.,4e-7]],capacitance=[[1e-10,0.],[0.,1e-10]]),dict(min_velocity=1/math.sqrt(4e-17)),rtol=1e-6)
def modal(inductance: 'list[_EDAAny]',capacitance: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    L=np.array(inductance,float);C=np.array(capacitance,float);require(L.ndim==2 and L.shape==C.shape and L.shape[0]==L.shape[1]<=40 and np.allclose(L,L.T,rtol=1e-10,atol=0) and np.allclose(C,C.T,rtol=1e-10,atol=0),"RLGC scope")
    require(np.min(np.linalg.eigvalsh(L))>0 and np.min(np.linalg.eigvalsh(C))>0,"SPD matrices required");R=np.linalg.cholesky(L);e=np.linalg.eigvalsh(R.T@C@R);v=1/np.sqrt(e)
    return result(dict(min_velocity=v.min(),max_velocity=v.max()),velocities=v)
@model("D14-F18","Symmetric dielectric slab fundamental TE mode","Bracket root of even TE dispersion relation for lossless step-index slab; no 3D bend or radiation","SI",dict(core=1.5,cladding=1.45,half_width=2e-6,wavelength=1.55e-6),dict(guided=True))
def waveguide(core: 'float',cladding: 'float',half_width: 'float',wavelength: 'float') -> 'dict[str, _EDAAny]':
    from scipy.optimize import brentq
    positive(core=core,cladding=cladding,half_width=half_width,wavelength=wavelength);require(core>cladding,"Core index must exceed cladding");k=2*math.pi/wavelength;V=k*half_width*math.sqrt(core**2-cladding**2);u=brentq(lambda u:u*math.tan(u)-math.sqrt(max(0,V*V-u*u)),0,min(V,math.pi/2-1e-10));ne=math.sqrt(core**2-(u/(k*half_width))**2)
    return result(dict(guided=cladding<ne<core,effective_index=ne,normalized_frequency=V))
@model("D15-F09","Projected incompressible Navier–Stokes","Periodic 2D Taylor–Green velocity field solved via pressure projection and pseudo-spectral RK2; z-invariant 3D display","normalized",dict(n=16,viscosity=.05,dt=.01,steps=20,size=.01),dict(relative_error=0.),atol=1e-5)
def navier(n: 'int',viscosity: 'float',dt: 'float',steps: 'int',size: 'float') -> 'dict[str, _EDAAny]':
    positive(viscosity=viscosity,dt=dt,size=size);require(8<=n<=32 and 1<=steps<=1000 and dt*n<=.5 and dt*viscosity*n*n<=.5,"Explicit integration bounds")
    x=np.arange(n)*2*math.pi/n;X,Y=np.meshgrid(x,x,indexing="ij");u=np.sin(X)*np.cos(Y);v=-np.cos(X)*np.sin(Y);k=np.fft.fftfreq(n)*n;Kx=k[:,None];Ky=k[None,:];k2=Kx*Kx+Ky*Ky;safe=k2.copy();safe[0,0]=1;mask=(abs(Kx)<=n/3)&(abs(Ky)<=n/3)
    def rhs(a: '_EDAAny',b: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        A=np.fft.fft2(a);B=np.fft.fft2(b);ax=np.fft.ifft2(1j*Kx*A).real;ay=np.fft.ifft2(1j*Ky*A).real;bx=np.fft.ifft2(1j*Kx*B).real;by=np.fft.ifft2(1j*Ky*B).real
        f=-np.fft.fft2(a*ax+b*ay)*mask-viscosity*k2*A;g=-np.fft.fft2(a*bx+b*by)*mask-viscosity*k2*B;p=(Kx*f+Ky*g)/safe
        return np.fft.ifft2(f-Kx*p).real,np.fft.ifft2(g-Ky*p).real
    for _ in range(steps):
        a,b=rhs(u,v);c,d=rhs(u+dt*a/2,v+dt*b/2);u+=dt*c;v+=dt*d
    exact=np.sin(X)*np.cos(Y)*math.exp(-2*viscosity*dt*steps);err=np.linalg.norm(u-exact)/np.linalg.norm(exact);div=np.fft.ifft2(1j*(Kx*np.fft.fft2(u)+Ky*np.fft.fft2(v))).real
    nn=min(n,20);g,t,_,_,_,_=mesh(size,size,[dict(name="Flow slice",thickness=size*.25,conductivity=1.)],nn,nn,2);i=np.rint(g[:,0]/size*n).astype(int)%n;j=np.rint(g[:,1]/size*n).astype(int)%n;speed=np.hypot(u[i,j],v[i,j])
    return result(dict(relative_error=err,max_divergence=np.max(abs(div)),kinetic_energy=np.mean((u*u+v*v)/2),time=dt*steps),geometry=geo(g,t),field={"name":"Velocity magnitude (z-invariant)","unit":"normalized","nodal_values":speed},velocity_x=u,velocity_y=v)
@model("D15-F11","Mixing-length RANS channel mean flow","One-dimensional fully developed symmetric pressure-driven channel, Prandtl wall-distance eddy viscosity and analytical local shear balance; no wall-function calibration","SI",dict(half_height=.001,nu=1e-6,pressure_gradient=1.,mixing=.41,n=100),dict(wall_velocity=0.))
def rans(half_height: 'float',nu: 'float',pressure_gradient: 'float',mixing: 'float',n: 'int') -> 'dict[str, _EDAAny]':
    positive(half_height=half_height,nu=nu,pressure_gradient=pressure_gradient);nonnegative(mixing=mixing);require(10<=n<=1000,"Channel mesh");y=np.linspace(0,half_height,n+1);tau=pressure_gradient*(half_height-y);ell=mixing*y
    shear=2*tau/(nu+np.sqrt(nu*nu+4*ell**2*tau));u=np.r_[0,np.cumsum((shear[:-1]+shear[1:])/2*np.diff(y))]
    return result(dict(wall_velocity=u[0],center_velocity=u[-1],shear_residual=np.max(abs(nu*shear+ell**2*shear**2-tau))),series={"wall_distance_m":y,"velocity_m_s":u})
@model("D15-F15","Orthotropic thermoelastic material-axis computation","Orthotropic compliance inversion, uniform 3D strain, rotated stress tensor and constrained-block visualization; constitutive reference not general FEM","SI",dict(size=.01,young=[1e11,1e11,1e11],shear=[4e10]*3,poisson=[.25]*3,alpha=[1e-5]*3,delta_t=10.,strain=[0.,0.,0.],angle=0.),dict(stress_x_pa=-2e7),rtol=1e-6)
def orthotropic(size: 'float',young: 'list[_EDAAny]',shear: '_EDAAny',poisson: '_EDAAny',alpha: '_EDAAny',delta_t: 'float',strain: 'list[_EDAAny]',angle: 'float') -> 'dict[str, _EDAAny]':
    positive(size=size);require(len(young)==len(shear)==len(poisson)==len(alpha)==len(strain)==3 and min(young+shear)>0,"Material arrays");E=np.array(young);S=np.zeros((3,3));np.fill_diagonal(S,1/E)
    for (i,j),nu in zip(((0,1),(1,2),(0,2)),poisson):S[i,j]=S[j,i]=-nu/E[i]
    require(np.linalg.eigvalsh(S).min()>0,"Positive definite compliance");D=np.linalg.inv(S);s=D@(np.array(strain)-np.array(alpha)*delta_t);th=math.radians(angle);R=np.array([[math.cos(th),-math.sin(th),0],[math.sin(th),math.cos(th),0],[0,0,1.]]);stress=R@np.diag(s)@R.T;v,t,_,_,_,_=mesh(size,size,[dict(name="Orthotropic",thickness=size,conductivity=1.)],3,3,3);u=v@(R@np.diag(strain)@R.T)
    return result(dict(stress_x_pa=stress[0,0],stress_y_pa=stress[1,1],stress_z_pa=stress[2,2]),geometry=geo(v,t),field={"name":"Affine displacement magnitude","unit":"m","nodal_values":np.linalg.norm(u,axis=1)},stress_tensor=stress)
@model("D18-F09","Conforming longest-edge tetrahedron bisection","Single tetrahedron longest-edge bisection with nodal interpolation and positive volume conservation","SI",dict(vertices=[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],values=[0.,1.,2.,3.]),dict(children=2.,volume=1/6))
def refine(vertices: 'list[_EDAAny]',values: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    v=np.array(vertices,float);require(v.shape==(4,3) and len(values)==4,"Single tetra scope");volume=abs(np.linalg.det(v[1:]-v[0]))/6;positive(volume=volume);a,b=max(itertools.combinations(range(4),2),key=lambda p:np.linalg.norm(v[p[0]]-v[p[1]]));nv=np.vstack([v,(v[a]+v[b])/2]);t=np.array([[4 if i==a else i for i in range(4)],[4 if i==b else i for i in range(4)]])
    for q in t:
        if np.linalg.det(nv[q[1:]]-nv[q[0]])<0:q[1],q[2]=q[2],q[1]
    vv=sum(abs(np.linalg.det(nv[q[1:]]-nv[q[0]]))/6 for q in t);require(math.isclose(vv,volume,rel_tol=1e-10),"Refinement volume")
    return result(dict(children=2,volume=vv),geometry=geo(nv,t),field={"name":"Interpolated input field","unit":"input","nodal_values":values+[(values[a]+values[b])/2]})
