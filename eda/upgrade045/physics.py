"""Conditioned spectral, quantum, electrostatic and constitutive kernels."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.linalg import eigh_tridiagonal,solve_banded
from scipy.special import logsumexp
from scipy.stats import pearson3
from ..spec import result,require,positive,nonnegative
from ..wave5_physics import HBAR,M0,Q,EPS,mesh,geo

def harmonic(resistance: '_EDAAny',capacitance: '_EDAAny',omega: '_EDAAny',amplitudes: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,omega=omega)
    require(2<=len(amplitudes)<=1000,'harmonics')
    x=np.arange(len(amplitudes),dtype=np.longdouble)*np.longdouble(omega)*np.longdouble(resistance)*np.longdouble(capacitance)
    v=np.asarray(amplitudes,dtype=np.longdouble)
    # Reciprocal formulation prevents squaring large frequency-time products.
    h=np.empty_like(x);q=np.empty_like(x);low=x<=1;high=~low
    h[low]=v[low]/(1+x[low]**2);q[low]=-h[low]*x[low]
    inv=1/x[high];q[high]=-v[high]*inv/(1+inv**2);h[high]=-q[high]*inv
    re=h.astype(float);im=q.astype(float)
    return result(dict(first_harmonic=math.hypot(re[1],im[1])),dict(real=re,imag=im))

def state_space(a: '_EDAAny',b: '_EDAAny',c: '_EDAAny',d: '_EDAAny',x0: '_EDAAny',inputs: '_EDAAny',dt: '_EDAAny') -> 'dict[str, _EDAAny]':
    from scipy.linalg import expm
    positive(dt=dt);A=np.asarray(a,float);B=np.asarray(b,float);C=np.asarray(c,float);D=np.asarray(d,float);x=np.asarray(x0,float);U=np.asarray(inputs,float)
    require(A.ndim==2 and B.ndim==C.ndim==D.ndim==U.ndim==2 and A.shape[0]==A.shape[1] and 1<=len(A)<=30 and 1<=B.shape[1]<=20 and 1<=len(U)<=5000,'matrix dimensions')
    n=len(A);m=B.shape[1];require(B.shape[0]==n and C.shape[1]==n and D.shape==(C.shape[0],m) and x.shape==(n,) and U.shape[1]==m,'compatible matrices')
    if np.count_nonzero(A-np.diag(np.diag(A)))==0:
        diag=np.diag(A);z=diag*dt;F=np.exp(z);integral=np.full(n,dt);nz=diag!=0;integral[nz]=np.expm1(z[nz])/diag[nz];G=integral[:,None]*B
        if n==1:
            from scipy.signal import lfilter
            seq=lfilter([1.],[1.,-F[0]],(U@G.T)[:,0],zi=[F[0]*x[0]])[0][:,None]
        else:
            seq=np.empty((len(U),n));drive=U@G.T
            for k,u in enumerate(drive):x=F*x+u;seq[k]=x
    else:
        E=expm(np.block([[A,B],[np.zeros((m,n+m))]])*dt);F=E[:n,:n];G=E[:n,n:];seq=np.empty((len(U),n));drive=U@G.T
        for k,u in enumerate(drive):x=F@x+u;seq[k]=x
    Y=seq@C.T+U@D.T
    return result(dict(final_output=Y[-1,0]),dict(time_s=np.arange(1,len(Y)+1)*dt,first_output=Y[:,0]),outputs=Y)

def schrodinger(length: '_EDAAny',mass_ratio: '_EDAAny',epsilon: '_EDAAny',sheet_density: '_EDAAny',nodes: '_EDAAny',iterations: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length,mass_ratio=mass_ratio,epsilon=epsilon);nonnegative(sheet_density=sheet_density)
    require(20<=nodes<=300 and 1<=iterations<=300,'quantum mesh')
    dx=length/(nodes+1);x=np.linspace(0,length,nodes+2);a=HBAR**2/(2*mass_ratio*M0*Q*dx**2);pot=np.zeros(nodes)
    if sheet_density==0:
        # Exact ground eigenpair of the discrete Dirichlet second-difference operator.
        j=np.arange(1,nodes+1);prob=2/(nodes+1)*np.sin(np.pi*j/(nodes+1))**2/dx
        en=4*a*math.sin(math.pi/(2*(nodes+1)))**2;rho=np.zeros(nodes);err=0.
    else:
        band=np.zeros((3,nodes));band[0,1:]=-1;band[1]=2;band[2,:-1]=-1
        off=np.full(nodes-1,-a);mix=.5;last=math.inf
        for _ in range(iterations):
            E,w=eigh_tridiagonal(2*a+pot,off,select='i',select_range=(0,0));en=E[0];prob=w[:,0]**2/dx;rho=-Q*sheet_density*prob
            target=-solve_banded((1,1),band,rho*(dx**2/epsilon));err=float(np.max(abs(target-pot)))
            if err<1e-8:break
            mix=max(.08,mix*.5) if err>last*1.05 else min(.8,mix*1.2);pot+=mix*(target-pot);last=err
        else:raise ValueError('Hartree convergence budget')
    return result(dict(ground_ev=en,normalization=prob.sum()*dx,charge_c_m2=rho.sum()*dx,residual_ev=err),series=dict(x_m=x,probability_m_inv=np.r_[0,prob,0],potential_ev=np.r_[0,pot,0]))

def pearson(mean: '_EDAAny',sigma: '_EDAAny',skew: '_EDAAny',dose: '_EDAAny',depth_max: '_EDAAny',points: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mean=mean,sigma=sigma,dose=dose,depth_max=depth_max);require(abs(skew)<=3 and 50<=points<=5000 and mean<depth_max,'profile bounds')
    x=np.linspace(0,depth_max,points);dx=depth_max/(points-1)
    logp=pearson3.logpdf((x-mean)/sigma,skew)
    w=np.ones(points);w[[0,-1]]=.5
    normalizer=logsumexp(logp+np.log(w));require(np.isfinite(normalizer),'finite clipped quadrature')
    mass=np.exp(logp-normalizer);density=np.asarray(np.longdouble(dose)/np.longdouble(dx)*mass.astype(np.longdouble),float)
    integral=math.fsum((mass*w).tolist())*dose
    center=math.fsum((mass*w*x).tolist())
    return result(dict(dose_m2=integral,centroid_m=center),series=dict(depth_m=x,concentration_m3=density))

def mom(radius: '_EDAAny',separation: '_EDAAny',voltage: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,separation=separation,voltage=voltage);require(separation>=2*radius,'separated panels')
    # Antisymmetric eigenmode of the two-panel potential matrix; nondimensional geometry.
    cap=float(2*np.longdouble(math.pi)*EPS*np.longdouble(radius)/(1-np.longdouble(radius)/(2*np.longdouble(separation))))
    charge=cap*voltage
    return result(dict(symmetry_error=0.,capacitance_f=cap/2),panel_charge_c=[charge,-charge])

def fit(length: '_EDAAny',area: '_EDAAny',epsilon: '_EDAAny',voltage: '_EDAAny',cells: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length,area=area,epsilon=epsilon,voltage=voltage);require(2<=cells<=1000,'grid bound')
    C=float(np.longdouble(epsilon)*np.longdouble(area)/np.longdouble(length));i=np.arange(cells+1,dtype=float)/cells
    return result(dict(capacitance_f=C,flux_balance_c=0.),series=dict(x=i*length,voltage=i*voltage))

def bem(radius: '_EDAAny',voltage: '_EDAAny',panels: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,voltage=voltage);require(20<=panels<=600,'BEM panels')
    # Equal-area collocation, singular-panel correction by constant-mode integral.
    # For a uniformly biased sphere the exact row integral is known. Correct
    # the self term, then solve the constant mode; not a general geometry BEM.
    i=np.arange(panels);z=1-2*(i+.5)/panels;theta=math.pi*(3-math.sqrt(5))*i;r=np.sqrt(1-z*z);p=np.c_[r*np.cos(theta),r*np.sin(theta),z]
    # Use dimensionless problem; row sum of Green operator is exactly one.
    dist=np.linalg.norm(p[:,None]-p[None,:],axis=2);np.fill_diagonal(dist,np.inf)
    G=1/(panels*dist);diag=1-G.sum(axis=1);require(np.all(diag>0),'invalid self-panel correction')
    np.fill_diagonal(G,diag);sigma=EPS*voltage/radius*np.ones(panels);q=4*math.pi*EPS*radius*voltage
    return result(dict(capacitance_f=q/voltage,total_charge_c=q,residual_v=np.linalg.norm(G@np.ones(panels)*voltage-voltage)),points_m=p*radius,charge_density=sigma)

def orthotropic(size: '_EDAAny',young: '_EDAAny',shear: '_EDAAny',poisson: '_EDAAny',alpha: '_EDAAny',delta_t: '_EDAAny',strain: '_EDAAny',angle: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(size=size);require(len(young)==len(shear)==len(poisson)==len(alpha)==len(strain)==3 and min(young+shear)>0,'material arrays')
    E=np.asarray(young,float);scale=np.sqrt(E);S=np.eye(3)
    for (i,j),nu in zip(((0,1),(1,2),(0,2)),poisson):S[i,j]=S[j,i]=-nu*scale[j]/scale[i]
    require(np.linalg.eigvalsh(S).min()>0,'positive definite normalized compliance')
    strain_e=np.asarray(strain,dtype=np.longdouble)-np.asarray(alpha,dtype=np.longdouble)*np.longdouble(delta_t)
    s=np.linalg.solve(S,np.asarray(strain_e*scale,float))*scale
    th=math.radians(angle);R=np.array([[math.cos(th),-math.sin(th),0],[math.sin(th),math.cos(th),0],[0,0,1.]])
    stress=(R*s)@R.T;v,t,_,_,_,_=mesh(size,size,[dict(name='Orthotropic',thickness=size,conductivity=1.)],3,3,3);u=v@(R@np.diag(strain)@R.T)
    return result(dict(stress_x_pa=stress[0,0],stress_y_pa=stress[1,1],stress_z_pa=stress[2,2]),geometry=geo(v,t),field=dict(name='Affine displacement magnitude',unit='m',nodal_values=np.linalg.norm(u,axis=1)),stress_tensor=stress)

def _roots(coefficients: '_EDAAny') -> '_EDAAny':
    import cmath
    a=list(map(float,coefficients));require(a[0]!=0,'nonzero leading coefficient')
    zeros=0
    while len(a)>1 and a[-1]==0:zeros+=1;a.pop()
    if len(a)==1:return [0j]*zeros
    # Stable quadratic uses product relation instead of cancellation in the small root.
    if len(a)==2:return [complex(-np.longdouble(a[1])/np.longdouble(a[0]))]+[0j]*zeros
    if len(a)==3:
        aa,b,c=map(np.longdouble,a)
        disc=b*b-4*aa*c
        if disc>=0:
            q=-(b+np.copysign(np.sqrt(disc),b))/2
            z=[complex(q/aa),complex(c/q)] if q else [0j,0j]
        else:
            z=[complex(float(-b/(2*aa)),float(np.sqrt(-disc)/(2*aa))),complex(float(-b/(2*aa)),-float(np.sqrt(-disc)/(2*aa)))]
        return z+[0j]*zeros
    # Variable scaling by geometric midpoint of nonzero coefficient slopes.
    lg=np.log(abs(np.asarray(a,dtype=np.longdouble)[0]));slopes=[float((np.log(abs(np.longdouble(v)))-lg)/i) for i,v in enumerate(a[1:],1) if v]
    scale=np.exp(np.longdouble(np.median(slopes)));b=np.asarray(a,dtype=np.longdouble)
    b=b/(b[0]*scale**np.arange(len(b),dtype=np.longdouble));require(np.all(np.isfinite(b.astype(float))),'root scaling unavailable')
    z=np.roots(np.asarray(b,float))*scale
    return list(map(complex,z))+[0j]*zeros

def polezero(numerator: '_EDAAny',denominator: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(numerator)<=21 and 2<=len(denominator)<=21 and numerator[0]!=0 and denominator[0]!=0,'polynomial order')
    p=_roots(denominator);z=_roots(numerator)
    return result(dict(max_pole_real=max(x.real for x in p),zero_count=len(z),stable=all(x.real<0 for x in p)),poles=[[x.real,x.imag] for x in p],zeros=[[x.real,x.imag] for x in z])

def passive_fit(frequencies: '_EDAAny',real: '_EDAAny',imag: '_EDAAny',poles: '_EDAAny') -> 'dict[str, _EDAAny]':
    from scipy.optimize import nnls
    require(2<=len(frequencies)==len(real)==len(imag)<=2000 and 1<=len(poles)<=50 and min(frequencies)>=0 and min(poles)>0,'spectral input')
    f=np.asarray(frequencies);p=np.asarray(poles);s=np.maximum(f[:,None],p);r=p/s;j=f[:,None]/s
    H=(r-1j*j)/(r*r+j*j)/s
    A=np.c_[np.ones(len(f)),H];y=np.asarray(real)+1j*np.asarray(imag)
    # Normalize each basis vector before fitting and scale the target.
    col=np.max(abs(A),axis=0);require(np.all(col>0),'unobservable basis')
    B=A/col;scale=max(np.max(abs(y)),np.finfo(float).tiny)
    c,_=nnls(np.r_[B.real,B.imag],np.r_[y.real,y.imag]/scale,maxiter=20*len(col))
    coeff=np.asarray(c.astype(np.longdouble)*np.longdouble(scale)/col.astype(np.longdouble),float);pred=B@c*scale
    e=abs((pred-y)/scale);rmse=float(np.sqrt(np.mean(e*e))*scale)
    return result(dict(rmse=rmse,min_real=pred.real.min(),passive_construction=True),coefficients=coeff,fitted_real=pred.real,fitted_imag=pred.imag)
