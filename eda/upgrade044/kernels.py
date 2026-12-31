"""Numerically stable periodic circuits, optical confinement and 3D geometry."""
from typing import Any as _EDAAny
import math,itertools
from fractions import Fraction
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import erfcx, log_ndtr
from ..spec import require,positive,nonnegative,result
from ..geometry import geo
from ..upgrade038.numeric import product


def periodic_ac(g0: '_EDAAny',g1: '_EDAAny',c: '_EDAAny',frequency: '_EDAAny',modulation: '_EDAAny',harmonics: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(g0=g0,c=c,modulation=modulation);nonnegative(frequency=frequency)
    require(abs(g1)<g0 and 1<=harmonics<=20,'stable conductance')
    k=np.arange(-harmonics,harmonics+1);diag=g0+1j*c*(frequency+k*modulation);a=np.zeros((3,len(k)),complex)
    a[1]=diag;a[0,1:]=g1/2;a[2,:-1]=g1/2
    b=np.zeros(len(k),complex);b[harmonics]=1
    x=solve_banded((1,1),a,b);r=diag*x-b;r[:-1]+=g1/2*x[1:];r[1:]+=g1/2*x[:-1]
    return result(dict(center_gain=abs(x[harmonics]),residual=np.linalg.norm(r)),sideband=k,amplitude=np.abs(x))


def covariance(conversion: '_EDAAny',noise: '_EDAAny') -> 'dict[str, _EDAAny]':
    H=np.asarray(conversion,float);require(H.ndim==2 and 1<=H.shape[0]<=100 and H.shape[1]==len(noise)<=100 and min(noise)>=0,'conversion shape')
    # Square-root PSD factors preserve tiny cross terms before multiplication.
    w=H*np.sqrt(np.asarray(noise));C=w@w.T
    return result(dict(output_psd=C[0,0]),covariance=C)


def adjoint(g: '_EDAAny',b: '_EDAAny',c: '_EDAAny',dg: '_EDAAny',db: '_EDAAny') -> 'dict[str, _EDAAny]':
    G=np.asarray(g,float);B=np.asarray(b,float);C=np.asarray(c,float);D=np.asarray(dg,float);DB=np.asarray(db,float)
    require(G.ndim==2 and 1<=len(G)<=100 and G.shape==(len(G),len(G)) and D.shape==G.shape and B.shape==C.shape==DB.shape==(len(G),),'matrix shape')
    # Row equilibration before the primal and transposed systems.
    scale=np.max(abs(G),axis=1);require(min(scale)>0,'singular matrix')
    A=G/scale[:,None];x=np.linalg.solve(A,B/scale);lam=np.linalg.solve(A.T,C)/scale
    residual=[math.fsum([float(d),*(-float(a)*float(v) for a,v in zip(row,x))]) for d,row in zip(DB,D)]
    return result(dict(output=math.fsum(float(a)*float(v) for a,v in zip(C,x)),sensitivity=math.fsum(float(a)*float(v) for a,v in zip(lam,residual))))


def slab(core: '_EDAAny',cladding: '_EDAAny',half_width: '_EDAAny',wavelength: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(core=core,cladding=cladding,half_width=half_width,wavelength=wavelength);require(core>cladding,'index ordering')
    delta=math.sqrt(core-cladding)*math.sqrt(core+cladding)
    V=product([2,math.pi,half_width,delta],[wavelength]);positive(V=V)
    # u/V = cos(u) on the even fundamental branch. No singular tangent.
    if V<1e-6:t=brentq(lambda t:t-math.cos(V*t),0,1,xtol=1e-15)
    else:
        u=brentq(lambda u:math.cos(u)-u/V,0,min(V,math.pi/2),xtol=1e-15);t=u/V
    ne=math.hypot(cladding,delta*math.sqrt(max(0.,1-t*t)))
    return result(dict(guided=True,effective_index=ne,normalized_frequency=V))


def rans(half_height: '_EDAAny',nu: '_EDAAny',pressure_gradient: '_EDAAny',mixing: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(half_height=half_height,nu=nu,pressure_gradient=pressure_gradient);nonnegative(mixing=mixing);require(10<=n<=1000,'mesh bounds')
    y=np.linspace(0,half_height,n+1);yw=y.astype(np.longdouble);tau=np.longdouble(pressure_gradient)*(np.longdouble(half_height)-yw);ell=np.longdouble(mixing)*yw;visc=np.longdouble(nu)
    shear=2*tau/(visc+np.hypot(visc,2*ell*np.sqrt(tau)))
    u=np.r_[0,np.cumsum((shear[:-1]+shear[1:])*np.diff(yw)/2)]
    residual=np.max(abs(visc*shear+(ell*shear)**2-tau))
    return result(dict(wall_velocity=0.,center_velocity=float(u[-1]),shear_residual=float(residual)),series=dict(wall_distance_m=y,velocity_m_s=u.astype(float)))


def flex(radius: '_EDAAny',thickness: '_EDAAny',angle_deg: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,thickness=thickness);require(radius>thickness/2 and 0<=angle_deg<=360,'bend dimensions')
    return result(dict(strain=product([thickness],[2,radius]),arc_length_m=product([radius,angle_deg,math.pi],[180])))


def determinant(v: '_EDAAny') -> '_EDAAny':
    a,b,c=[[Fraction(x)-Fraction(y) for x,y in zip(row,v[0])] for row in v[1:]]
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def refine(vertices: '_EDAAny',values: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(vertices)==4 and all(len(row)==3 for row in vertices) and len(values)==4,'tetra shape')
    vol=abs(determinant(vertices))/6;positive(volume=float(vol))
    a,b=max(itertools.combinations(range(4),2),key=lambda p:sum((Fraction(x)-Fraction(y))**2 for x,y in zip(vertices[p[0]],vertices[p[1]])))
    mid=[float((Fraction(x)+Fraction(y))/2) for x,y in zip(vertices[a],vertices[b])]
    v=[list(x) for x in vertices]+[mid];t=[[4 if i==j else i for i in range(4)] for j in (a,b)]
    child=[]
    for q in t:
        d=determinant([v[i] for i in q]);require(d!=0,'degenerate child')
        if d<0:q[1],q[2]=q[2],q[1]
        child.append(abs(d)/6)
    require(math.isclose(float(sum(child)),float(vol),rel_tol=1e-10),'volume conservation')
    return result(dict(children=2,volume=float(sum(child))),geometry=geo(np.asarray(v),np.asarray(t)),field=dict(name='Interpolated input field',unit='input',nodal_values=values+[float((Fraction(values[a])+Fraction(values[b]))/2)]))


def constrained(means: '_EDAAny',sigmas: '_EDAAny',constraint_means: '_EDAAny',constraint_sigmas: '_EDAAny',incumbent: '_EDAAny',bound: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(means)==len(sigmas)==len(constraint_means)==len(constraint_sigmas)>0 and min(sigmas+constraint_sigmas)>=0,'posterior vectors')
    scores=[];logs=[]
    for m,s,c,cs in zip(means,sigmas,constraint_means,constraint_sigmas):
        lp=float(log_ndtr((bound-c)/cs)) if cs else (0. if c<=bound else -math.inf)
        d=incumbent-m
        if s==0:le=math.log(d) if d>0 else -math.inf
        else:
            z=d/s
            if z < -1e6:le=-math.inf
            elif z < -8:
                # Mills ratio expansion for EI/phi(z): alternating terms with optimal truncation.
                q=1/z**2;term=q;total=term
                for j in range(1,256):
                    nxt=-term*(2*j+1)*q
                    if abs(nxt)>=abs(term):break
                    total+=nxt;term=nxt
                    if abs(term)<abs(total)*1e-16:break
                le=math.log(s)-.5*z*z-.5*math.log(2*math.pi)+math.log(total)
            else:
                if z<0:
                    f=1+z*math.sqrt(math.pi/2)*float(erfcx(-z/math.sqrt(2)))
                    le=math.log(s)-.5*z*z-.5*math.log(2*math.pi)+math.log(f)
                else:
                    ei=d*math.exp(float(log_ndtr(z)))+s*math.exp(-.5*z*z)/math.sqrt(2*math.pi)
                    le=math.log(ei) if ei>0 else -math.inf
        logs.append(le+lp);scores.append(math.exp(le+lp))
    # Preserve the existing tie convention for machine-representable outputs.
    return result(dict(selected_index=int(np.argmax(scores))),acquisition=scores)
