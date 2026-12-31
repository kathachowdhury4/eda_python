"""Curated meaningful workload-size, harmonic-resolution and composed circuit profiles."""
from typing import Any as _EDAAny
import math,cmath
def cascade(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    a=400.+13*s;b=720.+11*s;c=1700.+17*s;d=900.+7*s;V=3.7
    par=b*(c+d)/(b+c+d)
    e=[{"type":"V","a":"in","b":"0","value":V},{"type":"R","a":"in","b":"mid","value":a},{"type":"R","a":"mid","b":"0","value":b},{"type":"R","a":"mid","b":"out","value":c},{"type":"R","a":"out","b":"0","value":d}]
    return {"elements":e,"probe":"out"},{"probe_v":V*par/(a+par)*d/(c+d)}
def diode_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=10+s;r=800.;vt=.025;isat=1e-6;vs=[.013+.00037*i for i in range(n)];supply=[v+r*isat*math.expm1(v/vt) for v in vs]
    return {"supply":supply,"resistance":r,"thermal_voltage":vt,"isat":isat},{"final_probe_v":vs[-1]}
def periodic(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=s if p=="P06" else (4+s%8);g0=3.13;g1=.63+s*.013 if p=="P09" else .71;f=.17 if p=="P06" else .19+s*.031;c=.52;omega=.73
    def diag(k: '_EDAAny') -> '_EDAAny':return g0+1j*c*(f+k*omega)
    # Continued fraction Schur complement, separate from dense direct matrix solve.
    left=diag(-n);right=diag(n);h=(g1/2)**2
    for j in range(-n+1,0):left=diag(j)-h/left
    for j in range(n-1,0,-1):right=diag(j)-h/right
    center=1/(diag(0)-h/left-h/right)
    return {"g0":g0,"g1":g1,"c":c,"frequency":f,"modulation":omega,"harmonics":n},{"center_gain":abs(center)}
def noise_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=8+s;weights=[1/(i+1) for i in range(n)];noise=[float(i+1) for i in range(n)]
    return {"conversion":[weights,[0.]*(n-1)+[1.]],"noise":noise},{"output_psd":sum(1/(i+1) for i in range(n))}
def pole_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Numerator order is actual workload and denominator has two separated known poles.
    n=s;return {"numerator":[1.]+[0.]*n,"denominator":[1.,4.25,3.25]},{"max_pole_real":-1.,"zero_count":n,"stable":True}
def adjoint_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=6+s;G=[[float(i+2) if i==j else 0. for j in range(n)] for i in range(n)];dg=[[float(i+1) if i==j else 0. for j in range(n)] for i in range(n)]
    return {"g":G,"b":[float(i+2) for i in range(n)],"c":[1.]*n,"dg":dg,"db":[0.]*n},{"output":float(n),"sensitivity":-sum((i+1)/(i+2) for i in range(n))}
def adjoint_composed(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    a=3.1+.09*s;b=5.2;link=.65;det=a*b-link*link
    # Inverse of coupled 2x2 system gives analytic derivative of output node 2 w.r.t. diagonal a.
    return {"g":[[a,-link],[-link,b]],"b":[1.,0.],"c":[0.,1.],"dg":[[1.,0.],[0.,0.]],"db":[0.,0.]},{"output":link/det,"sensitivity":-b*link/det**2}
def event_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=21+s;period=3.17;events=[[period*i,float(i%2==0)] for i in range(n)]
    return {"events":events,"initial":0.,"tau":.73,"threshold":.5,"end":period*n},{"crossings":n,"first_crossing":.73*math.log(2)}
def dielectric_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=5+s;return {"thicknesses":[.0001,.0003]*n,"epsilon_r":[2.,6.]*n},{"effective_epsilon":4.}
def dielectric_composed(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    t=.0001+s*.000003;e=3.1+s*.017
    return {"thicknesses":[t,.0002,.0003],"epsilon_r":[e,4.3,7.1]},{"effective_epsilon":(t+.0005)/(t/e+.0002/4.3+.0003/7.1)}
def box_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    a=.113+.013*s;return {"half_extent":[a,2*a,3*a],"point":[1.5*a,0.,0.]},{"distance_m":.5*a}
def ortho_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Geometry changes while uniform prescribed strain/temperature preserve constitutive stress.
    return {"size":.003+s*.00017,"young":[1e11]*3,"shear":[4e10]*3,"poisson":[.25]*3,"alpha":[1e-5]*3,"delta_t":11.3,"strain":[0.,0.,0.],"angle":0.},{"stress_x_pa":-2.26e7,"stress_y_pa":-2.26e7}
RECIPES={}
def add(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:RECIPES[(f,p)]=(fn,rtol,atol)
for f in ("D04-F01","D04-F02"):add(f,"P09",cascade)
add("D04-F10","P05",diode_scale,atol=1e-9)
add("D04-F15","P06",lambda m,s:periodic(m,s,"P06"))
add("D04-F15","P09",lambda m,s:periodic(m,s,"P09"))
add("D04-F16","P05",noise_scale)
add("D04-F20","P05",pole_scale)
add("D04-F21","P05",adjoint_scale)
add("D04-F21","P09",adjoint_composed)
add("D04-F22","P05",event_scale)
add("D18-F14","P05",dielectric_scale)
add("D18-F14","P09",dielectric_composed)
add("D18-F11","P05",box_scale)
add("D15-F15","P05",ortho_scale)
