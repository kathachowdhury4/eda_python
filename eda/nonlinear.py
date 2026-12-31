"""Bounded diode-resistor network nonlinear DC, continuation, BDF2 and noise."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.optimize import root_scalar
from scipy.linalg import expm
from .spec import alternate_model as model,result,require,positive,nonnegative,ValidationError
DEFAULT=dict(supply=.6,resistance=1000.,isaturation=1e-12,nvt=.026)
# Fixture uses a manufactured exact operating point V=0.5 V; independent KCL sets supply.
DEFAULT['supply']=.5+DEFAULT['resistance']*DEFAULT['isaturation']*math.expm1(.5/DEFAULT['nvt'])

def diode_operating(supply: '_EDAAny',resistance: '_EDAAny',isaturation: '_EDAAny',nvt: '_EDAAny',initial: 'float'=0.,gmin: 'float'=0.) -> 'tuple[_EDAAny, ...]':
    positive(resistance=resistance,isaturation=isaturation,nvt=nvt);nonnegative(gmin=gmin)
    require(abs(supply/nvt)<=650 and abs(initial/nvt)<=650,'Exponent range exceeded')
    lo=min(0.,supply);hi=max(0.,supply);x=min(hi,max(lo,initial))
    def f(v: '_EDAAny') -> '_EDAAny':return (v-supply)/resistance+isaturation*math.expm1(v/nvt)+gmin*v
    if lo==hi:return 0.,0.,0
    # Bracketed Newton with bisection fallback, no artificial exponent clipping.
    for i in range(1000):
        r=f(x);scale=max(abs(supply)/resistance,isaturation,1e-30)
        if abs(r)<=1e-11*scale:return x,r,i+1
        if r>0:hi=x
        else:lo=x
        new=x-r/(1/resistance+isaturation/nvt*math.exp(x/nvt)+gmin)
        x=new if lo<new<hi else (lo+hi)/2
    raise ValidationError('Nonlinear DC did not converge')

@model('D04-F03','Safeguarded Newton diode DC','One-node resistor-fed Shockley diode, bracketed Newton KCL; not arbitrary nonlinear MNA','SI',DEFAULT,dict(node_v=.5),atol=1e-10)
def newton(supply: '_EDAAny',resistance: '_EDAAny',isaturation: '_EDAAny',nvt: '_EDAAny') -> 'dict[str, _EDAAny]':
    v,r,i=diode_operating(supply,resistance,isaturation,nvt);return result(dict(node_v=v,residual_a=r,iterations=i,diode_current_a=isaturation*math.expm1(v/nvt)))

@model('D04-F04','Diode source stepping homotopy','One nonlinear diode node, increasing source continuation and safeguarded Newton at each stage','SI',dict(**DEFAULT,steps=10),dict(node_v=.5))
def source_step(supply: '_EDAAny',resistance: '_EDAAny',isaturation: '_EDAAny',nvt: '_EDAAny',steps: 'int') -> 'dict[str, _EDAAny]':
    require(1<=steps<=200,'Source stepping budget');vs=[];v=0.
    for s in np.linspace(0,supply,steps+1):
        v,r,_=diode_operating(s,resistance,isaturation,nvt,v);vs.append(v)
    return result(dict(node_v=v,residual_a=r),series=dict(source_v=np.linspace(0,supply,steps+1),node_v=vs))

@model('D04-F05','Diode gmin stepping','One diode node with descending artificial conductance to zero; final result must satisfy original KCL','SI',dict(**DEFAULT,gmin_start=.1,steps=8),dict(node_v=.5))
def gmin_step(supply: '_EDAAny',resistance: '_EDAAny',isaturation: '_EDAAny',nvt: '_EDAAny',gmin_start: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(gmin_start=gmin_start);require(2<=steps<=100,'gmin budget');v=0.;ys=[];gs=np.r_[np.geomspace(gmin_start,gmin_start*1e-8,steps),0.]
    for g in gs:v,r,_=diode_operating(supply,resistance,isaturation,nvt,v,float(g));ys.append(v)
    return result(dict(node_v=v,residual_a=r),series=dict(gmin_s=gs,node_v=ys))

@model('D04-F08','BDF2 RC circuit integration','Constant-source RC with backward-Euler startup and fixed-step second-order backward differentiation','SI',dict(r=1000.,c=1e-6,v=1.,dt=.001,steps=2,x0=0.),dict(final_v=.8))
def bdf(r: 'float',c: 'float',v: 'float',dt: 'float',steps: 'int',x0: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,dt=dt);require(1<=steps<=10000,'Step budget');a=dt/(r*c);y=[x0,(x0+a*v)/(1+a)]
    for _ in range(steps-1):y.append((4*y[-1]-y[-2]+2*a*v)/(3+2*a))
    return result(dict(final_v=y[-1]),series=dict(time_s=np.arange(steps+1)*dt,voltage_v=y))

@model('D04-F17','Small-signal RC thermal noise','One resistor driving ideal shunt capacitor, Johnson noise PSD and exact finite-band integral','SI',dict(resistance=1000.,capacitance=1e-6,temperature=300.,f_low=0.,f_high=1/(2*math.pi*1000*1e-6)),dict(noise_variance_v2=1.380649e-23*300/1e-6/2),rtol=1e-9,atol=0.)
def noise(resistance: 'float',capacitance: 'float',temperature: 'float',f_low: 'float',f_high: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,temperature=temperature);require(0<=f_low<f_high,'Frequency band invalid');a=2*math.pi*resistance*capacitance;k=1.380649e-23
    return result(dict(noise_variance_v2=4*k*temperature*resistance/a*(math.atan(a*f_high)-math.atan(a*f_low)),dc_psd_v2_hz=4*k*temperature*resistance))

@model('D04-F24','Linear circuit state-space macromodel','Real continuous linear system, exact ZOH discretization via augmented matrix exponential; bounded dimension','SI',dict(a=[[-1.]],b=[[1.]],c=[[1.]],d=[[0.]],initial=[0.],input=[1.],dt=1.,steps=2),dict(first_output=0.,final_output=1-math.exp(-2)))
def state_space(a: 'list[_EDAAny]',b: 'list[_EDAAny]',c: 'list[_EDAAny]',d: 'list[_EDAAny]',initial: 'list[_EDAAny]',input: 'list[_EDAAny]',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(dt=dt);require(1<=steps<=1000,'Step budget');A,B,C,D=[np.asarray(x,float) for x in (a,b,c,d)];x=np.asarray(initial,float);u=np.asarray(input,float)
    require(x.ndim==u.ndim==1 and 1<=len(x)<=20 and 1<=len(u)<=10 and A.shape==(len(x),len(x)) and B.shape==(len(x),len(u)) and C.ndim==2 and C.shape[1]==len(x) and 1<=C.shape[0]<=20 and D.shape==(C.shape[0],len(u)),'State-space shape invalid')
    require(np.linalg.norm(A*dt,np.inf)<=50 and np.linalg.norm(B*dt,np.inf)<=50,'Matrix step norm limit');n=len(x);m=len(u);aug=np.zeros((n+m,n+m));aug[:n,:n]=A;aug[:n,n:]=B;E=expm(aug*dt);y=[C@x+D@u]
    for _ in range(steps):x=E[:n,:n]@x+E[:n,n:]@u;y.append(C@x+D@u)
    return result(dict(first_output=y[0][0],final_output=y[-1][0]),series=dict(time_s=np.arange(steps+1)*dt,outputs=y))
