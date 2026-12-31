"""D04, D12, D13: bounded passive linear circuit, compact power and parasitic models."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import lil_matrix, csc_matrix
from scipy.sparse.linalg import spsolve, MatrixRankWarning
import warnings
from .spec import model, result, require, positive, nonnegative, ValidationError
EPS0=8.8541878128e-12
DEFAULT=[{"type":"V","a":"in","b":"0","value":5.},{"type":"R","a":"in","b":"out","value":1000.},{"type":"R","a":"out","b":"0","value":1000.}]

def mna(elements: '_EDAAny',frequency: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    require(1<=len(elements)<=250,"Circuit limited to 250 elements")
    nodes=set()
    for e in elements:
        require(isinstance(e,dict) and set(e)=={"type","a","b","value"},"Each element requires type/a/b/value")
        require(e["type"] in ("R","V","I","C","L"),"Unsupported element")
        require(all(isinstance(e[k],str) and 0<len(e[k])<=64 for k in ("a","b")) and e["a"]!=e["b"],"Invalid endpoints")
        require(type(e["value"]) in (int,float),"Numeric value required")
        if e["type"] in ("R","C","L"):positive(value=e["value"])
        if e["type"] in ("C","L"):require(frequency is not None,"DC prototype only accepts R/V/I")
        nodes.update([e["a"],e["b"]])
    require("0" in nodes,"Ground node 0 is required")
    names=sorted(nodes-{"0"}); require(names,"No non-ground nodes")
    idx={s:i for i,s in enumerate(names)}; vs=[e for e in elements if e["type"]=="V"]
    size=len(names)+len(vs);dtype=complex if frequency is not None else float
    A=lil_matrix((size,size),dtype=dtype);z=np.zeros(size,dtype=dtype);vindex=0
    def add(i: '_EDAAny',j: '_EDAAny',k: '_EDAAny') -> None:
        if i is not None and j is not None:A[i,j]+=k
    for e in elements:
        a,b=idx.get(e["a"]),idx.get(e["b"]);t,v=e["type"],e["value"]
        if t=="V":
            k=len(names)+vindex;vindex+=1
            add(a,k,1);add(b,k,-1);add(k,a,1);add(k,b,-1);z[k]=v
        elif t=="I":
            if a is not None:z[a]-=v
            if b is not None:z[b]+=v
        else:
            g=1/v if t=="R" else 2j*math.pi*frequency*v if t=="C" else 1/(2j*math.pi*frequency*v)
            add(a,a,g);add(b,b,g);add(a,b,-g);add(b,a,-g)
    A=csc_matrix(A)
    with warnings.catch_warnings():
        warnings.simplefilter("error",MatrixRankWarning)
        try:x=spsolve(A,z)
        except (MatrixRankWarning,RuntimeError) as exc:raise ValidationError("Singular or floating circuit") from exc
    require(np.all(np.isfinite(x)),"Singular or invalid system")
    residual=float(np.linalg.norm(A@x-z,np.inf));require(residual<=1e-7*max(1.,float(np.linalg.norm(z,np.inf))),"MNA residual exceeds scaled bound")
    return names,x,residual

@model("D04-F01","Modified nodal DC analysis","Linear R/V/I circuits, explicit ground; bounded sparse MNA","SI",dict(elements=DEFAULT,probe="out"),dict(probe_v=2.5))
def dc(elements: '_EDAAny',probe: 'str') -> 'dict[str, _EDAAny]':
    nodes,x,r=mna(elements);require(probe=="0" or probe in nodes,"Unknown probe")
    return result({"probe_v":0. if probe=="0" else x[nodes.index(probe)],"residual":r},node_voltages={"0":0.,**dict(zip(nodes,x[:len(nodes)]))},source_currents=x[len(nodes):])
@model("D04-F02","Sparse direct MNA","Same DC linear model with sparse direct solve and residual diagnostic","SI",dict(elements=DEFAULT,probe="out"),dict(probe_v=2.5,residual=0.))
def sparse(elements: '_EDAAny',probe: 'str') -> 'dict[str, _EDAAny]':return dc(elements,probe)
@model("D04-F06","Backward Euler RC integration","Single RC step input; fixed step backward Euler","SI",dict(r=1000.,c=1e-6,v=1.,dt=.001,steps=2,x0=0.),dict(final_v=.75))
def rc_be(r: 'float',c: 'float',v: 'float',dt: 'float',steps: 'int',x0: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,dt=dt);require(1<=steps<=10000,"steps out of range")
    a=dt/(r*c);y=[x0]
    for _ in range(steps):y.append((y[-1]+a*v)/(1+a))
    return result({"final_v":y[-1]},{"time_s":np.arange(steps+1)*dt,"voltage_v":y})
@model("D04-F07","Trapezoidal RC integration","Single RC step, constant input after t=0; fixed step","SI",dict(r=1000.,c=1e-6,v=1.,dt=.001,steps=2,x0=0.),dict(final_v=8/9))
def rc_trap(r: 'float',c: 'float',v: 'float',dt: 'float',steps: 'int',x0: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,dt=dt);require(1<=steps<=10000,"steps out of range")
    a=dt/(2*r*c);y=[x0]
    for _ in range(steps):y.append(((1-a)*y[-1]+2*a*v)/(1+a))
    return result({"final_v":y[-1]},{"time_s":np.arange(steps+1)*dt,"voltage_v":y})
@model("D04-F11","Small-signal AC MNA","Linear RLC independent sinusoidal sources, frequency sweep","SI",dict(elements=[{"type":"V","a":"in","b":"0","value":1.},{"type":"R","a":"in","b":"out","value":1000.},{"type":"C","a":"out","b":"0","value":1e-6}],probe="out",frequencies=[159.15494309189535,1000.]),dict(first_magnitude=math.sqrt(.5)))
def ac(elements: 'list[_EDAAny]',probe: 'str',frequencies: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(frequencies)<=500,"Frequency sweep limit");mag=[];phase=[]
    for f in frequencies:
        positive(frequency=f);n,x,_=mna(elements,f);require(probe in n,"Unknown probe");val=x[n.index(probe)];mag.append(abs(val));phase.append(np.angle(val,deg=True))
    return result({"first_magnitude":mag[0]},{"frequency_hz":frequencies,"magnitude":mag,"phase_deg":phase})
@model("D04-F12","RC transient exact reference","Closed-form one-pole RC response; no general SPICE transient","SI",dict(r=1000.,c=1e-6,v=1.,duration=.001,n=101,x0=0.),dict(final_v=1-math.exp(-1)))
def rc_exact(r: 'float',c: 'float',v: 'float',duration: 'float',n: 'int',x0: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,duration=duration);require(2<=n<=5001,"n out of range");t=np.linspace(0,duration,n);y=v+(x0-v)*np.exp(-t/(r*c))
    return result({"final_v":y[-1]},{"time_s":t,"voltage_v":y})
@model("D04-F23","Piecewise linear source","Linear time interpolation, endpoint hold; strictly increasing times","SI",dict(times=[0.,1.,2.],values=[0.,2.,0.],sample=[.5,1.5]),dict(first=1.))
def pwl(times: 'list[_EDAAny]',values: 'list[_EDAAny]',sample: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(times)==len(values)>=2 and len(sample)>0 and all(b>a for a,b in zip(times,times[1:])),"Invalid PWL data")
    y=np.interp(sample,times,values);return result({"first":y[0]},{"time_s":sample,"value":y})

@model("D12-F01","CMOS switching power","P = alpha C V² f; single effective capacitance","SI",dict(alpha=.5,c=1e-12,v=1.,f=1e9),dict(power_w=.0005))
def dynamic(alpha: 'float',c: 'float',v: 'float',f: 'float') -> 'dict[str, _EDAAny]':
    require(0<=alpha<=1,"alpha must be in [0,1]");nonnegative(c=c,v=v,f=f);return result({"power_w":alpha*c*v*v*f})
@model("D12-F05","Activity factor","Rising-transition activity per sampled cycle, binary trace","dimensionless",dict(bits=[0,1,1,0,1]),dict(rising_activity=.5))
def activity(bits: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(bits)>=2 and all(b in (0,1) for b in bits),"Binary trace required")
    return result({"rising_activity":sum(a==0 and b==1 for a,b in zip(bits,bits[1:]))/(len(bits)-1),"toggle_fraction":sum(a!=b for a,b in zip(bits,bits[1:]))/(len(bits)-1)})
@model("D12-F06","Toggle trace power","Single signal power from rising transitions per sample cycle","SI",dict(bits=[0,1,1,0,1],c=1e-12,v=1.,f=1e9),dict(power_w=.0005))
def toggle(bits: 'list[_EDAAny]',c: 'float',v: 'float',f: 'float') -> 'dict[str, _EDAAny]':
    return dynamic(activity(bits)["metrics"]["rising_activity"],c,v,f)
@model("D12-F11","DVFS energy","One operation uses specified cycles at constant voltage/frequency; fixed leakage power","SI",dict(c=1e-12,v=1.,cycles=1000,f=1e9,leak=1e-3),dict(energy_j=2e-9),atol=1e-14)
def dvfs(c: 'float',v: 'float',cycles: 'int',f: 'float',leak: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(c=c,v=v,cycles=cycles,leak=leak);positive(f=f);return result({"energy_j":cycles*c*v*v+leak*cycles/f,"latency_s":cycles/f})
@model("D12-F14","Resistive PDN nodal analysis","Linear R/V/I PDN, one observation node","SI",dict(elements=[{"type":"V","a":"vdd","b":"0","value":1.},{"type":"R","a":"vdd","b":"load","value":.1},{"type":"I","a":"load","b":"0","value":.2}],probe="load",nominal=1.),dict(droop_v=.02))
def pdn(elements: 'list[_EDAAny]',probe: 'str',nominal: 'float') -> 'dict[str, _EDAAny]':
    r=dc(elements,probe);r["metrics"]["droop_v"]=nominal-r["metrics"]["probe_v"];return r

@model("D13-F01","Sheet resistance","Rectangular uniform conductive sheet","SI",dict(sheet=2.,length=1e-3,width=1e-4),dict(resistance_ohm=20.))
def sheet(sheet: 'float',length: 'float',width: 'float') -> 'dict[str, _EDAAny]':
    positive(sheet=sheet,length=length,width=width);return result({"resistance_ohm":sheet*length/width})
@model("D13-F02","Via resistance","Uniform cylindrical via, no spreading/contact resistance","SI",dict(rho=2e-8,length=1e-5,radius=1e-6),dict(resistance_ohm=2e-8*1e-5/(math.pi*1e-12)))
def via(rho: 'float',length: 'float',radius: 'float') -> 'dict[str, _EDAAny]':
    positive(rho=rho,length=length,radius=radius);return result({"resistance_ohm":rho*length/(math.pi*radius**2)})
@model("D13-F03","Parallel plate capacitance","Uniform dielectric, no edge fields","SI",dict(er=4.,area=1e-6,gap=1e-4),dict(capacitance_f=EPS0*.04),atol=1e-16)
def capacitor(er: 'float',area: 'float',gap: 'float') -> 'dict[str, _EDAAny]':
    positive(er=er,area=area,gap=gap);return result({"capacitance_f":EPS0*er*area/gap})
@model("D13-F08","Lossy transmission line","Uniform RLGC, propagation constant and characteristic impedance","SI",dict(r=1.,l=2.5e-7,g=0.,c=1e-10,f=1e9,length=.1),dict(z0_magnitude=50.00000506605894),rtol=2e-5)
def tline(r: 'float',l: 'float',g: 'float',c: 'float',f: 'float',length: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(r=r,g=g,length=length);positive(l=l,c=c,f=f);w=2*np.pi*f;z=r+1j*w*l;y=g+1j*w*c;gamma=np.sqrt(z*y);z0=np.sqrt(z/y)
    return result({"z0_magnitude":abs(z0),"attenuation_np":gamma.real*length,"phase_rad":gamma.imag*length})
@model("D13-F09","Skin depth","Good conductor, high-frequency classical skin depth","SI",dict(rho=1.7e-8,mu=4e-7*math.pi,f=1e9),dict(depth_m=math.sqrt(1.7e-8/(math.pi*1e9*4e-7*math.pi))),atol=1e-14)
def skin(rho: 'float',mu: '_EDAAny',f: 'float') -> 'dict[str, _EDAAny]':
    positive(rho=rho,mu=mu,f=f);return result({"depth_m":math.sqrt(rho/(math.pi*f*mu))})
