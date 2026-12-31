"""Nonlinear circuit analysis and additional bounded analytical/numerical circuit algorithms."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.linalg import expm
from .spec import model,result,require,positive,nonnegative,ValidationError
VT=.025
VREF=VT*math.log(2)
DIODE_NET=[{"type":"V","a":"in","b":"0","value":VREF+.001},{"type":"R","a":"in","b":"out","value":1000.},{"type":"D","a":"out","b":"0","value":1e-6}]
DEFAULT=dict(elements=DIODE_NET,probe="out",thermal_voltage=VT,max_iter=80,tol=1e-11)
def nonlinear(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny',source_scales: '_EDAAny',gmins: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(thermal_voltage=thermal_voltage,tol=tol);require(1<=max_iter<=250 and 1<=len(elements)<=100,"Nonlinear circuit bounds")
    nodes=set();vs=[]
    for e in elements:
        require(isinstance(e,dict) and set(e)=={"type","a","b","value"} and e["type"] in ("R","D","I","V"),"R/D/I/V elements only")
        require(isinstance(e["a"],str) and isinstance(e["b"],str) and e["a"]!=e["b"],"Invalid circuit nodes")
        if e["type"] in ("R","D"):positive(value=e["value"])
        nodes|={e["a"],e["b"]}
        if e["type"]=="V":vs.append(e)
    require("0" in nodes and probe in nodes and probe!="0","Ground/measurement node needed")
    names=sorted(nodes-{"0"});idx={s:i for i,s in enumerate(names)};N=len(names);size=N+len(vs);x=np.zeros(size)
    def evaluate(x: '_EDAAny',scale: '_EDAAny',gmin: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        f=np.zeros(size);J=np.zeros((size,size));f[:N]+=gmin*x[:N];J[:N,:N]+=gmin*np.eye(N);k=N
        def v(i: '_EDAAny') -> '_EDAAny':return x[i] if i is not None else 0.
        def stamp(i: '_EDAAny',j: '_EDAAny',c: '_EDAAny',g: '_EDAAny') -> None:
            if i is not None:
                f[i]+=c;J[i,i]+=g
                if j is not None:J[i,j]-=g
            if j is not None:
                f[j]-=c;J[j,j]+=g
                if i is not None:J[j,i]-=g
        for e in elements:
            a,b=idx.get(e["a"]),idx.get(e["b"]);typ=e["type"];w=e["value"];dv=v(a)-v(b)
            if typ=="R":stamp(a,b,dv/w,1/w)
            elif typ=="I":stamp(a,b,w*scale,0.)
            elif typ=="D":
                exponent=dv/thermal_voltage
                if exponent>100:return None,None
                diode=w*math.expm1(exponent);g=w*math.exp(exponent)/thermal_voltage;stamp(a,b,diode,g)
            else:
                if a is not None:f[a]+=x[k];J[a,k]+=1;J[k,a]+=1
                if b is not None:f[b]-=x[k];J[b,k]-=1;J[k,b]-=1
                f[k]=dv-w*scale;k+=1
        return f,J
    steps=0;history=[]
    for scale,gmin in zip(source_scales,gmins):
        for k in range(max_iter):
            f,J=evaluate(x,scale,gmin);require(f is not None,"Current iterate outside bounded exponential regime")
            residual=float(np.linalg.norm(f,np.inf))
            if residual<=tol:break
            try:delta=np.linalg.solve(J,-f)
            except np.linalg.LinAlgError as e:raise ValidationError("Singular nonlinear MNA") from e
            factor=1.
            for _ in range(40):
                candidate=x+factor*delta;ff,_=evaluate(candidate,scale,gmin)
                if ff is not None and np.linalg.norm(ff,np.inf)<residual:break
                factor*=.5
            else:raise ValidationError("Nonlinear line search failed")
            x=candidate;steps+=1
        else:raise ValidationError("Nonlinear Newton iteration limit")
        history.append({"source_scale":scale,"gmin_s":gmin,"residual":residual,"probe_v":float(x[idx[probe]])})
    return result({"probe_v":x[idx[probe]],"iterations":steps,"residual":residual},node_voltages={"0":0.,**dict(zip(names,x[:N]))},continuation=history)
@model("D04-F03","Damped Newton nonlinear R/D/I/V circuit","Dense MNA plus exact Shockley diode Jacobian, damped line search; no compact transistor models","SI",DEFAULT,dict(probe_v=VREF),atol=1e-8)
def newton(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny') -> '_EDAAny':return nonlinear(elements,probe,thermal_voltage,max_iter,tol,[1.],[0.])
@model("D04-F04","Source-stepping homotopy","Ramp independent sources, reuse converged iterate, final original circuit","SI",dict(**DEFAULT,steps=8),dict(probe_v=VREF),atol=1e-8)
def source_step(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny',steps: 'int') -> 'dict[str, _EDAAny]':
    require(2<=steps<=100,"Continuation steps");return nonlinear(elements,probe,thermal_voltage,max_iter,tol,np.linspace(0,1,steps),[0.]*steps)
@model("D04-F05","Gmin-stepping homotopy","Decay node-to-ground artificial conductance to exact zero; final original equations","SI",dict(**DEFAULT,initial_gmin=.01,steps=8),dict(probe_v=VREF),atol=1e-8)
def gmin_step(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny',initial_gmin: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(initial_gmin=initial_gmin);require(2<=steps<=100,"Continuation steps")
    return nonlinear(elements,probe,thermal_voltage,max_iter,tol,[1.]*(steps+1),list(np.geomspace(initial_gmin,initial_gmin*1e-8,steps))+[0.])
@model("D04-F08","Gear BDF2 RC transient","Constant timestep BDF2 after backward-Euler startup; one-pole circuit","SI",dict(r=1000.,c=1e-6,v=1.,dt=.001,steps=2,x0=0.),dict(final_v=.8))
def bdf(r: 'float',c: 'float',v: 'float',dt: 'float',steps: 'int',x0: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,dt=dt);require(1<=steps<=10000,"Step limit")
    a=dt/(r*c);y=[x0,(x0+a*v)/(1+a)]
    for k in range(2,steps+1):y.append((4*y[-1]-y[-2]+2*a*v)/(3+2*a))
    return result({"final_v":y[-1]},{"time_s":np.arange(steps+1)*dt,"voltage_v":y})
@model("D04-F09","Adaptive timestep RC transient","Embedded backward-Euler step doubling with Richardson extrapolation and conservative local error control","SI",dict(r=1000.,c=1e-6,v=1.,duration=.001,tol=1e-6,dt_initial=.0002),dict(final_v=1-math.exp(-1)),rtol=.002)
def adaptive(r: 'float',c: 'float',v: 'float',duration: 'float',tol: 'float',dt_initial: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,duration=duration,tol=tol,dt_initial=dt_initial);require(tol>=1e-12,"Tolerance below prototype budget")
    tau=r*c;t=0.;x=0.;ts=[t];ys=[x];dt=min(dt_initial,duration);rejected=0
    def be(x: '_EDAAny',dt: '_EDAAny') -> '_EDAAny':a=dt/tau;return (x+a*v)/(1+a)
    for _ in range(20000):
        if t>=duration:break
        dt=min(dt,duration-t);full=be(x,dt);half=be(be(x,dt/2),dt/2);err=abs(half-full)
        if err<=tol:
            x=2*half-full;t=min(t+dt,duration);ts.append(t);ys.append(x)
        else:rejected+=1
        dt*=min(2.,max(.2,.9*math.sqrt(tol/max(err,1e-30))))
        require(dt>duration*1e-15,"Adaptive step collapsed")
    else:raise ValidationError("Adaptive step budget exceeded")
    return result({"final_v":x,"accepted":len(ts)-1,"rejected":rejected},{"time_s":ts,"voltage_v":ys})
@model("D04-F10","DC continuation diode I–V sweep","Explicit Shockley device continuation samples with series resistor Newton MNA","SI",dict(supply=[0.,VREF+.001],resistance=1000.,isat=1e-6,thermal_voltage=VT),dict(final_probe_v=VREF),atol=1e-8)
def sweep(supply: 'list[_EDAAny]',resistance: 'float',isat: 'float',thermal_voltage: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,isat=isat,thermal_voltage=thermal_voltage);require(1<=len(supply)<=200,"Sweep bound")
    y=[]
    for v in supply:
        e=[{"type":"V","a":"in","b":"0","value":v},{"type":"R","a":"in","b":"out","value":resistance},{"type":"D","a":"out","b":"0","value":isat}]
        y.append(newton(e,"out",thermal_voltage,80,1e-13)["metrics"]["probe_v"])
    return result({"final_probe_v":y[-1]},{"supply_v":supply,"probe_v":y})
@model("D04-F17","Small-signal resistor thermal noise","Resistor 4kTR voltage-noise PSD, integrated over bandwidth with optional first-order RC low-pass filter","SI",dict(resistance=1000.,temperature=300.,f_low=0.,f_high=1e6,capacitance=0.),dict(variance_v2=1.6567788e-11),atol=1e-16)
def noise(resistance: 'float',temperature: 'float',f_low: 'float',f_high: 'float',capacitance: 'float') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,temperature=temperature);nonnegative(f_low=f_low,capacitance=capacitance);require(f_high>=f_low,"Frequency bounds")
    psd=4*1.380649e-23*temperature*resistance
    if capacitance:
        tau=resistance*capacitance;band=(math.atan(2*math.pi*tau*f_high)-math.atan(2*math.pi*tau*f_low))/(2*math.pi*tau)
    else:band=f_high-f_low
    v=psd*band;return result({"psd_v2_hz":psd,"variance_v2":v,"noise_variance_v2":v,"rms_v":math.sqrt(v)})
@model("D04-F20","Pole-zero extraction","Real polynomial numerator/denominator roots, no general transistor AC linearization","rad/s",dict(numerator=[1.,2.],denominator=[1.,3.,2.]),dict(max_pole_real=-1.,zero_count=1))
def polezero(numerator: 'list[_EDAAny]',denominator: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(numerator)<=21 and 2<=len(denominator)<=21 and numerator[0]!=0 and denominator[0]!=0,"Polynomial order")
    p=np.roots(denominator);z=np.roots(numerator)
    def coords(x: '_EDAAny') -> 'list[_EDAAny]':return [[v.real,v.imag] for v in x]
    return result({"max_pole_real":max(p.real),"zero_count":len(z),"stable":bool(np.all(p.real<0))},poles=coords(p),zeros=coords(z))
@model("D04-F21","Adjoint sensitivity linear DC network","Dense Gx=b, output cᵀx; solve Gᵀlambda=c and evaluate dJ/dp=-lambdaᵀ(dG)x+lambdaᵀdb","SI",dict(g=[[2.,0.],[0.,3.]],b=[2.,3.],c=[1.,0.],dg=[[1.,0.],[0.,0.]],db=[0.,0.]),dict(sensitivity=-.5))
def adjoint(g: 'list[_EDAAny]',b: 'list[_EDAAny]',c: 'list[_EDAAny]',dg: 'list[_EDAAny]',db: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    a=np.array(g,float);b=np.array(b,float);c=np.array(c,float);dg=np.array(dg,float);db=np.array(db,float)
    require(a.ndim==2 and a.shape[0]==a.shape[1] and 1<=len(a)<=100 and dg.shape==a.shape and b.shape==c.shape==db.shape==(len(a),),"Matrix dimensions")
    try:x=np.linalg.solve(a,b);lam=np.linalg.solve(a.T,c)
    except np.linalg.LinAlgError as e:raise ValidationError("Singular circuit matrix") from e
    return result({"output":float(c@x),"sensitivity":float(lam@(db-dg@x))})
@model("D04-F24","Linear state-space macromodel","Continuous LTI exact zero-order-hold discretization by augmented matrix exponential","SI",dict(a=[[-1.]],b=[[1.]],c=[[1.]],d=[[0.]],x0=[0.],inputs=[[1.],[1.]],dt=.5),dict(final_output=1-math.exp(-1)))
def statespace(a: 'list[_EDAAny]',b: 'list[_EDAAny]',c: 'list[_EDAAny]',d: 'list[_EDAAny]',x0: 'list[_EDAAny]',inputs: 'list[_EDAAny]',dt: 'float') -> 'dict[str, _EDAAny]':
    positive(dt=dt);a=np.array(a,float);b=np.array(b,float);c=np.array(c,float);d=np.array(d,float);x=np.array(x0,float);u=np.array(inputs,float)
    require(a.ndim==2 and b.ndim==c.ndim==d.ndim==u.ndim==2 and a.shape[0]==a.shape[1] and 1<=len(a)<=30 and 1<=b.shape[1]<=20 and 1<=len(u)<=5000,"State-space dimension")
    n=len(a);m=b.shape[1];require(b.shape[0]==n and c.shape[1]==n and d.shape==(c.shape[0],m) and x.shape==(n,) and u.shape[1]==m,"Incompatible matrices")
    E=expm(np.block([[a,b],[np.zeros((m,n+m))]])*dt);A,B=E[:n,:n],E[:n,n:];Y=[]
    for z in u:x=A@x+B@z;Y.append(c@x+d@z)
    return result({"final_output":Y[-1][0]},{"time_s":np.arange(1,len(Y)+1)*dt,"first_output":[y[0] for y in Y]},outputs=Y)
