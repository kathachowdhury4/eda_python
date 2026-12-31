"""Independent analytic transient/manufactured benchmarks with refinement."""
from typing import Any as _EDAAny
import copy,math,time
import numpy as np
from .electrothermal import DEFAULT,Grid,electricity,run

def base(n: '_EDAAny') -> '_EDAAny':
    x=copy.deepcopy(DEFAULT)
    x.update(shape=[n]*3,size_m=[1.,.8,.6],voltage_V=0.,initial_K=300.,ambient_K=300.,initial_mode_K=20.,duration_s=.4,initial_dt_s=.4/(n*n/2),time_error_K=.002,frame_count=4,robin_h_W_m2K=[0]*6,max_steps=250)
    x["layers"]=[{"fraction":1.,"sigma_S_m":100.,"sigma_alpha_K":0.,"k_W_mK":10.,"rho_cp_J_m3K":1000.,"velocity_m_s":0.}]
    return x

def diffusion(n: '_EDAAny') -> 'dict[str, _EDAAny]':
    c=base(n);r=run(c);amp=c["initial_mode_K"]
    axes=[(np.arange(n)+.5)/n for _ in range(3)];p=np.meshgrid(*axes,indexing="ij")
    exact=c["initial_K"]+amp*np.exp(-.01*math.pi**2*c["duration_s"]*sum(1/L**2 for L in c["size_m"]))*np.prod([np.cos(np.pi*x) for x in p],axis=0)
    error=float(np.max(abs(r["final_temperature_K"]-exact)))/amp
    return {"n":n,"cells":n**3,"relative_error":error,"grade":100*max(0.,1-error),"accepted_steps":r["accepted_steps"],"elapsed_s":r["elapsed_s"],"thermal_balance_max":max(x["thermal_balance"] for x in r["history"])}

def nonlinear(n: 'int'=10) -> 'dict[str, _EDAAny]':
    c=base(n);c.update(size_m=[.02,.015,.01],voltage_V=1.,initial_mode_K=0.,duration_s=.4,initial_dt_s=.01,time_error_K=.001,frame_count=8)
    c["layers"][0].update(sigma_S_m=10.,sigma_alpha_K=.01,k_W_mK=1.,rho_cp_J_m3K=1000.)
    r=run(c);a=10.*(1/.02)**2/1000.;alpha=.01;delta=(math.sqrt(1+2*alpha*a*c["duration_s"])-1)/alpha;exact=300+delta
    error=float(np.max(abs(r["final_temperature_K"]-exact)))/delta
    return {"n":n,"analytic_temperature_K":exact,"min_K":float(r["final_temperature_K"].min()),"max_K":float(r["final_temperature_K"].max()),"relative_error":error,"grade":100*max(0.,1-error),"accepted_steps":r["accepted_steps"],"rejected_steps":r["rejected_steps"],"elapsed_s":r["elapsed_s"],"current_balance_max":max(x["current_balance"] for x in r["history"])}

def parallel_layers(n: 'int'=12) -> 'dict[str, _EDAAny]':
    c=base(n);c.update(voltage_V=1.,initial_mode_K=0.);c["layers"]=[{**c["layers"][0],"fraction":.5,"sigma_S_m":10.},{**c["layers"][0],"fraction":.5,"sigma_S_m":100.}]
    g=Grid(c);v,p,r=electricity(g,g.initial);I=(10+100)/2*c["size_m"][1]*c["size_m"][2]/c["size_m"][0]
    err=abs(r["current_A"]-I)/I
    return {"current_A":r["current_A"],"analytic_A":I,"relative_error":err,"grade":100*max(0.,1-err),"power_balance":r["electrical_energy_error"]}

def advection(n: 'int'=10) -> 'dict[str, _EDAAny]':
    c=base(n);c.update(initial_mode_K=0.,initial_K=300.,ambient_K=300.,initial_dt_s=.1,frame_count=4);c["layers"][0]["velocity_m_s"]=.2
    r=run(c);error=float(np.max(abs(r["final_temperature_K"]-300.)))
    return {"constant_field_max_error_K":error,"grade":100*max(0.,1-error)}
