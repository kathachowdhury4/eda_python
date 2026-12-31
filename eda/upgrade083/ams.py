"""Bidirectional event-driven analog/digital bridge.
MNA implicit step doubling, comparator hysteresis and localized events;
a deterministic digital policy drives a DAC source in the same circuit.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
from ..upgrade070.mna import Circuit

def simulate(project: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(set(project)=={"circuit","duration_s","max_step_s","sense_node","dac_source","low_V","high_V","dac_low_V","dac_high_V","initial_logic","invert","tolerance_V"},"AMS schema")
    c=Circuit(project["circuit"]);p=project;T=p["duration_s"];hmax=p["max_step_s"]
    require(0<hmax<=T and T/hmax<=20000 and p["low_V"]<p["high_V"] and p["sense_node"] in c.idx and p["initial_logic"] in (0,1) and type(p["invert"]) is bool and p["tolerance_V"]>0,"AMS controls")
    e=[e for e,_ in c.source if e["name"]==p["dac_source"]]
    require(len(e)==1 and e[0]["kind"]=="V" and "waveform" not in e[0],"DAC voltage source")
    source=e[0];logic=p["initial_logic"];sense=c.idx[p["sense_node"]]
    def drive() -> None:source["value"]=p["dac_high_V"] if (logic^p["invert"]) else p["dac_low_V"]
    drive();x,q,dc=c.dc(time=0);t=0.;rows=[{"time_s":0.,"logic":logic,**c.display(x)}];events=[];steps=0
    def integrate(x: '_EDAAny',q: '_EDAAny',t: '_EDAAny',h: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        full,_,_,_,_=c.newton(x,c.z(t+h),(x,q),h)
        mid,qm,_,_,_=c.newton(x,c.z(t+h/2),(x,q),h/2)
        end,qe,_,_,_=c.newton(mid,c.z(t+h),(mid,qm),h/2)
        return end,qe,float(np.max(np.abs(end[:len(c.nodes)]-full[:len(c.nodes)])))
    h=hmax
    breakpoints=sorted({float(row[0]) for e in c.elements for row in e.get("waveform",[]) if 0<row[0]<T})+[T]
    while t<T-1e-13*T:
        steps+=1;require(steps<=100000,"AMS step budget")
        limit=next(z for z in breakpoints if z>t+1e-13*T);h=min(h,limit-t)
        end,qe,err=integrate(x,q,t,h)
        if err>p["tolerance_V"]:
            h*=.5;require(h>T*1e-12,"AMS tolerance not reached");continue
        threshold=p["high_V"] if logic==0 else p["low_V"];cross=(x[sense]<threshold<=end[sense]) if logic==0 else (x[sense]>threshold>=end[sense])
        if cross:
            lo=0.;hi=h
            for _ in range(36):
                m=(lo+hi)/2;xx,qq,_=integrate(x,q,t,m)
                if (xx[sense]>=threshold if logic==0 else xx[sense]<=threshold):hi=m
                else:lo=m
                if hi-lo<=max(T*1e-12,1e-20):break
            h=hi;end,qe,_=integrate(x,q,t,h);logic=1-logic;events.append({"time_s":t+h,"logic":logic,"sense_V":float(end[sense])});drive()
        t+=h;x,q=end,qe;rows.append({"time_s":t,"logic":logic,**c.display(x)});h=min(hmax,h*1.5)
    return {"events":events,"rows":rows,"final_time_s":t,"scope":"MNA/comparator/ideal DAC bidirectional co-simulation; no arbitrary HDL event kernel"}
