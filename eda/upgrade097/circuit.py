"""Variable-step BDF2 nonlinear charge MNA with breakpoint control and LTE rejection."""
from __future__ import annotations
import math
from typing import Any
import numpy as np
from eda.spec import require
from eda.errors import NumericalError
from eda.observability import instrument
from eda.upgrade070.mna import Circuit

@instrument("upgrade097.circuit.adaptive")
def adaptive(spec: dict[str,Any],duration_s: float,initial_step_s: float,rtol: float=1e-3,
             atol_v: float=1e-7,atol_a: float=1e-9,max_steps: int=20000) -> dict[str,Any]:
    require(all(np.isfinite(v) and v>0 for v in (duration_s,initial_step_s,rtol,atol_v,atol_a))
            and type(max_steps) is int and 2<=max_steps<=100000,"Variable BDF controls")
    c=Circuit(spec);x,q,_=c.dc(time=0.)
    older_x=x.copy();older_q=q.copy();previous_h=0.;t=0.
    targets=sorted({p[0] for e in c.elements for p in e.get("waveform",[]) if 0<p[0]<duration_s})+[duration_s]
    step=min(initial_step_s,duration_s);minimum=duration_s*1e-13
    rows=[{"time_s":0.,**c.display(x)}];rejected=0;accepted=0
    atol=np.full(c.N,atol_v);atol[len(c.nodes):]=atol_a
    for target in targets:
        previous_h=0. # hit each waveform kink exactly and restart history
        while t<target:
            require(accepted+rejected<max_steps,"Adaptive integration budget")
            h=min(step,target-t)
            endpoint=target if h==target-t else t+h
            require(endpoint>t,"Unrepresentable time increment")
            try:
                low,ql,*_=c.newton(x,c.z(endpoint),(x,q),h)
                if previous_h>0:
                    ratio=h/previous_h
                    a=(1+2*ratio)/(1+ratio)
                    prior=((1+ratio)*x/a-ratio*ratio*older_x/((1+ratio)*a),
                           (1+ratio)*q/a-ratio*ratio*older_q/((1+ratio)*a))
                    high,qh,_,history,residual=c.newton(x,c.z(endpoint),prior,h/a)
                    order=2
                else:
                    half,qhalf,*_=c.newton(x,c.z(t+h/2),(x,q),h/2)
                    high,qh,_,history,residual=c.newton(half,c.z(endpoint),(half,qhalf),h/2)
                    order=1
                err=float(np.max(abs(high-low)/(atol+rtol*np.maximum(abs(high),abs(low)))))
            except NumericalError:
                err=math.inf
            if err>1:
                rejected+=1
                if h<=minimum:
                    raise NumericalError("BDF local error tolerance unreachable")
                step=max(minimum,h*max(.1,.8/math.sqrt(err)))
                continue
            older_x,older_q,x,q=x,q,high,qh
            previous_h=h;t=endpoint;accepted+=1
            rows.append({"time_s":t,**c.display(x),"order":order,"lte_score":err,
                         "newton_iterations":len(history),"kcl_residual":float(np.max(abs(residual)))})
            step=h*min(2.,max(.5,.9/math.sqrt(max(err,1e-12))))
    return {"status":"PASS","accepted":accepted,"rejected":rejected,"rows":rows,"breakpoints":targets,
            "method":"Variable-step BDF2 with conservative BE comparison and breakpoint restart"}
