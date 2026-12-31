"""Reproducible analytical/manufactured benchmarks, not foundry sign-off."""
from __future__ import annotations
from typing import Any
from math import exp
import numpy as np
from eda.geometry import mesh
from eda.spec import clean
from eda.upgrade070.mna import Circuit
from eda.observability import instrument
from . import circuit,timing,routing,maxwell,electrothermal,hpc,workflow

def rc_spec() -> dict[str,Any]:
    return {"devices":[],"elements":[{"name":"V","kind":"V","a":"in","b":"0","value":0.,"waveform":[[0.,0.],[1.,1.]]},
            {"name":"R","kind":"R","a":"in","b":"out","value":1.},
            {"name":"C","kind":"C","a":"out","b":"0","value":1.}]}

def rc_benchmark() -> dict[str,Any]:
    expected=exp(-1.)
    coarse=circuit.bdf2(rc_spec(),1.,20)["rows"][-1]["node_voltages_v"]["out"]
    fine=circuit.bdf2(rc_spec(),1.,40)
    value=fine["rows"][-1]["node_voltages_v"]["out"]
    baseline=Circuit(rc_spec()).transient(1.,1/40,adaptive=False)["rows"][-1]["node_voltages_v"]["out"]
    error=abs(value-expected);ratio=abs(coarse-expected)/max(error,1e-30)
    passed=error<5e-4 and ratio>3 and error<abs(baseline-expected) and fine["max_absolute_kcl_residual"]<1e-8
    return {"passed":passed,"analytic":expected,"bdf2":value,"backward_euler":baseline,"error":error,"refinement_ratio":ratio,
            "kcl_residual":fine["max_absolute_kcl_residual"]}

def timing_fixture() -> dict[str,Any]:
    return {"nodes":["s","a","b","t"],"corners":["fast","slow"],"launches":{"s":[0.,.1]},
    "endpoints":{"t":{"capture":0.,"period":5.,"setup":.2,"hold":.1}},
    "edges":[{"source":a,"target":b,"delay":{"fast":d,"slow":[x*2 for x in d]}} for a,b,d in
             [("s","a",[.5,1.]),("a","t",[.5,1.]),("s","b",[.2,.3]),("b","t",[.3,.5])]]}

def timing_benchmark() -> dict[str,Any]:
    result=timing.multicorner(**timing_fixture())
    fast=result["corners"]["fast"]["t"];slow=result["corners"]["slow"]["t"]
    passed=(abs(fast["early"]-.5)<1e-12 and abs(fast["late"]-2.1)<1e-12 and
            abs(slow["setup_slack"]-.7)<1e-12 and abs(fast["hold_slack"]-.4)<1e-12 and
            fast["early_path"]==["s","b","t"] and slow["late_path"]==["s","a","t"])
    return {"passed":passed,"fast":fast,"slow":slow}

def routing_fixture() -> dict[str,Any]:
    return {"shape":[2,9,9],"obstacles":[[0,y,4] for y in range(9)],
            "nets":{"A":[[0,2,1],[0,2,7]],"B":[[0,6,1],[0,6,7]]},"clearance":1}

def routing_benchmark() -> dict[str,Any]:
    f=routing_fixture();result=routing.route(**f)
    return {"passed":result["status"]=="PASS" and result.get("via_count")==4 and not result.get("drc_violations"),
            "via_count":result.get("via_count"),"drc":result.get("drc_violations"),"expanded":result["expanded"]}

def maxwell_benchmark() -> dict[str,Any]:
    coarse=maxwell.cavity([8,8,6],[.02,.02,.01],100)
    fine=maxwell.cavity([16,16,12],[.02,.02,.01],100)
    error=fine["dispersion_relative_error"]
    ratio=coarse["dispersion_relative_error"]/max(error,1e-30)
    energies=np.array(fine["energy_j"])/fine["energy_j"][0]
    return {"passed":error<.01 and ratio>3 and fine["discrete_mode_max_error"]<1e-10 and np.max(energies)<1.3 and np.min(energies)>.7,
            "relative_frequency_error":error,"refinement_ratio":ratio,"mode_error":fine["discrete_mode_max_error"],
            "energy_range":[float(min(energies)),float(max(energies))]}

def thermal_fixture() -> dict[str,Any]:
    v,t,*_=mesh(1.,1.,[{"name":"die","thickness":1.,"conductivity":1.}],3,3,3)
    return {"vertices":v.tolist(),"tetrahedra":t.tolist(),
            "voltage_bc":[[int(i),float(v[i,0])] for i in range(len(v)) if v[i,0] in (0.,1.)],
            "thermal_bc":[[int(i),300.] for i in range(len(v)) if v[i,2]==0.],
            "sigma":2.,"conductivity":1.,"capacity":4.,"alpha":.01,"dt":.1,"steps":4}

def thermal_benchmark() -> dict[str,Any]:
    f=thermal_fixture();f["alpha"]=0.
    linear=electrothermal.transient(**f)
    f["alpha"]=.01
    nonlinear=electrothermal.transient(**f)
    history=nonlinear["history"];power=history[-1]["joule_power_w"]
    max_error=max(row["energy_relative_error"] for row in history)
    voltage_error=float(np.max(abs(np.array(linear["voltage_v"])-np.array(f["vertices"])[:,0])))
    return {"passed":abs(linear["history"][-1]["joule_power_w"]-2)<1e-9 and voltage_error<1e-9
            and 0<power<2 and history[-1]["max_temperature_k"]>300 and max_error<1e-6,
            "linear_reference_power_w":2.,"linear_computed_power_w":linear["history"][-1]["joule_power_w"],
            "nonlinear_power_w":power,"max_energy_relative_error":max_error,"linear_voltage_error":voltage_error,
            "nodes":nonlinear["nodes"],"cells":nonlinear["cells"],"peak_k":history[-1]["max_temperature_k"]}

def hpc_benchmark() -> dict[str,Any]:
    result=hpc.poisson([64,64,64],[1.,2.,4.],screen=.5)
    return {"passed":result["status"]=="PASS" and result["manufactured_relative_error"]<1e-8,**result}

def workflow_benchmark() -> dict[str,Any]:
    args={"spec":rc_spec(),"duration_s":1.,"steps":40}
    ref={"path":["rows",40,"node_voltages_v","out"],"expected":exp(-1.),
         "abs_tolerance":.0005,"rel_tolerance":0.,"source":"Closed-form unit RC ramp solution"}
    good=workflow.execute("circuit",args,[ref]);bad=workflow.execute("circuit",args,[{**ref,"expected":1.}])
    unqualified=workflow.execute("circuit",args)
    upgrade=workflow.upgrade_circuit(args,[ref])
    return {"passed":good["status"]=="REFERENCE_MATCH" and bad["status"]=="REJECTED" and unqualified["status"]=="EXECUTED_UNQUALIFIED" and upgrade["status"]=="PROMOTED",
            "selected":good["operation"],"correct_reference":good["status"],"bad_reference":bad["status"],
            "missing_reference":unqualified["status"],"comparison":good["comparisons"][0],"upgrade":upgrade}

@instrument("upgrade096.qualification.run")
def run() -> dict[str,Any]:
    rows={"circuit":rc_benchmark(),"ic":timing_benchmark(),"pcb":routing_benchmark(),
          "electromagnetic":maxwell_benchmark(),"3d":thermal_benchmark(),"hpc":hpc_benchmark(),"workflow":workflow_benchmark()}
    rows["validation"]={"passed":all(r["passed"] for r in rows.values()),
                         "method":"Closed-form, manufactured, refinement, conservation, DRC and negative reference checks"}
    return clean({"status":"PASS" if all(r["passed"] for r in rows.values()) else "FAIL",
            "areas":rows,"passed_areas":sum(bool(r["passed"]) for r in rows.values()),"industry_qualification":False,
            "scope":"Selected synthetic numerical benchmarks; no external competitor, field, GPU or foundry validation"})
