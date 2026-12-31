"""Independent manufactured and negative reference fixtures for deeper solver gates."""
from __future__ import annotations
from typing import Any
from math import exp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from eda.spec import clean
from eda.observability import instrument
from eda.upgrade096 import qualification as u96
from . import circuit,timing,pcb,em,field,multiphysics,workflow

def circuit_case() -> dict[str,Any]:
    args={"spec":u96.rc_spec(),"duration_s":1.,"initial_step_s":.2,"rtol":1e-4}
    r=circuit.adaptive(**args);computed=r["rows"][-1]["node_voltages_v"]["out"]
    error=abs(computed-exp(-1.))
    return {"passed":error<3e-4 and r["rejected"]>0 and max(row.get("lte_score",0.) for row in r["rows"])<=1,
            "error":error,"accepted":r["accepted"],"rejected":r["rejected"],"computed":computed}

def timing_fixture() -> dict[str,Any]:
    f=u96.timing_fixture()
    f["launches"]={"s":{"clock":"a","arrival":[0.,.1]}}
    f["endpoints"]={"t":{"clock":"b","capture":0.,"setup":.2,"hold":.1}}
    return {**f,"clocks":{"a":2.,"b":2.},"synchronous":[],"exceptions":[]}

def timing_case() -> dict[str,Any]:
    args=timing_fixture();cdc=timing.clocked(**args)
    args["synchronous"]=[["a","b"]];violation=timing.clocked(**args)
    args["exceptions"]=[{"launch":"s","endpoint":"t","kind":"multicycle","cycles":3}]
    ok=timing.clocked(**args)
    return {"passed":cdc["status"]=="CDC_REVIEW_REQUIRED" and violation["status"]=="VIOLATIONS" and ok["status"]=="PASS",
            "cdc":cdc["status"],"normal":violation["status"],"multicycle":ok["status"],"paths":ok["paths"]}

def pcb_case() -> dict[str,Any]:
    args=u96.routing_fixture()
    result=pcb.optimize(**args)
    return {"passed":result["status"]=="PASS" and not result["drc_violations"] and len(result["trials"])>=2,
            "cost":result["cost"],"trials":result["trials"],"expanded":result["expanded"]}

def em_fixture() -> dict[str,Any]:
    er=np.ones((10,10,10));er[5:]=3.
    sig=np.zeros_like(er);sig[5:]=.02
    return {"shape":[10]*3,"spacing":[.001]*3,"steps":80,"sources":[{"axis":2,"index":[2,4,4],"amplitude":100.}],
            "probes":[{"axis":2,"index":[7,4,4]}],"pulse_center_s":2e-11,"pulse_width_s":8e-12,
            "epsilon_r":er.tolist(),"sigma":sig.tolist()}

def em_case() -> dict[str,Any]:
    r=em.driven(**em_fixture());last=r["trace"][-1]
    amplitude=max(abs(row["probes_v_m"][0]) for row in r["trace"])
    return {"passed":r["energy_relative_error"]<1e-8 and amplitude>0 and last["dissipated_energy_j"]>0,
            "energy_relative_error":r["energy_relative_error"],"probe_max_v_m":amplitude,"final":last}

def _reference(k: np.ndarray,rhs: np.ndarray,screen: float) -> np.ndarray:
    shape=k.shape;n=k.size;ii=[];jj=[];vv=[]
    for idx in np.ndindex(shape):
        row=int(np.ravel_multi_index(idx,shape));diagonal=screen
        for axis,N in enumerate(shape):
            for side in (-1,1):
                p=list(idx);p[axis]+=side
                if p[axis]<0 or p[axis]>=N:
                    a=k[idx]*(N+1)**2
                else:
                    adj=tuple(p);a=(N+1)**2/(.5/k[idx]+.5/k[adj])
                    ii.append(row);jj.append(int(np.ravel_multi_index(adj,shape)));vv.append(-a)
                diagonal+=a
        ii.append(row);jj.append(row);vv.append(diagonal)
    matrix=coo_matrix((vv,(ii,jj)),shape=(n,n)).tocsr()
    return spsolve(matrix,rhs.ravel()).reshape(shape)

def field_case() -> dict[str,Any]:
    shape=(8,7,6);rng=np.random.default_rng(97);k=np.exp(rng.uniform(0,2,shape));b=rng.normal(size=shape)
    expected=_reference(k,b,.5)
    result=field.solve(list(shape),k.tolist(),b.tolist(),screen=.5)
    error=float(np.linalg.norm(np.asarray(result["field"])-expected)/np.linalg.norm(expected))
    return {"passed":result["status"]=="PASS" and error<1e-8,"relative_error":error,
            "residual":result["relative_residual"],"iterations":result["iterations"],"contrast":result["contrast"]}

def multiphysics_fixture() -> dict[str,Any]:
    f=u96.thermal_fixture()
    # Fully prescribed uniform hot field permits independent free-expansion solution.
    f["thermal_bc"]=[[i,310.] for i in range(len(f["vertices"]))];f["alpha"]=0.
    fixed=[[i,axis,0.] for i,v in enumerate(f["vertices"]) for axis in range(3) if v[axis]==0.]
    return {"electrothermal":f,"mechanical":{"young":1e9,"poisson":.25,"alpha":1e-5,"reference_k":300.,"dirichlet":fixed}}

def multiphysics_case() -> dict[str,Any]:
    args=multiphysics_fixture();r=multiphysics.solve(**args)
    expected=1e-4*np.array(args["electrothermal"]["vertices"])
    computed=np.array(r["mechanical"]["field"]["displacements_m"])
    err=float(np.max(abs(computed-expected)))
    return {"passed":err<1e-10 and r["mechanical"]["metrics"]["max_von_mises_pa"]<1e-5,
            "displacement_max_error_m":err,"stress_pa":r["mechanical"]["metrics"]["max_von_mises_pa"]}

def workflow_case() -> dict[str,Any]:
    f=timing_fixture();f["synchronous"]=[["a","b"]];f["exceptions"]=[{"launch":"s","endpoint":"t","kind":"multicycle","cycles":3}]
    r=workflow.execute("digital",f,[{"path":["paths",1,"setup_slack"],"expected":1.7,
                       "abs_tolerance":1e-12,"rel_tolerance":0.,"source":"Analytical slow corner multi-cycle slack"}])
    reject=workflow.execute("digital",timing_fixture())
    return {"passed":r["status"]=="REFERENCE_MATCH" and reject["status"]=="REJECTED","selected":r["operation"],
            "comparison":r["comparisons"],"cdc_unqualified":reject["status"]}

@instrument("upgrade097.qualification.run")
def run() -> dict[str,Any]:
    rows={"circuit":circuit_case(),"digital":timing_case(),"pcb":pcb_case(),"em":em_case(),
          "3d":multiphysics_case(),"hpc":field_case(),"workflow":workflow_case()}
    rows["validation"]={"passed":all(x["passed"] for x in rows.values()),"basis":"Analytical timing, physical energy, sparse direct independent reference, thermal strain"}
    return clean({"status":"PASS" if all(x["passed"] for x in rows.values()) else "FAIL","areas":rows,
            "passed_areas":sum(bool(x["passed"]) for x in rows.values()),"industry_qualification":False})
