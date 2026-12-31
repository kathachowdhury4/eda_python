"""Original, bounded DC/charge research models for eighteen device-family gaps.

These are NOT the published standardized compact-model releases, and do not
satisfy the exact version BRD. Explicit RCD-* identities cannot enter the
qualified EDA/EDA4 allocation ledger. Units are SI, voltages reference the
emitter/source, and the positive-current convention is into the device.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
from dataclasses import dataclass
from types import MappingProxyType
from typing import Callable
import math
import logging
from .catalog import hash_value
from .spec import require
from .errors import NumericalError
from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
from .compact_provider import BLOCKED_FAMILIES
from .observability import instrument

LOG=logging.getLogger(__name__)
REVISION="rcd-native-v1"
K_OVER_Q=1.380649e-23/1.602176634e-19
SLOTS=10000

# Input ranges and defaults are independent illustrative research cards, not PDKs.
BJT_SPEC={
    "vbe":(.35,.82,.65),"vce":(.85,5.,1.5),"temperature_k":(250.,400.,300.),
    "is_a":(1e-18,1e-12,1e-15),"beta_f":(10.,300.,100.),"beta_r":(1.,20.,3.),
    "vaf":(20.,200.,80.),"var":(5.,100.,20.),"ikf_a":(.001,1.,.02),
    "ikr_a":(.001,1.,.02),"tau_f_s":(1e-12,1e-7,2e-10),"tau_r_s":(1e-12,1e-7,1e-9),
    "collector_resistance_ohm":(.01,100.,4.),"avalanche_coefficient":(0.,.1,.01),
}
FET_SPEC={
    "vgs":(-3.,8.,1.2),"vds":(0.,10.,.6),"temperature_k":(250.,400.,300.),
    "vth":(-2.,3.,.45),"width_m":(1e-8,1e-2,1e-6),"length_m":(2e-8,1e-4,1e-6),
    "mobility_m2_vs":(.001,.3,.04),"cox_f_m2":(.001,.1,.02),"body_bias_v":(0.,2.,.1),
    "surface_phi_v":(.2,1.,.6),"body_gamma":(0.,1.,.3),"lambda_per_v":(0.,.3,.03),
    "theta_per_v":(0.,2.,.12),"dibl":(0.,.3,.04),"subthreshold_factor":(1.,3.,1.4),
    "vsat_m_s":(1e4,4e5,1e5),"series_resistance_ohm":(0.,1e5,100.),
    "back_gate_v":(-3.,3.,.2),"back_gate_ratio":(.01,1.,.35),
    "fin_height_m":(1e-9,5e-7,40e-9),"fin_thickness_m":(1e-9,1e-7,8e-9),
    "fin_count":(1.,64.,4.),"floating_body_factor":(0.,.3,.04),
    "gate_leakage_a":(0.,1e-5,1e-12),"tau_storage_s":(1e-10,1e-3,1e-7),
    "bipolar_gain":(0.,20.,4.),"rolloff_a":(1e-5,10.,.02),
}

def _softplus(x:float)->float:
    return max(x,0.)+math.log1p(math.exp(-abs(x)))

def _square_channel(over:float,drain:float)->float:
    over=max(over,0.);d=min(drain,over)
    return d*(over-.5*d)

def _root_monotone(f: _EDAAny,lower: _EDAAny,upper: _EDAAny) -> _EDAAny:
    """Bisection with explicit bracket and residual acceptance."""
    fl,fu=f(lower),f(upper)
    require(fl<=0<=fu,"Research root not bracketed")
    if fl==0:return lower
    if fu==0:return upper
    for _ in range(64):
        mid=(lower+upper)*.5;fm=f(mid)
        if fm>0:upper=mid
        else:lower=mid
        if upper-lower<=1e-13*max(1.,abs(mid)):break
    x=(lower+upper)*.5
    if abs(f(x))>1e-9:raise NumericalError("Research root residual")
    return x

def _bjt_common(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt=K_OVER_Q*p["temperature_k"];vbe=p["vbe"];vbc=vbe-p["vce"]
    f=p["is_a"]*math.expm1(vbe/vt);r=p["is_a"]*math.expm1(vbc/vt)
    # Only forward active bias is supported in this demonstrator.
    require(vbc<=0 and f>=0,"Forward-active bipolar bias")
    early=1-vbc/p["vaf"]-vbe/p["var"]
    require(early>0,"Early-effect charge denominator")
    high=max(0.,f/p["ikf_a"]+r/p["ikr_a"])
    qb=(1+math.sqrt(1+4*high))/(2*early)
    transport=(f-r)/qb
    base=f/p["beta_f"]+r/p["beta_r"]
    require(base>=0 and transport>=0,"Forward-active current domain")
    return f,r,qb,transport,base

def _bjt_gp(p: _EDAAny) -> tuple[_EDAAny, ...]:
    f,r,qb,t,b=_bjt_common(p)
    return t-r/p["beta_r"],b,p["tau_f_s"]*f/qb

def _bjt_avalanche(p: _EDAAny) -> tuple[_EDAAny, ...]:
    f,r,qb,t,b=_bjt_common(p)
    # Illustrative bounded collector multiplication and base-current feedback.
    a=p["avalanche_coefficient"]*max(p["vce"]-1.5,0.)**2
    multiplication=a/(1+a)
    avalanche=t*multiplication
    return t+avalanche,b-avalanche,p["tau_f_s"]*t*(1+multiplication)

def _bjt_transit(p: _EDAAny) -> tuple[_EDAAny, ...]:
    f,r,qb,t,b=_bjt_common(p)
    high=t/p["ikf_a"];current=t/(1+high)
    return current,b*(1+high),p["tau_f_s"]*current*(1+high)+p["tau_r_s"]*abs(r)

def _bjt_collector(p: _EDAAny) -> tuple[_EDAAny, ...]:
    f,r,qb,t,b=_bjt_common(p)
    # Self-consistent linear Early-model correction with collector resistance.
    intrinsic=t/(1+p["collector_resistance_ohm"]*t/(p["vaf"]+p["vce"]))
    return intrinsic,b,p["tau_f_s"]*intrinsic+p["tau_r_s"]*abs(r)

def _fet_common(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt=K_OVER_Q*p["temperature_k"]
    mu=p["mobility_m2_vs"]*(300./p["temperature_k"])**1.5
    beta=mu*p["cox_f_m2"]*p["width_m"]/p["length_m"]
    phi=p["surface_phi_v"];vb=p["body_bias_v"];gamma=p["body_gamma"]
    threshold=p["vth"]+gamma*(math.sqrt(phi+vb)-math.sqrt(phi))
    return vt,mu,beta,threshold,phi,vb,gamma

def _qsheet(p: _EDAAny,over: _EDAAny) -> _EDAAny:
    return p["cox_f_m2"]*p["width_m"]*p["length_m"]*max(over,0.)

def _gradual_body(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,_,beta,_,phi,vb,gamma=_fet_common(p)
    g=p["vgs"]-p["vth"]+gamma*math.sqrt(phi);d=p["vds"];a=phi+vb
    def drive(v: _EDAAny) -> _EDAAny:return g-v-gamma*math.sqrt(a+v)
    if drive(0)<=0:return 0.,0.,0.
    stop=d if drive(d)>=0 else _root_monotone(lambda v:-drive(v),0.,d)
    # Analytic gradual-channel integral. Rationalized root difference avoids
    # catastrophic cancellation near small terminal drain voltage.
    r0=math.sqrt(a);r1=math.sqrt(a+stop)
    delta=stop/(r1+r0)
    integral=stop*(g-.5*stop)-(2/3)*gamma*delta*(r1*r1+r1*r0+r0*r0)
    return beta*max(0.,integral)*(1+p["lambda_per_v"]*d),0.,_qsheet(p,drive(0))

def _mobility_threshold(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,_,beta,th,_,_,_=_fet_common(p);ov=p["vgs"]-th;d=p["vds"]
    mobility=1+p["theta_per_v"]*max(ov,0.)
    return beta*_square_channel(ov,d)*(1+p["lambda_per_v"]*d)/mobility,0.,_qsheet(p,ov)

def _smooth_charge(p: _EDAAny,threshold: _EDAAny,beta: _EDAAny,vt: _EDAAny) -> tuple[_EDAAny, ...]:
    scale=2*p["subthreshold_factor"]*vt;d=p["vds"]
    q0=scale*_softplus((p["vgs"]-threshold)/scale)
    q1=scale*_softplus((p["vgs"]-threshold-d)/scale)
    current=.5*beta*(q0-q1)*(q0+q1)*(1+p["lambda_per_v"]*d)
    return current,q0,q1

def _threshold_dibl(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,_=_fet_common(p);th-=p["dibl"]*p["vds"]
    i,q0,q1=_smooth_charge(p,th,beta,vt)
    return i,0.,_qsheet(p,(q0+q1)/2)

def _gate_leak_series(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,_=_fet_common(p);d=p["vds"];th-=p["dibl"]*d
    i,q0,q1=_smooth_charge(p,th,beta,vt)
    gsec=i/d if d>1e-12 else beta*q0
    return i/(1+p["series_resistance_ohm"]*gsec),p["gate_leakage_a"]*math.sinh(p["vgs"]/3),_qsheet(p,(q0+q1)/2)

def _charge_bulk(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,_=_fet_common(p);scale=p["subthreshold_factor"]*vt
    z=p["vgs"]-th;d=p["vds"]
    a=scale*_softplus(z/scale);b=scale*_softplus((z-d)/scale)
    current=beta*(a-b)*(.5*(a+b)+vt)*(1+p["lambda_per_v"]*d)/(1+p["theta_per_v"]*a)
    return current,0.,_qsheet(p,(a+b)/2)

def _common_gate(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,_=_fet_common(p)
    width=p["fin_count"]*(2*p["fin_height_m"]+p["fin_thickness_m"])
    i,q0,q1=_smooth_charge(p,th-p["dibl"]*p["vds"],beta*width/p["width_m"],vt)
    return i,0.,p["cox_f_m2"]*width*p["length_m"]*(q0+q1)/2

def _independent_gate(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,_,beta,th,_,_,_=_fet_common(p);r=p["back_gate_ratio"]
    over=(p["vgs"]+r*p["back_gate_v"])/(1+r)-th
    i=beta*(1+r)*_square_channel(over,p["vds"])*(1+p["lambda_per_v"]*p["vds"])
    return i,0.,_qsheet(p,over)*(1+r)

def _floating_body(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,_=_fet_common(p)
    # Finite positive body feedback; not an SOI floating-body circuit solution.
    body=p["floating_body_factor"]*p["vds"]/(1+p["vds"])
    i,a,b=_smooth_charge(p,th-body,beta,vt)
    return i,0.,_qsheet(p,(a+b)/2)

def _surface(z: _EDAAny,gamma: _EDAAny) -> _EDAAny:
    if z<=0:return 0.
    # Let x=sqrt(psi), solve x^2+gamma*x=z without subtractive cancellation.
    x=2*z/(gamma+math.sqrt(gamma*gamma+4*z))
    return x*x

def _surface_charge(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,gamma=_fet_common(p);z=p["vgs"]-th;d=p["vds"]
    a=_surface(z,gamma);b=_surface(z-d,gamma)
    return beta*(a-b)*(.5*(a+b)+vt),0.,_qsheet(p,(a+b)/2)

def _surface_mobility(p: _EDAAny) -> tuple[_EDAAny, ...]:
    vt,_,beta,th,_,_,gamma=_fet_common(p);d=p["vds"];z=p["vgs"]-th+p["dibl"]*d
    a=_surface(z,gamma);b=_surface(z-d,gamma)
    i=beta*(a-b)*(.5*(a+b)+vt)/(1+p["theta_per_v"]*.5*(a+b))
    return i,0.,_qsheet(p,(a+b)/2)

def _jfet(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,_,beta,_,_,_,_=_fet_common(p)
    # Reverse-biased junction gate, negative pinch-off voltage.
    require(p["vgs"]<=0 and p["vth"]<0,"JFET reverse gate and negative pinch-off")
    ov=max(p["vgs"]-p["vth"],0.);d=p["vds"]
    i=beta*_square_channel(ov,d)*(1+p["lambda_per_v"]*d)/(1+p["theta_per_v"]*d)
    return i,0.,_qsheet(p,ov)

def _vertical_drift(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,_,beta,th,_,_,_=_fet_common(p);d=p["vds"];ov=p["vgs"]-th
    i=beta*_square_channel(ov,d)*(1+p["lambda_per_v"]*d)
    sec=i/d if d>1e-12 else beta*max(ov,0.)
    return i/(1+p["series_resistance_ohm"]*sec),0.,_qsheet(p,ov)

def _heterojunction(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,mu,_,th,_,_,_=_fet_common(p);d=p["vds"]
    # 2DEG charge-sheet transport with velocity saturation and drain depletion.
    over=max(p["vgs"]-th+p["dibl"]*d-.5*d,0.)
    field=d/p["length_m"];v0=mu*field
    velocity=v0/(1+v0/p["vsat_m_s"])
    return p["width_m"]*p["cox_f_m2"]*over*velocity,0.,_qsheet(p,over)

def _igbt(p: _EDAAny) -> tuple[_EDAAny, ...]:
    _,_,beta,th,_,_,_=_fet_common(p);ov=p["vgs"]-th
    channel=beta*_square_channel(ov,p["vds"])
    injected=p["bipolar_gain"]*channel/(1+channel/p["rolloff_a"])
    return channel+injected,0.,_qsheet(p,ov)+p["tau_storage_s"]*injected

@dataclass(frozen=True)
class ResearchModel:
    family_id:str
    name:str
    scope:str
    parameters_schema:object
    kernel:Callable
    axes:tuple[str,str]
    def card(self: ResearchModel) -> dict[_EDAAny, _EDAAny]:return {key:spec[2] for key,spec in self.parameters_schema.items()}
    def params(self: ResearchModel,overrides: _EDAAny=None) -> _EDAAny:
        p=self.card()
        if overrides is not None:
            require(isinstance(overrides,dict) and set(overrides)<=set(p),"Unknown research card parameter")
            p.update(overrides)
        for key,(lo,hi,_) in self.parameters_schema.items():
            val=p[key]
            require(type(val) in (int,float) and math.isfinite(val) and lo<=val<=hi,
                    "Research parameter outside scope: "+key)
            p[key]=float(val)
        if "fin_count" in p:require(p["fin_count"].is_integer(),"Integer fin count required")
        if "vbe" in p:require(p["vce"]>=p["vbe"],"Forward-active bipolar scope")
        return p

# Individual scopes remain deliberately separate from registered exact names.
BJT_COMMON_KEYS=("vbe","vce","temperature_k","is_a","beta_f","beta_r","vaf","var","ikf_a","ikr_a","tau_f_s","tau_r_s")
FET_COMMON_KEYS=("vgs","vds","temperature_k","vth","width_m","length_m","mobility_m2_vs","cox_f_m2","body_bias_v","surface_phi_v","body_gamma","lambda_per_v","theta_per_v","dibl","subthreshold_factor")
def _bjt(fid: _EDAAny,name: _EDAAny,scope: _EDAAny,kernel: _EDAAny,extras: tuple[_EDAAny, ...]=()) -> _EDAAny:
    schema={k:BJT_SPEC[k] for k in (*BJT_COMMON_KEYS,*extras)}
    return ResearchModel(fid,name,scope,MappingProxyType(schema),kernel,("base-emitter voltage","collector-emitter voltage"))
def _fet(fid: _EDAAny,name: _EDAAny,scope: _EDAAny,kernel: _EDAAny,extras: tuple[_EDAAny, ...]=(),overrides: _EDAAny=None) -> _EDAAny:
    schema={k:FET_SPEC[k] for k in (*FET_COMMON_KEYS,*extras)}
    if overrides:schema.update(overrides)
    return ResearchModel(fid,name,scope,MappingProxyType(schema),kernel,("gate-source voltage","drain-source voltage"))

MODELS={
"D03-F04":_bjt("D03-F04","Charge-control bipolar","Integral base-charge, Early effect and high injection; forward active DC only",_bjt_gp),
"D03-F05":_bjt("D03-F05","Bipolar avalanche research","Bounded collector avalanche and base feedback, not VBIC release",_bjt_avalanche,("avalanche_coefficient",)),
"D03-F06":_bjt("D03-F06","High-current transit bipolar","Charge storage and high-current transport rolloff, not HICUM release",_bjt_transit),
"D03-F07":_bjt("D03-F07","Collector-resistance bipolar","Linear self-consistent Early correction and storage, not Mextram release",_bjt_collector,("collector_resistance_ohm",)),
"D03-F09":_fet("D03-F09","Gradual-channel body integration","Analytic channel charge integral and pinch-off, not MOS2 release",_gradual_body),
"D03-F10":_fet("D03-F10","Mobility-degraded MOS","Threshold and field mobility correction, not MOS3 release",_mobility_threshold),
"D03-F11":_fet("D03-F11","Smoothed threshold MOS","Subthreshold crossover and DIBL, not BSIM3 release",_threshold_dibl),
"D03-F12":_fet("D03-F12","Leakage and series MOS","Smoothed channel, gate leakage, secant resistance, not BSIM4 release",_gate_leak_series,("gate_leakage_a","series_resistance_ohm")),
"D03-F13":_fet("D03-F13","Bulk charge-sheet MOS","Drift-diffusion reduced charge control, not BSIM-BULK release",_charge_bulk),
"D03-F14":_fet("D03-F14","Common-gate fin MOS","Fin perimeter effective width, not BSIM-CMG release",_common_gate,("fin_height_m","fin_thickness_m","fin_count")),
"D03-F15":_fet("D03-F15","Independent-gate MOS","Front/back capacitive gate weighting, not BSIM-IMG release",_independent_gate,("back_gate_v","back_gate_ratio")),
"D03-F16":_fet("D03-F16","SOI body-feedback MOS","Bounded body-feedback voltage, not BSIM-SOI release",_floating_body,("floating_body_factor",)),
"D03-F18":_fet("D03-F18","Surface-potential charge MOS","Reduced surface charge potential equation, not PSP release",_surface_charge),
"D03-F19":_fet("D03-F19","Surface-potential mobility MOS","Surface potential plus field mobility/DIBL, not HiSIM release",_surface_mobility),
"D03-F21":_fet("D03-F21","Junction-gate FET","Reverse gate pinch-off and conductance modulation, not Parker-Skellern release",_jfet,overrides={"vgs":(-3.,0.,-.6),"vth":(-5.,-.1,-2.)}),
"D03-F22":_fet("D03-F22","Vertical drift MOS","Channel plus drift series resistance; no body-diode reverse operation",_vertical_drift,("series_resistance_ohm",),{"vgs":(0.,8.,3.),"vth":(.1,3.,1.)}),
"D03-F23":_fet("D03-F23","2DEG heterojunction FET","Charge sheet and velocity saturation, not a material-calibrated HEMT standard",_heterojunction,("vsat_m_s",),overrides={"vth":(-2.,1.,-.3)}),
"D03-F24":_fet("D03-F24","Insulated-gate bipolar research","MOS injection and bipolar current/charge storage, no switching transients",_igbt,("bipolar_gain","rolloff_a","tau_storage_s"),{"vgs":(.5,8.,3.),"vth":(.2,3.,1.)}),
}
assert set(MODELS)==BLOCKED_FAMILIES

def configuration(family_id: _EDAAny,slot: int) -> dict[str, _EDAAny]:
    require(family_id in MODELS and type(slot)is int and 1<=slot<=SLOTS,"Research family/slot")
    model=MODELS[family_id];i,j=divmod(slot-1,100)
    if "vbe" in model.parameters_schema:over={"vbe":.46+.0028*i,"vce":.9+.025*j}
    elif family_id=="D03-F21":over={"vgs":-1.7+.015*i,"vds":.02+.018*j}
    elif family_id in ("D03-F22","D03-F24"):over={"vgs":1.5+.025*i,"vds":.02+.025*j}
    else:over={"vgs":.85+.012*i,"vds":.025+.012*j}
    p=model.params(over)
    from .family_grid import metadata
    linked=metadata(family_id,slot)
    return {"id":f"RCD-{family_id}-{slot:05d}","linked_allocation_id":linked["id"],
            "family_id":family_id,"slot":slot,"design_id":linked["design_id"],"brd_ids":linked["brd_ids"],
            "strategy_revision":REVISION,"parameters":p,"input_hash":hash_value(p),"axes":model.axes,
            "model":model.name,"scope":model.scope,"status":"research_alternative_exact_model_still_blocked",
            "qualification":"not_exact_release_not_foundry_qualified"}

@instrument("compact_research_solve")
def solve(family_id: _EDAAny,slot: _EDAAny,custom_parameters: _EDAAny=None) -> dict[str, _EDAAny]:
    cfg=configuration(family_id,slot);m=MODELS[family_id]
    p=m.params(custom_parameters) if custom_parameters is not None else cfg["parameters"]
    out,control,charge=m.kernel(p)
    vv=p.get("vce",p.get("vds"));vg=p.get("vbe",p.get("vgs"))
    power=vv*out+vg*control
    require(all(math.isfinite(v) for v in (out,control,charge,power)),"Finite compact output required")
    require(out>=0 and charge>=0 and power>=-1e-12,"Passive forward conduction scope")
    metrics={"output_current_a":out,"control_current_a":control,"return_current_a":-(out+control),
             "stored_charge_c":charge,"power_w":power}
    LOG.debug("Research compact device %s %s",family_id,cfg["id"])
    return {"configuration":cfg,"actual_input_hash":hash_value(p),"metrics":metrics,
            "terminal_charge_c":{"control":charge,"output":-.5*charge,"return":-.5*charge},
            "qualification":cfg["qualification"],"execution_kind":"custom_research" if custom_parameters is not None else "curated_research"}

@instrument("compact_research_validate")
def validate(family_id: _EDAAny,slot: _EDAAny) -> dict[str, _EDAAny]:
    from .compact_research_reference import oracle
    run=solve(family_id,slot);cfg=run["configuration"];expected=oracle(family_id,cfg["parameters"])
    checks={}
    for key,v in expected.items():
        a=run["metrics"][key]
        checks[key]=grade_check(a,v,math.isclose(a,v,rel_tol=2e-8,abs_tol=1e-19))
    currents=run["metrics"];charges=run["terminal_charge_c"]
    checks["current_conservation"]=grade_check(math.fsum((currents["output_current_a"],currents["control_current_a"],currents["return_current_a"])),0.,
        abs(math.fsum((currents["output_current_a"],currents["control_current_a"],currents["return_current_a"])))<=1e-12)
    checks["charge_conservation"]=grade_check(math.fsum(charges.values()),0.,abs(math.fsum(charges.values()))<=1e-22)
    return {"id":cfg["id"],"linked_allocation_id":cfg["linked_allocation_id"],"family_id":family_id,
            "input_hash":cfg["input_hash"],"output_hash":hash_value({"metrics":currents,"terminal_charge_c":charges}),
            "checks":checks,"grade":grade_checks(checks),"passed":all(v["passed"] for v in checks.values()),
            "minimum_grade_required":MIN_REFERENCE_GRADE,"qualification":cfg["qualification"],
            "reference_kind":"independent_high_precision_reduced_equation_reference_not_external_deck"}

def inventory() -> dict[str, _EDAAny]:
    return {"research_families":len(MODELS),"research_cases":len(MODELS)*SLOTS,
            "exact_model_gap_families":len(BLOCKED_FAMILIES),"exact_release_slots_accepted":0,
            "scope":"Research alternatives only, not extra or accepted EDA allocations.",
            "models":[{"family_id":m.family_id,"name":m.name,"scope":m.scope,
                       "parameter_template":m.card(),"configuration_count":SLOTS} for m in MODELS.values()]}

@_eda_instrument("compact_research.main")
def main(argv: _EDAAny=None) -> int:
    import argparse,json
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=("inventory","configuration","solve","validate"))
    p.add_argument("--family");p.add_argument("--slot",type=int)
    a=p.parse_args(argv)
    if a.operation=="inventory":o=inventory()
    else:
        require(a.family is not None and a.slot is not None,"Family and slot required")
        o={"configuration":configuration,"solve":solve,"validate":validate}[a.operation](a.family,a.slot)
    print(json.dumps(o,indent=2,allow_nan=False))
    return int(a.operation=="validate" and not o["passed"])

if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
