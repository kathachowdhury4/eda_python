"""Profile-specific research benchmarks for checkpoint 010.

Each reference reuses the already independently stated analytic oracle, or an
explicit structured construction. Near-nominal fixtures are synthetic reference
points, not process corners. Geometry scaling, boundary changes, numerical
controls and coupled interfaces have separately named parameter rules.
No profile is silently populated if its parameter semantics are inapplicable.
"""
from typing import Any as _EDAAny
from copy import deepcopy
import math

# Explicit geometric quantities with dimensional exponents. In a geometry
# change, dimensions scale linearly and physical areas scale quadratically.
GEOMETRY={
 "D01-F01":{"length":1}, "D01-F08":{"length":1}, "D01-F09":{"spacing":1}, "D01-F25":{"length":1},
 "D02-F04":{"sigma":1}, "D02-F13":{"volume1":3,"volume2":3},
 "D02-F14":{"width":1,"thickness":1}, "D02-F23":{"initial":1},
 "D13-F01":{"length":1,"width":1},"D13-F02":{"length":1,"radius":1},
 "D13-F03":{"area":2,"gap":1},"D13-F04":{"area":2,"perimeter":1,"gap":1},
 "D13-F06":{"length":1,"radius":1},"D14-F04":{"radius":1},
 "D14-F05":{"area":2,"length":1},"D14-F06":{"a":1,"b":1},
 "D14-F07":{"a":1,"b":1,"d":1},"D14-F08":{"thickness":1},
 "D14-F11":{"distance":1},"D14-F13":{"width":1,"depth":1,"height":1},
 "D14-F19":{"length":1},"D15-F01":{"width":1,"depth":1},
 "D15-F03":{"width":1,"depth":1},"D15-F05":{"area":2},
 "D15-F06":{"area":2},"D15-F07":{"area":2},"D15-F08":{"area":2,"thickness":1},
 "D15-F10":{"length":1,"radius":1},"D15-F12":{"area":2,"thickness":1},
 "D15-F18":{"length":1},"D17-F02":{"area":2},"D17-F13":{"area":2},
 "D17-F14":{"area":2},"D17-F15":{"area":2},"D17-F16":{"width":1,"length":1},
 "D18-F03":{"width":1,"depth":1},"D18-F05":{"width":1,"depth":1,"height":1},
 "D18-F06":{"radius":1,"height":1},"D18-F07":{"width":1,"depth":1},
 "D18-F08":{"width":1,"depth":1},"D18-F13":{"radius":1,"thickness":1},
 "D18-F15":{"drill":1,"plating":1,"length":1},"D18-F20":{"width":1,"thickness":1,"length":1},
 "D18-F21":{"radius":1,"length":1},"D18-F22":{"radius":1},"D18-F25":{"pitch":1,"diameter":1},
}
# Boundary/operating inputs, not arbitrary parameter names. An explicit
# alternate boundary replaces the nominal operating point for the fixture.
BOUNDARY={
 "D01-F01":{"v0":(.01,.19)}, "D01-F03":{"left":(.8,1.2)}, "D01-F04":{"lattice":(.95,1.05)},
 "D01-F05":{"velocity":(.8,1.2)}, "D01-F08":{"mass_ratio":(.8,1.2)},
 "D01-F10":{"right_gamma":(.8,1.2)}, "D01-F11":{"p":(.8,1.2)},
 "D01-F12":{"n":(.8,1.2)}, "D01-F13":{"p":(.8,1.2)}, "D01-F14":{"alpha":(.8,.99)},
 "D01-F15":{"particle_flux":(.8,1.2)}, "D01-F16":{"field":(.8,1.2)}, 
 "D01-F19":{"nref":(.8,1.2)}, "D01-F20":{"acoustic":(.8,1.2)},
 "D01-F21":{"mu":(.8,1.2)}, "D01-F22":{"degeneracy":(.8,1.2)},
 "D01-F23":{"doping":(.8,1.2)}, "D01-F24":{"damage_rate":(.8,1.2)},
 "D01-F25":{"initial":(.8,1.2)}, 
 "D02-F01":{"t":(.8,1.2)}, "D02-F04":{"sigma":(.8,1.2)}, "D02-F06":{"mass_target":(.8,1.2)},
 "D02-F08":{"b":(.8,1.2)}, "D02-F09":{"b":(.8,1.2)}, 
 "D02-F11":{"total":(.8,1.2)}, "D02-F12":{"initial":(.8,1.2)}, "D02-F13":{"partition":(.8,1.2)},
 "D02-F15":{"rate":(.8,1.2)}, "D02-F16":{"normal_rate":(.8,1.2)},
 "D02-F17":{"bulk_concentration":(.8,1.2)}, "D02-F18":{"cycles":(2,21)},
 "D02-F19":{"initial":(.8,1.2)}, "D02-F20":{"time":(.8,1.2)},
 "D02-F21":{"chemical_rate":(.8,1.2)}, "D02-F22":{"time":(.8,1.2)},
 "D02-F23":{"pressure":(.8,1.2)}, "D02-F24":{"time":(.8,1.2)}, 
 "D02-F25":{"upper":(.92,1.08)},
 "D03-F01":{"v":(.8,1.2)}, "D03-F03":{"temperature":(.95,1.05)},
 "D03-F08":{"vgs":(.95,1.15)}, "D03-F20":{"vgs":(.8,1.2)},
 "D03-F25":{"vp":(.8,1.2)},
 "D04-F06":{"r":(.8,1.2)}, "D04-F07":{"c":(.8,1.2)}, "D04-F08":{"c":(.8,1.2)},
 "D04-F09":{"duration":(.8,1.2)}, "D04-F12":{"v":(.8,1.2)},
 "D04-F13":{"low":(.02,.23)}, "D04-F14":{"omega":(.8,1.2)},
 "D04-F15":{"capacitance":(.8,1.2)}, "D04-F17":{"resistance":(.8,1.2)},
 "D04-F18":{"temperature":(.95,1.05)}, "D04-F19":{"linear":(.8,1.2)},
 "D06-F14":{"intensity":(.8,1.2)}, "D07-F19":{"delay":(.8,1.2)},
 "D10-F18":{"span":(.8,1.2)}, 
 "D11-F02":{"setup":(.8,1.2)}, "D11-F03":{"hold":(.8,1.2)}, "D11-F04":{"recovery":(.8,1.2)},
 "D11-F05":{"deterministic":(.8,1.2)}, "D11-F06":{"parent_period":(.8,1.2)},
 "D11-F07":{"rc_slew":(.8,1.2)}, "D11-F11":{"voltage_change":(.8,1.2)},
 "D11-F14":{"delay":(.8,1.2)},
 "D12-F01":{"c":(.8,1.2)}, "D12-F02":{"peak_current":(.8,1.2)}, 
 "D12-F03":{"vdd":(.8,1.2)}, "D12-F04":{"field":(.8,1.2)},
 "D12-F06":{"c":(.8,1.2)}, "D12-F08":{"voltage":(.8,1.2)}, "D12-F09":{"rate":(.8,1.2)},
 "D12-F11":{"c":(.8,1.2)}, "D12-F12":{"active_fraction":(.85,1.05)}, "D12-F13":{"sleep_w":(.8,1.2)},
 "D12-F17":{"max_droop":(.8,1.2)}, 
 "D13-F01":{"sheet":(.8,1.2)}, "D13-F02":{"rho":(.8,1.2)}, "D13-F03":{"er":(.8,1.2)},
 "D13-F04":{"edge_per_m":(.8,1.2)}, "D13-F05":{"v2":(.8,1.2)},
 "D13-F07":{"c":(.8,1.2)}, "D13-F08":{"f":(.8,1.2)}, "D13-F09":{"f":(.8,1.2)},
 "D13-F10":{"omega":(.8,1.2)}, "D13-F11":{"aggressor_step":(.8,1.2)},
 "D13-F13":{"z0":(.8,1.2)}, "D13-F14":{"high":(.85,1.15)},
 "D14-F03":{"separation":(.8,1.2)}, "D14-F05":{"epsilon":(.8,1.2)},
 "D14-F06":{"er":(.8,1.2)}, "D14-F07":{"er":(.8,1.2)},
 "D14-F08":{"thickness":(.8,1.2)}, "D14-F11":{"epsilon":(.8,1.2)},
 "D14-F13":{"height":(.8,1.2)}, "D14-F14":{"conductivity":(.8,1.2)},
 "D14-F15":{"f":(.8,1.2)}, "D14-F16":{"omega":(.8,1.2)}, "D14-F17":{"strength":(.8,1.2)},
 "D14-F19":{"kappa":(.8,1.2)},
 "D15-F01":{"hot":(.95,1.05)}, "D15-F03":{"hot":(.95,1.05)},
 "D15-F04":{"ambient":(.95,1.05)}, "D15-F05":{"h":(.8,1.2)}, "D15-F06":{"surface":(.95,1.05)},
 "D15-F07":{"emissivity":(.8,.99)}, "D15-F08":{"wall_temperature":(.95,1.05)},
 "D15-F10":{"flow":(.8,1.2)}, "D15-F11":{"nu":(.8,1.2)}, "D15-F12":{"k":(.8,1.2)},
 "D15-F13":{"ambient":(.95,1.05)}, "D15-F14":{"young":(.8,1.2)}, "D15-F16":{"strain":(.8,1.2)},
 "D15-F17":{"stress":(.8,1.2)}, "D15-F18":{"length":(.8,1.2)}, "D15-F19":{"ambient":(.95,1.05)},
 "D17-F01":{"jref":(.8,1.2)}, "D17-F02":{"area":(.8,1.2)}, "D17-F03":{"coefficient":(.8,1.2)},
 "D17-F04":{"field_ratio":(.8,1.2)}, "D17-F05":{"eta":(.8,1.2)}, "D17-F06":{"scale":(.8,1.2)},
 "D17-F07":{"median":(.8,1.2)}, "D17-F08":{"ea":(.8,1.2)}, "D17-F09":{"ductility":(.8,1.2)},
 "D17-F10":{"crack_length":(.8,1.2)}, "D17-F13":{"area":(.8,1.2)}, "D17-F14":{"area":(.8,1.2)},
 "D17-F15":{"alpha":(.8,1.2)}, "D17-F16":{"a":(.8,1.2)}, "D17-F20":{"upper":(.9,1.1)},
 "D18-F03":{"depth":(.8,1.2)}, "D18-F05":{"depth":(.8,1.2)},
 "D18-F06":{"radius":(.8,1.2)}, "D18-F07":{"depth":(.8,1.2)}, "D18-F08":{"depth":(.8,1.2)},
 "D18-F13":{"radius":(.8,1.2)}, "D18-F15":{"plating":(.8,1.2)}, 
 "D18-F20":{"width":(.8,1.2)}, "D18-F21":{"radius":(.8,1.2)},
 "D18-F22":{"rows":(3,22)}, "D18-F23":{"sigma":(.8,1.2)},
 "D18-F25":{"diameter":(.8,.99)},
}
# Genuine correlated subsystem/physical interface changes. These are
# multiparameter synthetic integration fixtures, not coupled field qualification.
COUPLED={
 "D01-F01":{"rho":1,"epsilon":.5}, "D01-F03":{"velocity":1,"left":.5},
 "D01-F10":{"left_gamma":1,"right_gamma":.5}, "D01-F11":{"n":1,"p":.5},
 "D01-F12":{"n":1,"p":.5}, "D01-F13":{"n":1,"p":.5},
 "D01-F14":{"flux":1,"alpha":.25}, "D01-F19":{"n":1,"nref":.5},
 "D01-F21":{"field":1,"mu":.5}, "D01-F24":{"dose":1,"damage_rate":.5},
 "D02-F01":{"d":1,"t":.5}, "D02-F13":{"total_atoms":1,"volume1":.5},
 "D02-F17":{"k_surface":1,"k_mass":.5}, "D02-F21":{"ion_flux":1,"chemical_rate":.5},
 "D03-F01":{"isat":1,"temperature":.25}, "D03-F25":{"g":1,"c":.5},
 "D04-F06":{"r":1,"c":.5},"D04-F07":{"r":1,"c":.5},"D04-F09":{"r":1,"c":.5},
 "D04-F12":{"r":1,"c":.5},"D04-F13":{"resistance":1,"capacitance":.5},
 "D04-F14":{"resistance":1,"capacitance":.5},"D04-F17":{"temperature":1,"resistance":.5},
 "D04-F18":{"resistance":1,"capacitance":.5},
 "D06-F14":{"bandwidth":1,"intensity":.5},
 "D07-F19":{"area":1,"wirelength":.5},
 "D11-F02":{"arrival":1,"setup":.5},"D11-F03":{"arrival":1,"hold":.5},
 "D11-F07":{"input_slew":1,"rc_slew":.5},
 "D12-F01":{"c":1,"v":.5},"D12-F02":{"duration":1,"peak_current":.5},
 "D12-F06":{"c":1,"v":.5},"D12-F08":{"capacitance":1,"voltage":.5},
 "D12-F11":{"c":1,"v":.5},"D12-F12":{"capacitance":1,"overhead_cap":.5},
 "D12-F13":{"active_w":1,"sleep_w":.5},"D12-F17":{"current":1,"duration":.5},
 "D13-F03":{"er":1,"gap":.5},"D13-F05":{"v1":1,"v2":.5},
 "D13-F07":{"l":1,"c":.5},"D13-F08":{"r":1,"l":.5},
 "D13-F11":{"c_mutual":1,"c_ground":.5},"D13-F13":{"z0":1,"load":.5},
 "D14-F05":{"epsilon":1,"area":.5},"D14-F14":{"frequency":1,"conductivity":.5},
 "D14-F19":{"length":1,"kappa":.5},
 "D15-F01":{"width":1,"depth":.5},"D15-F03":{"width":1,"depth":.5},
 "D15-F04":{"power":1,"r":.5},"D15-F05":{"h":1,"area":.5},
 "D15-F06":{"h":1,"area":.5},"D15-F07":{"area":1,"surface":.25},
 "D15-F08":{"h":1,"k":.5},"D15-F10":{"flow":1,"viscosity":.5},
 "D15-F12":{"contact_r_area":1,"k":.5},"D15-F13":{"power":1,"theta":.5},
 "D15-F14":{"young":1,"delta_t":.5},"D15-F16":{"young":1,"viscosity":.5},
 "D15-F17":{"stress":1,"time":.5},"D15-F18":{"curvature":1,"length":.5},
 "D15-F19":{"i":1,"theta":.5},
 "D17-F01":{"j":1,"jref":.5},"D17-F02":{"current":1,"area":.5},
 "D17-F04":{"field_ratio":1,"time":.5},"D17-F08":{"t":1,"ea":.5},
 "D17-F09":{"strain_amplitude":1,"ductility":.5},"D17-F13":{"density":1,"area":.5},
 "D17-F14":{"density":1,"area":.5},"D17-F15":{"density":1,"area":.5},
 "D17-F16":{"width":1,"length":.5},
 "D18-F03":{"width":1,"depth":.5},"D18-F05":{"width":1,"depth":.5},
 "D18-F06":{"radius":1,"height":.5},"D18-F07":{"width":1,"depth":.5},
 "D18-F08":{"width":1,"depth":.5},"D18-F13":{"thickness":1,"radius":.5},
 "D18-F15":{"drill":1,"plating":.5},"D18-F20":{"length":1,"width":.5},
 "D18-F21":{"length":1,"radius":.5},"D18-F25":{"pitch":1,"diameter":.5},
}

def with_oracle(fid: '_EDAAny',CASES: '_EDAAny',mutate: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    _,metric,oracle,rtol,atol=CASES[fid]
    def factory(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        overrides=mutate(m,s);params=m.parameters(overrides)
        if fid=="D01-F03" and ("left" in overrides or "right" in overrides):
            # Exact continuous homogeneous advection-diffusion steady flux,
            # matching the Scharfetter-Gummel exponential fitting discretization.
            v=params["velocity"];pe=v*params["length"]/params["diffusivity"]
            current=1.602176634e-19*v*(params["left"]-params["right"]*math.exp(-pe))/(-math.expm1(-pe))
            return overrides,{metric:current}
        return overrides,{metric:float(oracle(params))}
    return factory,rtol,atol

def register(case: '_EDAAny',CASES: '_EDAAny',STRUCTURED: '_EDAAny',MODELS: '_EDAAny') -> None:
    # Dense local reference fixtures bracket the nominal input while retaining
    # an explicit analytic oracle and 19 nonidentical baseline conditions.
    for fid,(key,metric,oracle,rtol,atol) in CASES.items():
        def nominal(m: '_EDAAny',s: '_EDAAny',key: '_EDAAny'=key) -> 'dict[_EDAAny, _EDAAny]':
            return {key:m.defaults[key]*(.97517+.00261*(s-2))}
        fn,rt,at=with_oracle(fid,CASES,nominal);case(fid,"P01",fn,rt,at)
    # Extend the structured standard fixture catalogue by disjoint problem sizes.
    # Restrict to existing independently constructed recipes; any failed or
    # duplicate extrapolation is rejected at preparation, not treated as a pass.
    basis={}
    for (fid,pid),value in STRUCTURED.items():
        if fid not in CASES and pid in ("P05","P08") and fid not in basis:basis[fid]=value
    # Cases with bounded input domains are supplied distinct standard fixtures
    # instead of extrapolating their previous problem-size recipes.
    custom_nominal={
      "D04-F23":lambda m,s:({"sample":[s/23,1.02+s/23]},{"first":2*s/23}),
      "D05-F10":lambda m,s:({"op":"OR","values":["0"]*(s+2)+["1","Z"]},{"output":"1"}),
      "D05-F15":lambda m,s:({"width":8,"inputs":[s+3,9,11],"enables":[True]*3,"resets":[False]*3},{"final":s+23}),
      "D06-F02":lambda m,s:({"arrival":.07+.18*s},{"mean_system_time_s":1/(5-.07-.18*s),"utilization":(.07+.18*s)/5}),
      "D07-F09":lambda m,s:({"area":[.1+s/200,2.],"budget":4.},{"area":4*(.1+s/200),"delay":4.}),
      "D09-F16":lambda m,s:({"vertices":2*(s+3),"nets":[[2*j,2*j+1] for j in range(s+3)],"partition":[(j//2)%2 for j in range(2*(s+3))],"imbalance":2,"passes":4},{"cut":0.}),
      "D11-F08":lambda m,s:({"query":[1.2+.04*s,2.1+.03*s]},{"delay":1+2*(.2+.04*s)+(.1+.03*s)}),
      "D11-F09":lambda m,s:({"threshold":.021+.01*s,"capacitance":2.5},{"crossing_s":2.5*(.021+.01*s)}),
      "D12-F07":lambda m,s:({"probabilities":{"a":(s+1)/42,"b":.6,"c":.4}},{"first_output_probability":.4+.36*(s+1)/42}),
      "D12-F19":lambda m,s:({"crossing_penalty":.0063*s},{"cost":2+.0063*s}),
      "D13-F12":lambda m,s:({"transmissions":[(s+1)/42,.65]},{"s21":.65*(s+1)/42}),
      "D17-F19":lambda m,s:({"query":-.9+s*.03},{"prediction":(-.9+s*.03)**2}),
      "D18-F04":lambda m,s:({"offset":[.000017*(s+.25),0.,0.]},{"volume_m3":(.002+.000017*(s+.25))*.002*.002}),
      "D18-F12":lambda m,s:({"query":[.7,.7,.7,1.2+.01*s,1.2+.01*s,1.2+.01*s]},{"matches":1}),
    }
    for fid,(fn,rtol,atol) in basis.items():
        if fid in custom_nominal:case(fid,"P01",custom_nominal[fid],rtol,atol)
        elif fid=="D04-F04":
            def tightened(m: '_EDAAny',s: '_EDAAny',fn: '_EDAAny'=fn) -> 'tuple[_EDAAny, ...]':
                params,expected=fn(m,s+40);params["tol"]=m.defaults["tol"]*.01
                return params,expected
            case(fid,"P01",tightened,rtol,atol)
        else:case(fid,"P01",lambda m,s,fn=fn:fn(m,s+40),rtol,atol)
    # Explicit family-specific physical scales and alternate operating constraints.
    for fid,rules in GEOMETRY.items():
        if fid not in CASES or not all(k in MODELS[fid].defaults for k in rules):continue
        if len(rules)==1 and next(iter(rules))==CASES[fid][0]:continue
        def scale(m: '_EDAAny',s: '_EDAAny',rules: '_EDAAny'=rules) -> 'dict[_EDAAny, _EDAAny]':
            q=.71+.021*s
            return {k:m.defaults[k]*q**power for k,power in rules.items()}
        fn,rt,at=with_oracle(fid,CASES,scale);case(fid,"P05",fn,rt,at)
    for fid,rules in BOUNDARY.items():
        if fid not in CASES or not all(k in MODELS[fid].defaults for k in rules):continue
        if len(rules)==1 and next(iter(rules))==CASES[fid][0]:continue
        def bound(m: '_EDAAny',s: '_EDAAny',rules: '_EDAAny'=rules) -> 'dict[_EDAAny, _EDAAny]':
            out={}
            for k,(lo,hi) in rules.items():
                v=m.defaults[k];factor=lo+(hi-lo)*(s-.323)/20
                if type(v) is int:out[k]=int(lo)+s-1 if lo>=2 else round(v*factor)
                elif not v:out[k]=factor
                else:out[k]=v*factor
            return out
        fn,rt,at=with_oracle(fid,CASES,bound);case(fid,"P08",fn,rt,at)
    for fid,rules in COUPLED.items():
        if fid not in CASES or not all(k in MODELS[fid].defaults and MODELS[fid].defaults[k] !=0 for k in rules):continue
        def coupled(m: '_EDAAny',s: '_EDAAny',rules: '_EDAAny'=rules) -> 'dict[_EDAAny, _EDAAny]':
            q=.83+s*.023
            return {k:m.defaults[k]*q**power for k,power in rules.items()}
        fn,rt,at=with_oracle(fid,CASES,coupled);case(fid,"P09",fn,rt,at)
    # Discrete numerical controls: manufactured or exact discrete solution.
    def control(fid: '_EDAAny',params: '_EDAAny',rtol: '_EDAAny'=None) -> None:
        if fid not in CASES:return
        fn,rt,at=with_oracle(fid,CASES,params)
        case(fid,"P06",fn,rt if rtol is None else rtol,at)
    control("D04-F06",lambda m,s:{"steps":s+2,"dt":m.defaults["dt"]*(1+s/100)})
    control("D04-F07",lambda m,s:{"steps":s+2,"dt":m.defaults["dt"]*(1+s/100)})
    control("D01-F02",lambda m,s:{"steps":s+2,"dt":m.defaults["dt"]*(1+s/100)})
    control("D02-F02",lambda m,s:{"steps":s+2,"dt":m.defaults["dt"]*(1+s/100)})
    control("D02-F03",lambda m,s:{"steps":s+2,"dt":m.defaults["dt"]*(1+s/100)})
    control("D01-F06",lambda m,s:{"steps":s+2,"dt":m.defaults["dt"]*(1+s/100)})
    # Exact 3D slab solution under changes in valid mesh resolution, small
    # structured grids only; actual large-mesh qualification is separate.
    for f in ("D15-F01","D15-F03"):
        if all(k in MODELS[f].defaults for k in ("nx","ny","nz_per_layer")):
            control(f,lambda m,s:{"nx":3+s%5,"ny":3+(s-1)//5,"nz_per_layer":3})
    # Remaining conditional formulae serve only as scoped verification benchmarks.
