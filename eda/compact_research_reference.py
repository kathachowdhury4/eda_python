"""Independent higher-precision equation references for compact_research.

Uses mpmath real arithmetic, alternate algebraic forms, closed-form pinch-off,
and an independently constructed current/power oracle. No code imports from
the production kernels. This checks the deliberately reduced equations only;
not external calibrated compact-model releases, process decks or bench data.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from threading import local
from mpmath import mp as _GLOBAL_MP

_CONTEXT=local()

def oracle(fid: _EDAAny,parameters: _EDAAny) -> dict[str, _EDAAny]:
    # A request cannot reset another thread's working precision.
    mp=getattr(_CONTEXT,"mp",None)
    if mp is None:
        mp=_GLOBAL_MP.clone();mp.dps=40;_CONTEXT.mp=mp
    with mp.workdps(40):
        a={k:mp.mpf(str(v)) for k,v in parameters.items()}
        thermal=mp.mpf("1.380649e-23")*a["temperature_k"]/mp.mpf("1.602176634e-19")
        if "vbe" in a:
            v, d, current, control, charge = _bipolar_oracle(mp, fid, a, thermal)
        else:
            v, d, current, control, charge = _fet_oracle(mp, fid, a, thermal)
        return {"output_current_a":float(current),"control_current_a":float(control),
                "return_current_a":float(-current-control),"stored_charge_c":float(charge),
                "power_w":float(d*current+v*control)}


def _bipolar_oracle(mp: _EDAAny, fid: _EDAAny, a: _EDAAny, thermal: _EDAAny) -> tuple[_EDAAny, ...]:
    v=a["vbe"];d=a["vce"];bc=v-d
    forward=a["is_a"]*(mp.exp(v/thermal)-1)
    reverse=a["is_a"]*(mp.exp(bc/thermal)-1)
    early=1-bc/a["vaf"]-v/a["var"]
    carrier=max(mp.mpf(0),forward/a["ikf_a"]+reverse/a["ikr_a"])
    # The normalized high-injection root solves q^2-q-carrier=0.
    normalized=(mp.sqrt(mp.mpf(".25")+carrier)+mp.mpf(".5"))
    t=(forward-reverse)*early/normalized
    base=forward/a["beta_f"]+reverse/a["beta_r"]
    if fid=="D03-F04":
        current=t-reverse/a["beta_r"]
        control=base;charge=a["tau_f_s"]*forward*early/normalized
    elif fid=="D03-F05":
        u=a["avalanche_coefficient"]*max(d-mp.mpf("1.5"),mp.mpf(0))**2
        current=t*(1+2*u)/(1+u);control=base-t*u/(1+u)
        charge=a["tau_f_s"]*current
    elif fid=="D03-F06":
        current=a["ikf_a"]*t/(a["ikf_a"]+t)
        control=base*(a["ikf_a"]+t)/a["ikf_a"]
        charge=a["tau_f_s"]*t+a["tau_r_s"]*abs(reverse)
    elif fid=="D03-F07":
        voltage=a["vaf"]+d
        current=t*voltage/(voltage+a["collector_resistance_ohm"]*t)
        control=base;charge=a["tau_f_s"]*current+a["tau_r_s"]*abs(reverse)
    else:raise ValueError("Unknown bipolar oracle")
    return v, d, current, control, charge


def _fet_oracle(mp: _EDAAny, fid: _EDAAny, a: _EDAAny, thermal: _EDAAny) -> tuple[_EDAAny, ...]:
    v=a["vgs"];d=a["vds"];mu=a["mobility_m2_vs"]*mp.power(300/a["temperature_k"],mp.mpf("1.5"))
    c=a["cox_f_m2"];w=a["width_m"];length=a["length_m"];gain=mu*c*w/length
    phi=a["surface_phi_v"];body=a["body_bias_v"];gamma=a["body_gamma"]
    th=a["vth"]+gamma*(mp.sqrt(phi+body)-mp.sqrt(phi))
    modulation=1+a["lambda_per_v"]*d;control=mp.mpf(0)
    def area(x: _EDAAny) -> _EDAAny:
        y=max(x,mp.mpf(0))
        # Integral of clipped linear channel inversion, using endpoint
        # antiderivative rather than the production triode branch.
        return (y*y-max(y-d,mp.mpf(0))**2)/2
    def smooth(threshold: _EDAAny,scale: _EDAAny) -> tuple[_EDAAny, ...]:
        s=scale*mp.log(1+mp.exp((v-threshold)/scale))
        end=scale*mp.log(1+mp.exp((v-threshold-d)/scale))
        return s,end
    def surface(z: _EDAAny) -> _EDAAny:
        if z<=0:return mp.mpf(0)
        return ((mp.sqrt(gamma*gamma+4*z)-gamma)/2)**2
    if fid=="D03-F09":
        aa=phi+body;g=v-a["vth"]+gamma*mp.sqrt(phi)
        start=g-gamma*mp.sqrt(aa)
        if start<=0:current=charge=mp.mpf(0)
        else:
            # Solve y^2+gamma*y=(g+aa), where y=sqrt(aa+v_pin).
            yp=(mp.sqrt(gamma*gamma+4*(g+aa))-gamma)/2
            stop=min(d,max(mp.mpf(0),yp*yp-aa))
            integ=g*stop-stop*stop/2-(2*gamma/3)*(mp.power(aa+stop,mp.mpf("1.5"))-mp.power(aa,mp.mpf("1.5")))
            current=gain*integ*modulation;charge=c*w*length*start
    elif fid=="D03-F10":
        ov=max(v-th,mp.mpf(0))
        current=gain*area(ov)*modulation/(1+a["theta_per_v"]*ov);charge=c*w*length*ov
    elif fid in ("D03-F11","D03-F12","D03-F14","D03-F16"):
        shift=a["dibl"]*d
        if fid=="D03-F16":shift=a["floating_body_factor"]*d/(1+d)
        s,e=smooth(th-shift,2*a["subthreshold_factor"]*thermal)
        weff=w
        if fid=="D03-F14":weff=a["fin_count"]*(2*a["fin_height_m"]+a["fin_thickness_m"])
        current=mu*c*weff/length*(s*s-e*e)*modulation/2
        if fid=="D03-F12":
            # Currents through the chosen secant channel/series equivalent.
            sec=current/d if d>mp.mpf("1e-12") else gain*s
            current=current/(1+a["series_resistance_ohm"]*sec)
            control=a["gate_leakage_a"]*(mp.exp(v/3)-mp.exp(-v/3))/2
        charge=c*weff*length*(s+e)/2
    elif fid=="D03-F13":
        s,e=smooth(th,a["subthreshold_factor"]*thermal)
        # Antiderivative of reduced drift+diffusion current.
        current=gain*(s*s/2+thermal*s-e*e/2-thermal*e)*modulation/(1+a["theta_per_v"]*s)
        charge=c*w*length*(s+e)/2
    elif fid=="D03-F15":
        r=a["back_gate_ratio"];ov=(v+r*a["back_gate_v"]-(1+r)*th)/(1+r)
        current=gain*(1+r)*area(ov)*modulation
        charge=c*w*length*max(ov,mp.mpf(0))*(1+r)
    elif fid in ("D03-F18","D03-F19"):
        z=v-th
        if fid=="D03-F19":z+=a["dibl"]*d
        s,e=surface(z),surface(z-d)
        current=gain*(s*s/2+thermal*s-e*e/2-thermal*e)
        if fid=="D03-F19":current/=1+a["theta_per_v"]*(s+e)/2
        charge=c*w*length*(s+e)/2
    elif fid=="D03-F21":
        ov=max(v-a["vth"],mp.mpf(0))
        current=gain*area(ov)*modulation/(1+a["theta_per_v"]*d)
        charge=c*w*length*ov
    elif fid=="D03-F22":
        ov=max(v-th,mp.mpf(0));chan=gain*area(ov)*modulation
        if d>mp.mpf("1e-12"):current=chan*d/(d+a["series_resistance_ohm"]*chan)
        else:current=chan/(1+a["series_resistance_ohm"]*gain*ov)
        charge=c*w*length*ov
    elif fid=="D03-F23":
        ov=max(v-th+a["dibl"]*d-d/2,mp.mpf(0))
        speed=a["vsat_m_s"]*mu*d/(length*a["vsat_m_s"]+mu*d)
        current=w*c*ov*speed;charge=c*w*length*ov
    elif fid=="D03-F24":
        ov=max(v-th,mp.mpf(0));chan=gain*area(ov)
        inject=a["bipolar_gain"]*a["rolloff_a"]*chan/(a["rolloff_a"]+chan)
        current=chan+inject;charge=c*w*length*ov+a["tau_storage_s"]*inject
    else:raise ValueError("Unknown FET oracle")
    return v, d, current, control, charge


