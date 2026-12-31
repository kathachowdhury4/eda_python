"""Original differentiated reduced device kernels: DC, terminal charge, AC Y.
These models remain research alternatives: no foundry or exact-release claim.
The three-terminal stored-charge partition is an explicit reduced approximation,
not a process-calibrated Ward-Dutton or transistor charge model.
"""
from typing import Any as _EDAAny
from dataclasses import dataclass
import math
import numpy as np
from ..compact_research import MODELS,K_OVER_Q
from ..spec import require

@dataclass(frozen=True,slots=True)
class AD:
    v:float
    d:tuple=(0.,0.,0.)
    @staticmethod
    def cast(x: '_EDAAny') -> '_EDAAny':return x if isinstance(x,AD) else AD(float(x))
    def __add__(self: 'AD',x: '_EDAAny') -> '_EDAAny':
        x=self.cast(x);return AD(self.v+x.v,tuple(a+b for a,b in zip(self.d,x.d)))
    __radd__=__add__
    def __neg__(self: 'AD') -> '_EDAAny':return AD(-self.v,tuple(-a for a in self.d))
    def __sub__(self: 'AD',x: '_EDAAny') -> '_EDAAny':return self+-self.cast(x)
    def __rsub__(self: 'AD',x: '_EDAAny') -> '_EDAAny':return self.cast(x)+-self
    def __mul__(self: 'AD',x: '_EDAAny') -> '_EDAAny':
        x=self.cast(x);return AD(self.v*x.v,tuple(a*x.v+b*self.v for a,b in zip(self.d,x.d)))
    __rmul__=__mul__
    def __truediv__(self: 'AD',x: '_EDAAny') -> '_EDAAny':
        x=self.cast(x);v=self.v/x.v;return AD(v,tuple((a-v*b)/x.v for a,b in zip(self.d,x.d)))
    def __rtruediv__(self: 'AD',x: '_EDAAny') -> '_EDAAny':return self.cast(x)/self
    def __pow__(self: 'AD',n: '_EDAAny') -> '_EDAAny':
        v=self.v**n
        slope=n*self.v**(n-1) if self.v or n>=1 else 0.
        return AD(v,tuple(slope*a for a in self.d))
def lift(x: '_EDAAny',f: '_EDAAny',df: '_EDAAny') -> '_EDAAny':
    x=AD.cast(x);v=f(x.v);g=df(x.v);return AD(v,tuple(g*a for a in x.d))
def sqrt(x: '_EDAAny') -> '_EDAAny':return lift(x,math.sqrt,lambda z:.5/math.sqrt(z))
def expm1(x: '_EDAAny') -> '_EDAAny':return lift(x,math.expm1,math.exp)
def sinh(x: '_EDAAny') -> '_EDAAny':return lift(x,math.sinh,math.cosh)
def softplus(x: '_EDAAny') -> '_EDAAny':return lift(x,lambda z:max(0.,z)+math.log1p(math.exp(-abs(z))),lambda z:1/(1+math.exp(-z)) if z>=0 else math.exp(z)/(1+math.exp(z)))
def clip0(x: '_EDAAny') -> '_EDAAny':return x if x.v>0 else AD(0.)
def minimum(x: '_EDAAny',y: '_EDAAny') -> '_EDAAny':return x if x.v<=y.v else y
def absad(x: '_EDAAny') -> '_EDAAny':return x if x.v>=0 else -x

def _evaluate(fid: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    bipolar='vbe' in p;g=AD(p['vbe' if bipolar else 'vgs'],(1.,0.,0.));v=AD(p['vce' if bipolar else 'vds'],(0.,1.,0.));T=AD(p['temperature_k'],(0.,0.,1.));vt=K_OVER_Q*T;zero=AD(0.)
    if bipolar:
        bc=g-v;F=p['is_a']*expm1(g/vt);R=p['is_a']*expm1(bc/vt);early=1-bc/p['vaf']-g/p['var'];high=clip0(F/p['ikf_a']+R/p['ikr_a']);qb=(1+sqrt(1+4*high))/(2*early);I=(F-R)/qb;B=F/p['beta_f']+R/p['beta_r']
        require(early.v>0 and B.v>=0 and I.v>=0 and bc.v<=0,'Bipolar research domain')
        if fid=='D03-F04':return I-R/p['beta_r'],B,p['tau_f_s']*F/qb,g,v,vt
        if fid=='D03-F05':
            a=p['avalanche_coefficient']*clip0(v-1.5)**2;mult=a/(1+a);J=I*(1+mult);return J,B-I*mult,p['tau_f_s']*J,g,v,vt
        if fid=='D03-F06':
            scale=1+I/p['ikf_a'];return I/scale,B*scale,p['tau_f_s']*I+p['tau_r_s']*absad(R),g,v,vt
        if fid=='D03-F07':
            J=I/(1+p['collector_resistance_ohm']*I/(p['vaf']+v));return J,B,p['tau_f_s']*J+p['tau_r_s']*absad(R),g,v,vt
        raise KeyError(fid)
    mu=p['mobility_m2_vs']*(300/T)**1.5;beta=mu*p['cox_f_m2']*p['width_m']/p['length_m'];phi=p['surface_phi_v'];body=p['body_bias_v'];gamma=p['body_gamma'];th=p['vth']+gamma*(math.sqrt(phi+body)-math.sqrt(phi));mod=1+p['lambda_per_v']*v;cap=p['cox_f_m2']*p['width_m']*p['length_m']
    def square(ov: '_EDAAny') -> '_EDAAny':
        ov=clip0(ov);d=minimum(v,ov);return d*(ov-.5*d)
    def smoothed(threshold: '_EDAAny',scale: '_EDAAny',be: '_EDAAny'=beta) -> 'tuple[_EDAAny, ...]':
        q0=scale*softplus((g-threshold)/scale);q1=scale*softplus((g-threshold-v)/scale);return .5*be*(q0-q1)*(q0+q1)*mod,q0,q1
    if fid=='D03-F09':
        A=phi+body;zg=g-p['vth']+gamma*math.sqrt(phi);drive=zg-gamma*math.sqrt(A)
        if drive.v<=0:return zero,zero,zero,g,v,vt
        # Analytic pinch-off root with rationalized square-root difference.
        root=2*(zg+A)/(gamma+sqrt(gamma**2+4*(zg+A)));pinch=(root-math.sqrt(A))*(root+math.sqrt(A));stop=minimum(v,clip0(pinch));r1=sqrt(A+stop);r0=math.sqrt(A);delta=stop/(r1+r0);area=stop*(zg-.5*stop)-(2/3)*gamma*delta*(r1*r1+r1*r0+r0*r0)
        return beta*clip0(area)*mod,zero,cap*drive,g,v,vt
    ov=g-th
    if fid=='D03-F10':return beta*square(ov)*mod/(1+p['theta_per_v']*clip0(ov)),zero,cap*clip0(ov),g,v,vt
    if fid in ('D03-F11','D03-F12','D03-F14','D03-F16'):
        shift=p['floating_body_factor']*v/(1+v) if fid=='D03-F16' else p['dibl']*v;weff=p['fin_count']*(2*p['fin_height_m']+p['fin_thickness_m']) if fid=='D03-F14' else p['width_m'];b=beta*weff/p['width_m'];I,a,z=smoothed(th-shift,2*p['subthreshold_factor']*vt,b);ctrl=zero
        if fid=='D03-F12':
            sec=I/v if v.v>1e-12 else beta*a;I=I/(1+p['series_resistance_ohm']*sec);ctrl=p['gate_leakage_a']*sinh(g/3)
        return I,ctrl,p['cox_f_m2']*weff*p['length_m']*(a+z)/2,g,v,vt
    if fid=='D03-F13':
        scale=p['subthreshold_factor']*vt;a=scale*softplus(ov/scale);b=scale*softplus((ov-v)/scale)
        return beta*(a-b)*(.5*(a+b)+vt)*mod/(1+p['theta_per_v']*a),zero,cap*(a+b)/2,g,v,vt
    if fid=='D03-F15':
        r=p['back_gate_ratio'];x=(g+r*p['back_gate_v'])/(1+r)-th
        return beta*(1+r)*square(x)*mod,zero,cap*clip0(x)*(1+r),g,v,vt
    if fid in ('D03-F18','D03-F19'):
        def surface(z: '_EDAAny') -> '_EDAAny':
            if z.v<=0:return zero
            x=2*z/(gamma+sqrt(gamma*gamma+4*z));return x*x
        z=ov+(p['dibl']*v if fid=='D03-F19' else 0);a,b=surface(z),surface(z-v);I=beta*(a-b)*(.5*(a+b)+vt)
        if fid=='D03-F19':I=I/(1+p['theta_per_v']*.5*(a+b))
        return I,zero,cap*(a+b)/2,g,v,vt
    if fid=='D03-F21':
        require(g.v<=0 and p['vth']<0,'Reverse gate and negative pinch-off');x=g-p['vth'];return beta*square(x)*mod/(1+p['theta_per_v']*v),zero,cap*clip0(x),g,v,vt
    if fid=='D03-F22':
        I=beta*square(ov)*mod;sec=I/v if v.v>1e-12 else beta*clip0(ov);return I/(1+p['series_resistance_ohm']*sec),zero,cap*clip0(ov),g,v,vt
    if fid=='D03-F23':
        z=clip0(ov+p['dibl']*v-.5*v);speed=mu*v/p['length_m'];vel=speed/(1+speed/p['vsat_m_s'])
        return p['width_m']*p['cox_f_m2']*z*vel,zero,cap*z,g,v,vt
    if fid=='D03-F24':
        chan=beta*square(ov);inject=p['bipolar_gain']*chan/(1+chan/p['rolloff_a']);return chan+inject,zero,cap*clip0(ov)+p['tau_storage_s']*inject,g,v,vt
    raise KeyError(fid)

def evaluate(fid: '_EDAAny',parameters: '_EDAAny'=None,frequency_hz: 'float | int'=1e6) -> 'dict[_EDAAny, _EDAAny]':
    require(fid in MODELS and type(frequency_hz) in (int,float) and math.isfinite(frequency_hz) and 0<=frequency_hz<=1e15,'Research AC scope')
    p=MODELS[fid].params(parameters);I,G,Q,g,v,vt=_evaluate(fid,p)
    # Control, output, return order. Differentiated explicitly conservative
    # total charge and current. For MOS, uniform reduced sheet partition;
    # bipolar diffusion charge assigned between base and emitter.
    fraction=0. if 'vbe' in p else .5
    currents=(G,I,-G-I);charges=(Q,-fraction*Q,-(1-fraction)*Q);P=v*I+g*G
    conductance=np.array([x.d[:2] for x in currents]);capacitance=np.array([x.d[:2] for x in charges])
    # Full three-terminal common-mode invariance: source/emitter is reference.
    G3=np.column_stack([conductance,-conductance.sum(axis=1)]);C3=np.column_stack([capacitance,-capacitance.sum(axis=1)]);omega=2*math.pi*frequency_hz
    return dict(family_id=fid,revision='RCD-U056',qualification='original reduced equations only; not exact release or calibrated',terminal_order=['control','output','return'],derivative_order=['control_voltage','output_voltage','temperature_k'],metrics=dict(output_current_a=I.v,control_current_a=G.v,return_current_a=-I.v-G.v,stored_charge_c=Q.v,power_w=P.v,gm_s=I.d[0],gds_s=I.d[1],d_id_d_temperature_a_k=I.d[2]),currents_a=[x.v for x in currents],terminal_charges_c=[x.v for x in charges],current_jacobian=[list(x.d) for x in currents],charge_jacobian=[list(x.d) for x in charges],power_gradient=list(P.d),conductance_matrix_s=G3.tolist(),capacitance_matrix_f=C3.tolist(),frequency_hz=frequency_hz,y_real_s=G3.tolist(),y_imag_s=(omega*C3).tolist())
