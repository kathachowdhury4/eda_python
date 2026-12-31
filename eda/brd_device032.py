"""Research process/device and multilayer optical fixtures; not calibrated process or PDK."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,json
from pathlib import Path
import numpy as np
from .workflow031 import finite,seal
from .spec import require
Q=1.602176634e-19;KB=1.380649e-23;HBAR=1.054571817e-34;ME=9.1093837139e-31
def implant(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'dose_m2','range_m','straggle_m','diffusion_m2_s','time_s','points'},'Implant schema')
    a,r,w,D,t,N=(s[k] for k in ('dose_m2','range_m','straggle_m','diffusion_m2_s','time_s','points'))
    require(all(finite(x) for x in (a,r,w,D,t)) and min(a,w)>0 and min(D,t)>=0 and type(N)is int and 101<=N<=100001,'Process bounds')
    sigma=math.sqrt(w*w+2*D*t);x=np.linspace(r-8*sigma,r+8*sigma,N);y=a/(math.sqrt(2*math.pi)*sigma)*np.exp(-.5*((x-r)/sigma)**2)
    return dict(scope='infinite-domain Gaussian implant diffusion, not bounded wafer or channeling model',depth_m=x.tolist(),concentration_m3=y.tolist(),dose_integral_m2=float(np.trapezoid(y,x)),sigma_m=sigma)
def process_layers(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'layers','operations'},'Process stack schema')
    layers=s['layers'];ops=s['operations'];require(isinstance(layers,list) and 1<=len(layers)<=1000 and isinstance(ops,list) and len(ops)<=1000,'Process bounds')
    stack=[]
    for x in layers:
      require(set(x)=={'material','thickness_m'} and type(x['material'])is str and x['material'] and finite(x['thickness_m']) and x['thickness_m']>0,'Layer contract');stack.append(dict(x))
    for op in ops:
      require(op.get('kind') in ('deposit','etch'),'Operation')
      if op['kind']=='deposit':
       require(set(op)=={'kind','material','thickness_m'} and type(op['material'])is str and op['material'] and finite(op['thickness_m']) and op['thickness_m']>0,'Deposit');stack.append(dict(material=op['material'],thickness_m=op['thickness_m']))
      else:
       require(set(op)=={'kind','material','thickness_m'} and stack and stack[-1]['material']==op['material'] and finite(op['thickness_m']) and 0<op['thickness_m']<=stack[-1]['thickness_m'],'Selective planar etch')
       stack[-1]['thickness_m']-=op['thickness_m']
       if stack[-1]['thickness_m']==0:stack.pop()
    z=0.;interfaces=[]
    for x in stack:
      z+=x['thickness_m'];interfaces.append(dict(material=x['material'],top_m=z))
    return dict(scope='planar selective process stack, no 3D topography or reaction kinetics',layers=stack,interfaces=interfaces,total_m=z)
def transport(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'n_m3','p_m3','ni_m3','n1_m3','p1_m3','tau_n_s','tau_p_s','mu0_m2_vs','field_v_m','saturation_m_s','well_m','mass_ratio'},'Transport schema')
    require(all(finite(v) and v>0 for k,v in s.items() if k!='field_v_m') and finite(s['field_v_m']),'Transport parameters')
    n,p,ni,n1,p1,tn,tp,mu,E,v,L,m=(s[k] for k in ('n_m3','p_m3','ni_m3','n1_m3','p1_m3','tau_n_s','tau_p_s','mu0_m2_vs','field_v_m','saturation_m_s','well_m','mass_ratio'))
    U=(n*p-ni*ni)/(tp*(n+n1)+tn*(p+p1));mob=mu/(1+abs(mu*E/v));en=math.pi**2*HBAR**2/(2*m*ME*L*L)
    return dict(scope='SRH trap recombination, empirical velocity saturation, infinite-well first-level correction, not coupled drift-diffusion',srh_m3_s=U,mobility_m2_vs=mob,drift_velocity_m_s=mob*E,confinement_ev=en/Q)
def electrothermal(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'ambient_k','r0_ohm','alpha_per_k','thermal_resistance_k_w','currents_a'},'Device electrothermal schema')
    T,R,a,h,I=(s[k] for k in ('ambient_k','r0_ohm','alpha_per_k','thermal_resistance_k_w','currents_a'))
    require(all(finite(x) for x in (T,R,a,h)) and min(T,R,h)>0 and isinstance(I,list) and 2<=len(I)<=100000 and all(finite(x) and x>=0 for x in I),'Bias inputs')
    rows=[]
    for i in I:
      den=1-a*h*i*i*R;require(den>0,'No stable thermal fixed point');delta=h*i*i*R/den;r=R*(1+a*delta);require(r>0,'Nonpositive resistance')
      rows.append(dict(current_a=i,voltage_v=i*r,temperature_k=T+delta,resistance_ohm=r,thermal_residual_w=abs(delta/h-i*i*r)))
    return dict(scope='lumped temperature-dependent resistive device and current bias sweep',rows=rows)
def extract(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'voltage_v','current_a'},'IV fit schema');v=np.asarray(s['voltage_v'],float);i=np.asarray(s['current_a'],float)
    require(v.ndim==i.ndim==1 and v.shape==i.shape and 3<=len(v)<=100000 and np.isfinite(v).all() and np.isfinite(i).all() and float(i@i)>0,'IV calibration input')
    R=float(i@v/(i@i));require(R>0,'Passive model fit');e=v-i*R
    return dict(scope='linear resistance compact extraction, no transistor deck',resistance_ohm=R,rms_v=float(np.sqrt(np.mean(e*e))),max_abs_v=float(np.max(abs(e))))
def optical_stack(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'wavelengths_m','incident_n','substrate_n','layers','polarization'},'Optical stack schema')
    ws=s['wavelengths_m'];a=s['incident_n'];b=s['substrate_n'];layers=s['layers'];pol=s['polarization']
    require(isinstance(ws,list) and 1<=len(ws)<=10000 and all(finite(x) and x>0 for x in ws) and all(finite(x) and x>0 for x in (a,b)) and isinstance(layers,list) and len(layers)<=1000 and len(ws)*max(1,len(layers))<=1000000 and pol in ('x','y'),'Optical input')
    for l in layers:
      require(set(l)=={'thickness_m','a_x','b_x_m2','a_y','b_y_m2'} and all(finite(x) for x in l.values()) and l['thickness_m']>=0,'Principal-axis Cauchy layer')
    rows=[]
    for w in ws:
      M=np.eye(2,dtype=complex)
      for l in layers:
       n=l['a_'+pol]+l['b_'+pol+'_m2']/w**2;require(n>0,'Index domain');p=2*math.pi*n*l['thickness_m']/w;c=math.cos(p);j=1j*math.sin(p)
       M=M@np.array([[c,j/n],[j*n,c]])
      den=a*M[0,0]+a*b*M[0,1]+M[1,0]+b*M[1,1]
      rr=(a*M[0,0]+a*b*M[0,1]-M[1,0]-b*M[1,1])/den;tt=2*a/den;R=float(abs(rr)**2);T=float(b/a*abs(tt)**2)
      require(abs(R+T-1)<1e-8,'Lossless stack conservation');rows.append(dict(wavelength_m=w,reflectance=R,transmittance=T,energy_residual=abs(1-R-T)))
    return dict(scope='frequency-domain normal-incidence lossless principal-axis dispersive multilayer transfer matrix; no general Maxwell or arbitrary anisotropy',rows=rows)
@_eda_instrument("brd_device032.execute")
def execute(s: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    methods={'implant':implant,'process':process_layers,'transport':transport,'electrothermal':electrothermal,'extract':extract,'optical':optical_stack}
    require(set(s)=={'analysis','controls'} and s['analysis'] in methods,'Research device project')
    r=methods[s['analysis']](s['controls']);d=Path(dest);d.mkdir(parents=True,exist_ok=False);(d/'project.json').write_text(json.dumps(s,indent=2));(d/'results.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
