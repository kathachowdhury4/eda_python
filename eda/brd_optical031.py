"""Planar Snell/Fresnel rays, directional coupler and passive two-port exchange."""
from typing import Any as _EDAAny
import math,json
from pathlib import Path
from .spec import require
from .workflow031 import finite,seal
def ray(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'n1','n2','angle_rad'},'Ray schema');n,m,t=(s[k] for k in ('n1','n2','angle_rad'))
    require(all(finite(x) for x in (n,m,t)) and n>0 and m>0 and 0<=t<math.pi/2,'Ray input')
    v=n/m*math.sin(t)
    if v>=1:return dict(total_internal_reflection=True,transmitted_rad=None,reflectance_s=1.,reflectance_p=1.,transmittance_s=0.,transmittance_p=0.)
    u=math.asin(v);a=n*math.cos(t);b=m*math.cos(u);c=m*math.cos(t);d=n*math.cos(u)
    rs=((a-b)/(a+b))**2;rp=((c-d)/(c+d))**2
    return dict(total_internal_reflection=False,transmitted_rad=u,reflectance_s=rs,reflectance_p=rp,transmittance_s=1-rs,transmittance_p=1-rp)
def coupler(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'length_m','coupling_per_m','loss_np_m','input_w','wavelength_m','temperature_k','reference_temperature_k','n_reference','dn_dT'},'Coupler schema')
    L,k,a,P,w,T,T0,n,d=(s[x] for x in ('length_m','coupling_per_m','loss_np_m','input_w','wavelength_m','temperature_k','reference_temperature_k','n_reference','dn_dT'))
    require(all(finite(x) for x in (L,k,a,P,w,T,T0,n,d)) and L>=0 and k>=0 and a>=0 and P>=0 and w>0 and min(T,T0,n)>0,'Coupler bounds')
    n+=d*(T-T0);require(n>0,'Effective index')
    p=P*math.exp(-a*L);return dict(through_w=p*math.cos(k*L)**2,cross_w=p*math.sin(k*L)**2,absorbed_w=P-p,phase_rad=2*math.pi*n*L/w,effective_index=n,scope='identical loss and constant coupling; prescribed temperature and thermo-optic shift, no field feedback')
def rf_sweep(s: '_EDAAny',dest: '_EDAAny') -> 'list[_EDAAny]':
    require(set(s)=={'frequencies_hz','resistance_ohm','inductance_h','reference_ohm'},'Series RL two-port schema')
    f=s['frequencies_hz'];r,L,z=(s[x] for x in ('resistance_ohm','inductance_h','reference_ohm'))
    require(isinstance(f,list) and 1<=len(f)<=10000 and all(finite(x) and x>0 for x in f) and sorted(set(f))==f and all(finite(x) for x in (r,L,z)) and min(r,L)>=0 and z>0,'Frequency sweep bounds')
    rows=[];lines=[f'# Hz S RI R {z}']
    for x in f:
      Z=complex(r,2*math.pi*x*L);s11=Z/(2*z+Z);s21=2*z/(2*z+Z)
      rows.append(dict(frequency_hz=x,smith_real=s11.real,smith_imag=s11.imag,transmission_magnitude=abs(s21),power_deficit=1-abs(s11)**2-abs(s21)**2))
      lines.append(' '.join(format(y,'.17g') for y in (x,s11.real,s11.imag,s21.real,s21.imag,s21.real,s21.imag,s11.real,s11.imag)))
    d=Path(dest);d.mkdir(parents=True,exist_ok=False);(d/'series.s2p').write_text('\n'.join(lines)+'\n');(d/'project.json').write_text(json.dumps(s));(d/'smith.json').write_text(json.dumps(rows));seal(d);return rows
