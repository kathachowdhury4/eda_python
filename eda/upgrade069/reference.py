"""Independent normal-incidence multilayer characteristic-matrix reference."""
from typing import Any as _EDAAny
import cmath,math
import numpy as np
from ..upgrade058.yee import C0,EPS0
from ..spec import require

def transfer_matrix(frequencies_hz: '_EDAAny',layers: 'list[_EDAAny]',background_er: 'float'=1.,background_mr: 'float'=1.) -> 'list[_EDAAny]':
    require(type(layers) is list and 1<=len(layers)<=64,'Layer stack')
    require(all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (background_er,background_mr)),'Port material')
    z0=math.sqrt(background_mr/background_er);rows=[]
    for f in frequencies_hz:
        require(type(f) in (int,float) and math.isfinite(f) and f>0,'Frequency')
        M=np.eye(2,dtype=complex)
        for layer in layers:
            require(type(layer) is dict and set(layer)=={'thickness_m','epsilon_r','mu_r','conductivity_s_m'},'Layer schema')
            d,er,mr,sig=(layer[k] for k in ('thickness_m','epsilon_r','mu_r','conductivity_s_m'))
            require(all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (d,er,mr)) and type(sig) in (int,float) and math.isfinite(sig) and sig>=0,'Passive layer values')
            e=complex(er,sig/(2*math.pi*f*EPS0));z=cmath.sqrt(mr/e);k=2*math.pi*f/C0*cmath.sqrt(mr*e);phase=k*d
            require(abs(phase.imag)<100,'Optically thick loss beyond characteristic-matrix stability envelope')
            c=cmath.cos(phase);s=cmath.sin(phase);M=M@np.asarray([[c,-1j*z*s],[-1j*s/z,c]])
        a,b,c,d=M.ravel();den=a+b/z0+z0*c+d
        R=(a+b/z0-z0*c-d)/den;T=2/den
        power_r=abs(R)**2;power_t=abs(T)**2
        require(power_r+power_t<=1+1e-9,'Reference passivity')
        rows.append({'frequency_hz':f,'reflection_power':power_r,'transmission_power':power_t,'absorption_power':max(0.,1-power_r-power_t),'s11_magnitude':abs(R),'s21_magnitude':abs(T)})
    return rows

def grade_report(result: '_EDAAny',reference: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(reference)==len(result['frequencies_hz']),'Reference frequency count')
    out=[]
    for i,ref in enumerate(reference):
        require(ref['frequency_hz']==result['frequencies_hz'][i],'Frequency alignment')
        errors={k:abs(result[k][i]-ref[k]) for k in ('reflection_power','transmission_power')}
        out.append({'frequency_hz':ref['frequency_hz'],'grade':100*max(0.,1-max(errors.values())),'absolute_incident_power_errors':errors,'reference':ref})
    return {'minimum_grade':min(x['grade'] for x in out),'rows':out,'scope':'absolute error normalized to unit incident power, not relative error of near-zero reflected power'}
