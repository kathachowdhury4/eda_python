"""Independent, scoped analytic benchmarks for previously open profiles.
Closed-form families are not given fake mesh or iteration settings.
"""
from typing import Any as _EDAAny
import math
from .campaign_scheduled010 import register as scheduled_register
SCHEDULED_ONLY={('D01-F02','P05'),('D01-F06','P05'),('D02-F02','P05'),('D02-F03','P05'),('D02-F10','P08'),('D02-F19','P05'),('D02-F20','P05'),('D02-F24','P05'),('D13-F13','P05'),('D14-F19','P05')}
Q=1.602176634e-19; K=1.380649e-23; HBAR=1.054571817e-34; M0=9.1093837139e-31

def register(case: '_EDAAny') -> None:
    scheduled_register(lambda f,p,fn,r,a:case(f,p,fn,r,a) if (f,p) in SCHEDULED_ONLY else None)
    def c(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',r: 'float'=1e-7,a: 'float'=1e-12) -> None:case(f,p,fn,r,a)
    # Continuity on a periodic mesh: exact backward-Euler scalar recurrence,
    # both net particle balance and the minimum local density.
    def continuity(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        dt=1e-5; dx=1e-6; gen=1e18; tau=.001; j=1e12*s
        flux=[j,-j,0.]; initial=[1e16,1.2e16,1.1e16]
        out=[(v+dt*(gen-(flux[i]-flux[i-1])/dx))/(1+dt/tau) for i,v in enumerate(initial)]
        return {'face_flux':flux,'initial':initial},{'total_per_m2':sum(out)*dx,'min_density_m3':min(out)}
    c('D01-F02','P08',continuity)
    def energy(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        e=1e4*(s+2);mu=.07+.001*s;steady=300+2*Q*mu*e*e*1e-12/(3*K)
        return {'field':e,'mobility':mu},{'steady_k':steady,'temperature_k':steady+(600-steady)/math.e}
    c('D01-F04','P09',energy)
    def momentum(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        e=1000.*(s+3);tau=(1+.01*s)*1e-12;steady=1e11*e*tau
        return {'field':e,'tau':tau},{'velocity_m_s':steady+(1000-steady)*math.exp(-1e-12/tau)}
    c('D01-F05','P09',momentum)
    def bte(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        # Periodic advection preserves each directional sum. Collision mixes
        # them exponentially; no assumption about the spatial profile needed.
        a=[1.,2.,3.+s/10];b=[.2,.4,.8];dt=.05;steps=4
        ma,mb=sum(a)/3,sum(b)/3
        return {'forward':a,'backward':b,'dt':dt,'steps':steps},{'total':sum(a)+sum(b),'forward_mean':(ma+mb)/2+(ma-mb)/2/math.e}
    c('D01-F06','P08',bte)
    def dg(m: '_EDAAny',s: '_EDAAny',grid: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        # sqrt(n)=A(1+a cos(theta)); exact periodic central-difference symbol.
        n=2*(s+5) if grid else 24; a=.17 if grid else .04+s*.012; dx=12e-9/n
        den=[1e21*(1+a*math.cos(2*math.pi*j/n))**2 for j in range(n)]
        vmax=HBAR**2/(2*.2*M0*Q)*4*a*math.sin(math.pi/n)**2/(dx**2*(1-a))
        return {'density':den,'spacing':dx},{'max_abs_ev':vmax}
    c('D01-F09','P06',lambda m,s:dg(m,s,True));c('D01-F09','P08',lambda m,s:dg(m,s,False))
    def tat(m: '_EDAAny',s: '_EDAAny',geo: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        distance=(1.5+.1*s)*1e-9 if geo else 1e-9; barrier=.09 if geo else .03+.006*s
        a=2e6*math.exp(-2*distance*math.sqrt(2*.2*M0*Q*barrier)/HBAR);b=2e6
        return {'distance':distance,'barrier_ev':barrier},{'occupancy':a/(a+b),'current_a_m2':Q*1e12/(1/a+1/b)}
    c('D01-F17','P05',lambda m,s:tat(m,s,True));c('D01-F17','P08',lambda m,s:tat(m,s,False))
    c('D01-F15','P09',lambda m,s:({'field':1e5*(1+s/20),'particle_flux':1e20*(1+s/30)},{'generation_m3_s':1e26*(1+s/30)*math.exp(-1/(1+s/20))}))
    c('D01-F16','P09',lambda m,s:({'field':1+s/30,'b':.8+s/40},{'rate':2*(1+s/30)**2*math.exp(-(.8+s/40)/(1+s/30))}))
    c('D01-F20','P09',lambda m,s:({'bulk':.12+s*.002,'acoustic':.06+s*.001,'roughness':.08},{'mobility_m2_vs':1/(1/(.12+s*.002)+1/(.06+s*.001)+12.5)}))
    c('D01-F22','P09',lambda m,s:({'nd':1e22*(1+s/30),'donor_energy':-.002*s,'temperature':300.+s},{'ionized_m3':1e22*(1+s/30)/(1+2*math.exp(.002*s/(8.617333262145e-5*(300+s))))}))
    c('D01-F25','P09',lambda m,s:({'alpha':1e5+s*5000.,'initial':1e-6*(1+s/40)},{'current_a':1e-6*(1+s/40)*math.exp((1e5+s*5000)*5e-6)}),a=1e-16)
    # Two-cell no-flux diffusion: exact linear recurrence with beta=0,
    # compare extrema as well as the integrated invariant.
    def diffusion(m: '_EDAAny',s: '_EDAAny',defects: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        a,b=1.+s/20,3.;dt=.05;d=.04;steps=7;dx=.8
        if defects:
            ds=[.5+s/20,1.5];D=[d*(1+.2*v) for v in ds];df=2/(1/D[0]+1/D[1]);override={'concentration':[a,b],'defects':ds,'d0':d,'scale':.2}
        else:df=d;override={'initial':[a,b],'beta':0.,'d0':d}
        mean=(a+b)/2;delta=(b-a)/2*(1-2*dt*df/dx**2)**steps
        return {**override,'dt':dt,'steps':steps,'dx':dx},{'total_dose':(a+b)*dx,('minimum' if defects else 'min_concentration'):mean-delta}
    c('D02-F02','P08',lambda m,s:diffusion(m,s,False));c('D02-F03','P09',lambda m,s:diffusion(m,s,True))
    c('D02-F06','P09',lambda m,s:({'mass_ion':12.+s,'mass_target':28.,'energy':500.+10*s},{'target_energy_ev':(500+10*s)*4*(12+s)*28/(40+s)**2,'ion_energy_ev':(500+10*s)*(1-4*(12+s)*28/(40+s)**2)}))
    c('D02-F08','P09',lambda m,s:({'a':2e-7*(1+s/30),'b':3e-14*(1+s/40)},{'thickness_m':(math.sqrt((2e-7*(1+s/30))**2+12e-14*(1+s/40))-2e-7*(1+s/30))/2}),a=1e-15)
    c('D02-F09','P09',lambda m,s:({'a':1.+s/20,'b':2.+s/30,'time':.8+s/50},{'thickness_m':(math.sqrt((1+s/20)**2+4*(2+s/30)*(.8+s/50))-(1+s/20))/2}),r=1e-6)
    c('D02-F10','P05',lambda m,s:({'temperatures':[1000.]*(s+3),'durations':[.4]*(s+3)},{'equivalent_seconds':.4*(s+3)}))
    c('D02-F10','P09',lambda m,s:({'temperatures':[900.+s,1050.],'durations':[1+s/20,2.]},{'equivalent_seconds':(1+s/20)*math.exp(1/8.617333262145e-5*(.001-1/(900+s)))+2*math.exp(1/8.617333262145e-5*(.001-1/1050))}))
    # Electromagnetic modal, phase and material coupling with analytic references.
    c('D14-F09','P05',lambda m,s:({'translation':[.04*s,0.,0.]},{'real':math.cos(math.pi*.04*s),'imag':math.sin(math.pi*.04*s)}))
    c('D14-F09','P09',lambda m,s:({'k':[1.+s/20,2.,0.],'translation':[.3,.2,0.]},{'real':math.cos((1+s/20)*.3+.4),'imag':math.sin((1+s/20)*.3+.4)}))
    c('D14-F12','P09',lambda m,s:({'inductance':[[4e-7,1e-8*s],[1e-8*s,4e-7]],'capacitance':[[1e-10,0.],[0.,1e-10]]},{'min_velocity':1/math.sqrt((4e-7+1e-8*s)*1e-10)}))
    c('D14-F15','P09',lambda m,s:({'es':5.+s/10,'tau':1e-9*(1+s/40)},{'real_epsilon':2+(3+s/10)/(1+(1+s/40)**2),'imag_epsilon':-(3+s/10)*(1+s/40)/(1+(1+s/40)**2)}))
    c('D14-F16','P09',lambda m,s:({'wp':1.+s/20,'omega':2.+s/30},{'real_epsilon':2-((1+s/20)/(2+s/30))**2}))
    c('D14-F17','P09',lambda m,s:({'strength':1.+s/20,'gamma':.5+s/50},{'real_epsilon':2.,'imag_epsilon':-2*(1+s/20)/(.5+s/50)}))
    c('D15-F15','P08',lambda m,s:({'strain':[s*1e-6,0.,0.]},{'stress_x_pa':1.2e11*s*1e-6-2e7}),a=1e-4)
