"""Curated geometry, discretization and coupled operating-point references.
Analytic or discrete exact references; not calibrated process data.
"""
from typing import Any as _EDAAny
import math
from fractions import Fraction
Q=1.602176634e-19
EPS=8.8541878128e-12
KB=1.380649e-23

def register(case: '_EDAAny') -> None:
    def reg(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(f,p,fn,rtol,atol)
    def poisson(m: '_EDAAny',s: '_EDAAny',key: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        p=m.parameters({key:{'length':(1+s/40)*1e-6,'n':53+2*s,'v1':.2+s*.03}[key]})
        return {key:p[key]},{'midpoint_v':(p['v0']+p['v1'])/2+p['rho']*p['length']**2/(8*p['epsilon'])}
    for p,k in [('P05','length'),('P06','n'),('P08','v1')]:reg('D01-F01',p,lambda m,s,k=k:poisson(m,s,k))
    def continuity(m: '_EDAAny',s: '_EDAAny',scale: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        n=s+3 if scale else 3;steps=1 if scale else s+1;dx=3e-6/n if scale else 1e-6;dt=1e-5 if scale else 1e-5/(s+1)
        a=1/(1+dt/.001);eq=1e15;initial=[1e16+1e14*j for j in range(n)]
        return {'initial':initial,'face_flux':[0.]*n,'dx':dx,'steps':steps,'dt':dt},{'total_per_m2':dx*(sum(initial)*a**steps+n*eq*(1-a**steps)),'min_density_m3':eq+(min(initial)-eq)*a**steps}
    reg('D01-F02','P05',lambda m,s:continuity(m,s,True));reg('D01-F02','P06',lambda m,s:continuity(m,s,False))
    def drift(m: '_EDAAny',s: '_EDAAny',key: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        p=m.parameters({key:{'length':(1+s/30)*1e-6,'cells':31+s,'right':1e16*(.3+s/30)}[key]});v=p['velocity'];z=math.exp(-v*p['length']/p['diffusivity']);j=Q*v*(p['left']-p['right']*z)/(1-z)
        return {key:p[key]},{'current_density_a_m2':j}
    for p,k in [('P05','length'),('P06','cells'),('P08','right')]:reg('D01-F03',p,lambda m,s,k=k:drift(m,s,k),atol=1e-8)
    def energy(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        field=1e4*s;eq=300+2*Q*.1*field**2*1e-12/(3*KB)
        return {'field':field},{'temperature_k':eq+(600-eq)/math.e,'steady_k':eq}
    reg('D01-F04','P08',energy)
    reg('D01-F05','P08',lambda m,s:({'field':1000.*s},{'velocity_m_s':100.*s+(1000.-100.*s)/math.e}))
    def bte(m: '_EDAAny',s: '_EDAAny',grid: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        n=s+3 if grid else 3;steps=2 if grid else s+3;dt=.1 if grid else .2/steps
        return {'forward':[2.]*n,'backward':[.5]*n,'dt':dt,'steps':steps},{'total':2.5*n,'forward_mean':1.25+.75*math.exp(-steps*dt/.2)}
    reg('D01-F06','P05',lambda m,s:bte(m,s,True));reg('D01-F06','P06',lambda m,s:bte(m,s,False))
    def well(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        n=80+2*s;dx=1e-8/(n+1);e=2*(1.054571817e-34)**2/(.2*9.1093837139e-31*Q*dx**2)*math.sin(math.pi/(2*(n+1)))**2
        return {'nodes':n},{'ground_ev':e,'normalization':1.,'charge_c_m2':0.}
    reg('D01-F08','P06',well)
    reg('D01-F10','P08',lambda m,s:({'energy':.01*s},{'transmission':.01/(.01+(.01*s)**2)}))
    reg('D01-F14','P05',lambda m,s:({'depth':(s+20)*1e-5},{'absorbed_flux':1e20*(1-math.exp(-(s+20)*.1))}))
    reg('D01-F21','P08',lambda m,s:({'field':-s*1e5},{'velocity_m_s':-s*1e4/(1+s*.1)}))
    reg('D01-F25','P05',lambda m,s:({'length':(s+5)*1e-6},{'current_a':1e-6*math.exp((s+5)*.2)}),atol=1e-16)
    def fv(m: '_EDAAny',s: '_EDAAny',grid: '_EDAAny',defect: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        n=s+3 if grid else 3;dx=3/n if grid else 1.;steps=10 if grid else s+21;dt=.01 if grid else .5/steps
        x=[1.+j/n for j in range(n)];o={'concentration' if defect else 'initial':x,'dx':dx,'dt':dt,'steps':steps}
        if defect:o['defects']=[1.+j/n for j in range(n)]
        return o,{'total_dose':sum(x)*dx}
    for f,defect in [('D02-F02',False),('D02-F03',True)]:
        reg(f,'P05',lambda m,s,d=defect:fv(m,s,True,d));reg(f,'P06',lambda m,s,d=defect:fv(m,s,False,d))
    reg('D02-F08','P08',lambda m,s:({'x0':s*1e-8},{'thickness_m':math.sqrt((1e-7+s*1e-8)**2+3e-14)-1e-7}),atol=1e-15)
    reg('D02-F10','P08',lambda m,s:({'temperatures':[900.+s*5,1050.]},{'equivalent_seconds':2*math.exp(1/8.617333262145e-5*(.001-1/(900.+s*5)))+3*math.exp(1/8.617333262145e-5*(.001-1/1050.))}))
    reg('D02-F13','P05',lambda m,s:({'volume2':2.+s/5},{'c1':10/(1+2*(2+s/5)),'c2':20/(1+2*(2+s/5))}))
    reg('D02-F14','P05',lambda m,s:({'width':1.+s/10},{'outer_width_m':1.2+s/10}))
    for f,power in [('D02-F15',1),('D02-F16',2)]:reg(f,'P08',lambda m,s,power=power:({'angle_deg':float(2*s)},{'thickness_m':1e-8*math.cos(math.radians(2*s))**power}),atol=1e-16)
    reg('D02-F18','P08',lambda m,s:({'cycles':s*5+100},{'thickness_m':(s*5+100)*1e-10}),atol=1e-16)
    for f in ['D02-F19','D02-F20','D02-F23']:reg(f,'P05',lambda m,s:({'initial':(s+20)*1e-8},{'remaining_m':(s+10)*1e-8}),atol=1e-15)
    reg('D02-F24','P05',lambda m,s:({'initial':s*1e-8},{'thickness_m':s*1e-8+2e-8}),atol=1e-15)
    reg('D02-F25','P08',lambda m,s:({'lower':1e-7-s*2e-9,'upper':1e-7+s*2e-9},{'yield_fraction':math.erf(s*.2/math.sqrt(2))}))
    def rc(m: '_EDAAny',s: '_EDAAny',scheme: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        steps=4+s;h=Fraction(1,steps);r=1+h
        if scheme=='be':v=1-float(r**(-steps))
        elif scheme=='trap':v=1-float(((1-h/2)/(1+h/2))**steps)
        else:
            a,b=Fraction(0),h/r
            for _ in range(2,steps+1):a,b=b,(4*b-a+2*h)/(3+2*h)
            v=float(b)
        return {'dt':.001/steps,'steps':steps},{'final_v':v}
    _register_circuit_and_layout(reg, rc)


def _register_circuit_and_layout(reg: '_EDAAny', rc: '_EDAAny') -> None:
    for f,scheme in [('D04-F06','be'),('D04-F07','trap'),('D04-F08','bdf')]:
        reg(f,'P06',lambda m,s,scheme=scheme:rc(m,s,scheme));reg(f,'P08',lambda m,s:({'x0':-.05*s},{'final_v':1+(-.05*s-1)*(1-m.reference['final_v'])}))
    reg('D04-F09','P06',lambda m,s:({'tol':10**(-4-s/10),'dt_initial':.001/(s+3)},{'final_v':1-1/math.e}),rtol=.001)
    reg('D04-F12','P08',lambda m,s:({'x0':-.05*s},{'final_v':1+(-.05*s-1)/math.e}))
    reg('D04-F13','P08',lambda m,s:({'duty':.05+.04*s},{'initial_v':(math.exp(-2*(1-(.05+.04*s)))-math.exp(-2))/(1-math.exp(-2))}))
    reg('D04-F18','P08',lambda m,s:({'temperature':310.+s*5},{'variance_v2':KB*(310+s*5)/1e-6*(1-math.exp(-2))}),atol=1e-21)
    def nonlinear(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        v=.01+.001*s;r=700.+s*17;isat=1e-7*(s+2);t=m.defaults['thermal_voltage']; supply=v+r*isat*math.expm1(v/t)
        el=[{'type':'V','a':'in','b':'0','value':supply},{'type':'R','a':'in','b':'out','value':r},{'type':'D','a':'out','b':'0','value':isat}]
        return {'elements':el},{'probe_v':v,'residual':0.}
    for f in ['D04-F03','D04-F04','D04-F05']:
        reg(f,'P09',nonlinear,atol=2e-8)
        reg(f,'P06',lambda m,s:({**({'steps':s+9} if 'steps' in m.defaults else {'max_iter':85+s}), 'tol':1e-12},{'probe_v':.025*math.log(2)}),atol=1e-8)
    reg('D14-F05','P06',lambda m,s:({'cells':22+s},{'capacitance_f':4*EPS*1e-4/.01,'flux_balance_c':0.}),atol=1e-17)
    reg('D14-F06','P05',lambda m,s:({'a':.06+s*.001},{'cutoff_hz':299792458/(2*(.06+s*.001))}))
    reg('D14-F07','P05',lambda m,s:({'a':.06+s*.001},{'frequency_hz':299792458/2*math.hypot(1/(.06+s*.001),50)}))
    reg('D14-F08','P05',lambda m,s:({'thickness':s*.02},{'transmission':math.exp(-2*s*.02)}))
    def plate(m: '_EDAAny',s: '_EDAAny',grid: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        o={'nx':2+s%5,'ny':2+s//5,'nz':2+s%3} if grid else {'height':.001+s*.0001};p=m.parameters(o);c=EPS*p['er']*p['width']*p['depth']/p['height']
        return o,{'capacitance_f':c,'stored_energy_j':.5*c*p['voltage']**2,'top_charge_c':c*p['voltage']}
    reg('D14-F13','P05',lambda m,s:plate(m,s,False),atol=1e-18);reg('D14-F13','P06',lambda m,s:plate(m,s,True),atol=1e-18)
    reg('D14-F13','P08',lambda m,s:({'voltage':-0.2*s},{'capacitance_f':4*EPS*.1,'stored_energy_j':.5*4*EPS*.1*(.2*s)**2}),atol=1e-18)
    reg('D14-F19','P05',lambda m,s:({'length':.05*s,'kappa':1.2},{'coupled_power':math.sin(1.2*.05*s)**2,'through_power':math.cos(1.2*.05*s)**2}))
    reg('D15-F04','P08',lambda m,s:({'ambient':310.+s},{'temperature_k':310+s+20*(1-1/math.e)}))
    reg('D15-F05','P05',lambda m,s:({'area':(s+20)*.001},{'resistance_k_w':1/(s+20)}))
    reg('D15-F06','P08',lambda m,s:({'surface':280.+s},{'heat_w':-20.+s}))
    reg('D15-F07','P08',lambda m,s:({'surface':280.+s},{'heat_w':5.670374419e-8*((280+s)**4-300**4)}))
    reg('D15-F10','P05',lambda m,s:({'radius':(60+s)*1e-6},{'pressure_drop_pa':8*.001*.01*1e-9/(math.pi*((60+s)*1e-6)**4)}))
    reg('D15-F12','P05',lambda m,s:({'area':.001*(s+20)},{'resistance_k_w':.0006/(.001*(s+20))}))
    reg('D15-F13','P08',lambda m,s:({'ambient':310.+s},{'junction_k':330.+s}))
    def electrothermal(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        i=.3+s*.025;theta=1+s*.06;power=i*i*10/(1-i*i*10*.01*theta)
        return {'i':i,'theta':theta},{'temperature_k':300+theta*power,'power_w':power}
    reg('D15-F19','P09',electrothermal)
    def tsv(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        r=(10+s)*1e-6;l=(100+s*2)*1e-6;a=math.pi*r*r
        return {'radius':r,'length':l},{'resistance_ohm':2e-8*l/a,'thermal_conductance_w_k':400*a/l}
    reg('D18-F21','P09',tsv,atol=1e-15)
    reg('D18-F20','P05',lambda m,s:({'width':(s+20)*1e-6},{'resistance_ohm':1.7e-8*.001/((s+20)*1e-12)}))
    reg('D18-F13','P05',lambda m,s:({'radius':.01+s*.001},{'strain':.001/(2*(.01+s*.001)),'arc_length_m':(.01+s*.001)*math.pi/2}))
    reg('D13-F01','P05',lambda m,s:({'length':(s+20)*.0001},{'resistance_ohm':2.*(s+20)}))
    reg('D13-F02','P05',lambda m,s:({'length':(s+20)*1e-6},{'resistance_ohm':2e-8*(s+20)*1e-6/(math.pi*1e-12)}))
    reg('D13-F03','P05',lambda m,s:({'area':(s+20)*1e-7},{'capacitance_f':4*EPS*(s+20)*1e-7/.0001}),atol=1e-19)
    reg('D13-F05','P08',lambda m,s:({'v2':s*.1},{'energy_j':.5*(1.+2*(s*.1)**2+.5*(1-s*.1)**2)}))
    reg('D13-F11','P08',lambda m,s:({'aggressor_step':-.1*s},{'victim_step_v':-.025*s}))
    reg('D13-F13','P05',lambda m,s:({'length':(s+20)*.05},{'reflection':1/3,'return_time_s':(s+20)*.1/2e8}),atol=1e-18)
    reg('D17-F13','P05',lambda m,s:({'area':(s+20)*1e-5},{'yield_fraction':math.exp(-(s+20)*.1)}))
    reg('D17-F15','P05',lambda m,s:({'area':(s+20)*1e-5},{'yield_fraction':(1+(s+20)*.05)**-2}))
    reg('D17-F16','P05',lambda m,s:({'length':(s+20)*1e-6},{'sigma':1/math.sqrt(s+20)}))


