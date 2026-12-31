"""Log-domain and scaled-ratio upgrades for extreme but finite model inputs."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time,threading
import numpy as np
import mpmath as mp
from scipy.special import expit
from ..spec import positive,nonnegative,require,result,clean
from ..models import MODELS
from .registry import error
from .kernels import KE
LOCK=threading.RLock()

def impact(a: '_EDAAny',b: '_EDAAny',field: '_EDAAny',particle_flux: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b);nonnegative(particle_flux=particle_flux);e=abs(field)
    if not e:return result(dict(ionization_coefficient_m=0.,generation_m3_s=0.))
    loga=math.log(a)-b/e
    return result(dict(ionization_coefficient_m=math.exp(loga),generation_m3_s=math.exp(loga+math.log(particle_flux)) if particle_flux else 0.))

def btbt(a: '_EDAAny',b: '_EDAAny',power: '_EDAAny',field: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(a=a,b=b);positive(power=power);e=abs(field)
    return result(dict(rate=math.exp(math.log(a)+power*math.log(e)-b/e) if a and e else 0.))

def mobility(mu_min: '_EDAAny',mu_max: '_EDAAny',n: '_EDAAny',nref: '_EDAAny',alpha: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mu_min=mu_min,mu_max=mu_max,nref=nref,alpha=alpha);nonnegative(n=n);require(mu_max>=mu_min,'mobility range')
    z=alpha*(math.log(n)-math.log(nref)) if n else -math.inf
    return result(dict(mobility_m2_vs=mu_min+(mu_max-mu_min)*float(expit(-z))))

def velocity(mu: '_EDAAny',field: '_EDAAny',vsat: '_EDAAny',beta: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mu=mu,vsat=vsat,beta=beta)
    if not field:return result(dict(velocity_m_s=0.))
    x=math.log(mu)+math.log(abs(field))-math.log(vsat)
    # Separate branches avoid subtraction of huge log terms in saturated regime.
    logv=math.log(vsat)-float(np.logaddexp(0.,-beta*x))/beta if x>=0 else math.log(mu)+math.log(abs(field))-float(np.logaddexp(0.,beta*x))/beta
    return result(dict(velocity_m_s=math.copysign(math.exp(logv),field)))

def bgn(doping: '_EDAAny',reference_density: '_EDAAny',coefficient: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(reference_density=reference_density);nonnegative(doping=doping,coefficient=coefficient)
    if doping<=reference_density:return result(dict(delta_gap_ev=0.))
    return result(dict(delta_gap_ev=coefficient*(math.log1p((doping-reference_density)/reference_density) if doping<2*reference_density else math.log(doping)-math.log(reference_density))))

def lifetime(tau0: '_EDAAny',damage_rate: '_EDAAny',dose: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(tau0=tau0);nonnegative(damage_rate=damage_rate,dose=dose)
    if not damage_rate or not dose:return result(dict(lifetime_s=tau0))
    return result(dict(lifetime_s=math.exp(-float(np.logaddexp(-math.log(tau0),math.log(damage_rate)+math.log(dose))))))

def budget(temperatures: '_EDAAny',durations: '_EDAAny',tref: '_EDAAny',ea: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(tref=tref,ea=ea);require(len(temperatures)==len(durations)>0,'schedule')
    from scipy.special import logsumexp
    ls=[]
    for t,dt in zip(temperatures,durations):
        positive(t=t);nonnegative(dt=dt)
        if dt:ls.append(math.log(dt)+ea/KE*(t-tref)/t/tref)
    return result(dict(equivalent_seconds=math.exp(float(logsumexp(ls))) if ls else 0.))

def fit_r(currents: '_EDAAny',voltages: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(currents)==len(voltages)<=10000,'sample bounds')
    i=np.array(currents);v=np.array(voltages);s=float(max(abs(i)));require(s>0,'zero current')
    q=i/s;b=float(max(abs(v)));require(b>0,'zero voltage')
    r=(b/s)*float(np.dot(q,v/b)/np.dot(q,q));require(r>0,'nonphysical resistance')
    residual=v-r*i;rmse=math.hypot(*residual)/math.sqrt(len(i))
    return result(dict(resistance_ohm=r,rmse_v=rmse))

def visco(young: '_EDAAny',viscosity: '_EDAAny',strain: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(young=young,viscosity=viscosity);nonnegative(time=time)
    val=math.copysign(math.exp(math.log(young)+math.log(abs(strain))-young*time/viscosity),strain) if strain else 0.
    return result(dict(stress_pa=val))

def creep(a: '_EDAAny',stress: '_EDAAny',n: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(a=a,stress=stress,time=time);positive(n=n)
    if not a or not stress:return result(dict(creep_rate_s=0.,creep_strain=0.))
    x=math.log(a)+n*math.log(stress)
    return result(dict(creep_rate_s=math.exp(x),creep_strain=math.exp(x+math.log(time)) if time else 0.))

def black(j: '_EDAAny',jref: '_EDAAny',t: '_EDAAny',tref: '_EDAAny',ea: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(j=j,jref=jref,t=t,tref=tref,ea=ea,n=n)
    return result(dict(lifetime_ratio=math.exp(n*(math.log(jref)-math.log(j))+ea/KE*(tref-t)/t/tref)))

def hci(coefficient: '_EDAAny',field_ratio: '_EDAAny',field_exp: '_EDAAny',time: '_EDAAny',time_exp: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(coefficient=coefficient,field_ratio=field_ratio,time=time);positive(field_exp=field_exp,time_exp=time_exp)
    return result(dict(degradation=math.exp(math.log(coefficient)+field_exp*math.log(field_ratio)+time_exp*math.log(time)) if coefficient and field_ratio and time else 0.))

def tddb(time: '_EDAAny',eta: '_EDAAny',beta: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(time=time);positive(eta=eta,beta=beta)
    if not time:return result(dict(failed_fraction=0.))
    x=beta*(math.log(time)-math.log(eta))
    return result(dict(failed_fraction=1. if x>7 else -math.expm1(-math.exp(x))))

def weibull(t: '_EDAAny',scale: '_EDAAny',shape: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(scale=scale,shape=shape);nonnegative(t=t)
    if not t:return result(dict(survival=1.))
    x=shape*(math.log(t)-math.log(scale))
    return result(dict(survival=0. if x>7 else math.exp(-math.exp(x))))

def mismatch(a: '_EDAAny',width: '_EDAAny',length: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(a=a);positive(width=width,length=length)
    return result(dict(sigma=math.exp(math.log(a)-.5*(math.log(width)+math.log(length))) if a else 0.))

def rdl(length: '_EDAAny',width: '_EDAAny',thickness: '_EDAAny',resistivity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length,width=width,thickness=thickness,resistivity=resistivity)
    return result(dict(resistance_ohm=math.exp(math.log(resistivity)+math.log(length)-math.log(width)-math.log(thickness))))

S={
'D01-F15':(impact,'generation_m3_s',dict(a=1e100,b=800.,field=1.,particle_flux=1e100),'Ionization log-product'),
'D01-F16':(btbt,'rate',dict(a=1e-100,b=0.,power=4.,field=1e100),'Kane-law log-domain'),
'D01-F19':(mobility,'mobility_m2_vs',dict(n=1e100,nref=1.,alpha=5.),'Bounded logistic mobility'),
'D01-F21':(velocity,'velocity_m_s',dict(mu=1e100,field=1e100,vsat=1.,beta=4.),'Stable saturated velocity'),
'D01-F23':(bgn,'delta_gap_ev',dict(doping=math.nextafter(1e23,math.inf),reference_density=1e23),'Near-reference log1p'),
'D01-F24':(lifetime,'lifetime_s',dict(tau0=1e-320,damage_rate=0.,dose=0.),'Scaled rate sum'),
'D02-F10':(budget,'equivalent_seconds',dict(temperatures=[1000.],durations=[1e-100],tref=100.,ea=7.5),'Log-sum-exp thermal budget'),
'D04-F25':(fit_r,'resistance_ohm',dict(currents=[1e-200,2e-200,3e-200],voltages=[2e-200,4e-200,6e-200]),'Equilibrated least squares'),
'D15-F16':(visco,'stress_pa',dict(young=1e100,viscosity=1e100,strain=1e100,time=800.),'Log-domain relaxation'),
'D15-F17':(creep,'creep_strain',dict(a=1e-100,stress=1e100,n=3.5,time=1e-100),'Log-domain creep'),
'D17-F01':(black,'lifetime_ratio',dict(j=1e100,jref=1.,n=4.,t=100.,tref=1000.,ea=8.),'Log-domain Black law'),
'D17-F04':(hci,'degradation',dict(coefficient=1e-100,field_ratio=1e100,field_exp=4.,time=1e-100,time_exp=1.),'Log-domain HCI aging'),
'D17-F05':(tddb,'failed_fraction',dict(time=1e-300,eta=1e100,beta=.1),'Stable Weibull cumulative hazard'),
'D17-F06':(weibull,'survival',dict(t=1e100,scale=1e-300,shape=.0001),'Stable Weibull log hazard'),
'D17-F16':(mismatch,'sigma',dict(a=1e-200,width=1e-200,length=1e-200),'Scaled geometry mismatch'),
'D18-F20':(rdl,'resistance_ohm',dict(resistivity=1e-200,length=1e-200,width=1e-200,thickness=1e-200),'Scaled conductor resistance'),
}
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    with LOCK,mp.workdps(90):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (float,int)}
        if fid=='D01-F15':v=a['a']*a['particle_flux']*mp.exp(-a['b']/abs(a['field'])) if a['field'] else 0
        elif fid=='D01-F16':v=a['a']*abs(a['field'])**a['power']*mp.exp(-a['b']/abs(a['field'])) if a['field'] else 0
        elif fid=='D01-F19':v=a['mu_min']+(a['mu_max']-a['mu_min'])/(1+(a['n']/a['nref'])**a['alpha'])
        elif fid=='D01-F21':v=a['mu']*a['field']/(1+abs(a['mu']*a['field']/a['vsat'])**a['beta'])**(1/a['beta'])
        elif fid=='D01-F23':v=a['coefficient']*mp.log(max(1,a['doping']/a['reference_density']))
        elif fid=='D01-F24':v=1/(1/a['tau0']+a['damage_rate']*a['dose'])
        elif fid=='D02-F10':v=mp.fsum(mp.mpf(d)*mp.exp(a['ea']/mp.mpf(KE)*(1/a['tref']-1/mp.mpf(t))) for t,d in zip(p['temperatures'],p['durations']))
        elif fid=='D04-F25':
            x=list(map(mp.mpf,p['currents']));y=list(map(mp.mpf,p['voltages']));v=mp.fdot(x,y)/mp.fdot(x,x)
        elif fid=='D15-F16':v=a['young']*a['strain']*mp.exp(-a['young']*a['time']/a['viscosity'])
        elif fid=='D15-F17':v=a['a']*a['stress']**a['n']*a['time']
        elif fid=='D17-F01':v=(a['jref']/a['j'])**a['n']*mp.exp(a['ea']/mp.mpf(KE)*(1/a['t']-1/a['tref']))
        elif fid=='D17-F04':v=a['coefficient']*a['field_ratio']**a['field_exp']*a['time']**a['time_exp']
        elif fid=='D17-F05':v=-mp.expm1(-(a['time']/a['eta'])**a['beta'])
        elif fid=='D17-F06':v=mp.exp(-(a['t']/a['scale'])**a['shape'])
        elif fid=='D17-F16':v=a['a']/mp.sqrt(a['width']*a['length'])
        elif fid=='D18-F20':v=a['resistivity']*a['length']/(a['width']*a['thickness'])
        else:raise KeyError(fid)
        return np.array([float(v)])
def check(fid: '_EDAAny',p: '_EDAAny',out: '_EDAAny') -> 'dict[str, _EDAAny]':
    m=out['metrics'];v=m[S[fid][1]]
    if fid=='D01-F19':ok=p['mu_min']<=v<=p['mu_max']
    elif fid=='D01-F21':ok=abs(v)<=p['vsat']*(1+1e-13) and (v==0 or np.sign(v)==np.sign(p['field']))
    elif fid=='D15-F16':ok=abs(v)<=abs(p['young']*p['strain'])*(1+1e-13) and (v==0 or np.sign(v)==np.sign(p['strain']))
    elif fid in ('D17-F05','D17-F06'):ok=0<=v<=1
    else:ok=v>=0
    return {'physical_range':bool(ok)}

def compare(fid: '_EDAAny',p: '_EDAAny'=None,*,include_output: 'bool'=True) -> '_EDAAny':
    model=MODELS[fid];fn,key,_,principle=S[fid];p=model.parameters(p);ref=reference(fid,p);rows=[];outputs={}
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=time.perf_counter();o=clean(f(**p));elapsed=time.perf_counter()-t
            err=error(np.array([o['metrics'][key]]),ref);grade=100*max(0,1-err);checks=check(fid,p,o)
            rows.append(dict(option=name,error=err,grade=grade,seconds=elapsed,checks=checks,eligible=grade>=95 and all(checks.values())));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,error=None,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:120]))
    c,u=rows;improved=u['eligible'] and (not c['eligible'] or c['error']>1e-14 and u['error']<c['error']*.5)
    selected='upgrade' if improved else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U036',principle=principle,comparison=rows,material_improvement=improved,selected=selected,scope=model.scope)
    if include_output:r['output']=outputs.get(selected)
    return clean(r)
