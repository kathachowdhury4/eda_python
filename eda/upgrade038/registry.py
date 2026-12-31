"""Independent references and material-improvement admissions for checkpoint 038."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time,itertools
from collections import Counter
import numpy as np
import mpmath as mp
from ..models import MODELS
from ..spec import clean,require
from ..upgrade036.registry import error
from . import numeric as k,geometry as g,discrete as d
N={
'D01-F17':(k.tat,'current_a_m2,occupancy',dict(capture=1e150,emission=1e150,barrier_ev=300.,distance=4.5e-9,mass_ratio=1.,traps_m2=1e150),'Log-rate trap kinetics'),
'D01-F20':(k.mobility,'mobility_m2_vs',dict(bulk=1e-320,acoustic=1e-320,roughness=1e-320),'Scaled Matthiessen resistances'),
'D01-F22':(k.ionized,'ionized_m3,ionized_fraction',dict(nd=1e150,fermi=20.),'Log-domain donor ionization'),
'D02-F01':(k.diffusion,'sigma_m,peak_m3',dict(d=1e-200,t=1e-200,dose=1e-150,span=1e-200),'Scaled Gaussian diffusion'),
'D02-F08':(k.oxidation,'thickness_m',dict(a=1e-200,b=1e-200,t=1e-200,x0=0.),'Incremental rationalized oxide growth'),
'D02-F09':(k.thin_oxide,'thickness_m',dict(a=1.,b=1.,enhancement=1000.,scale=.00001,initial=0.,time=1e-6),'Monotone inverse-growth quadrature'),
'D02-F13':(k.segreg,'c1,c2',dict(volume1=1e-320,volume2=1e-175,total_atoms=1e-150,partition=1e-150),'Wide-exponent interface mass conservation'),
'D02-F17':(k.cvd,'flux_m2_s,thickness_m',dict(k_surface=1e-320,k_mass=1e-320,bulk_concentration=1e150,time=1.,volume_per_molecule=1.),'Scaled series reaction rate'),
'D02-F21':(k.ion_etch,'depth_m',dict(chemical_rate=0.,ion_flux=1e-200,yield_atoms=1e-200,atomic_volume=1e150,time=1e150),'Exponent-balanced etch flux'),
'D12-F01':(k.dynamic,'power_w',dict(alpha=1e-200,c=1e-200,v=1e150,f=1e100),'Exponent-balanced switching power'),
'D12-F02':(k.short_power,'power_w',dict(peak_current=1e-200,voltage=1e-200,duration=1e150,rate=1e150),'Scaled pulse energy'),
'D12-F04':(k.gate_leak,'power_w',dict(a=1e150,b=800.,field=1.,area=1e150,voltage=1.),'Logarithmic Fowler–Nordheim product'),
'D13-F01':(k.sheet,'resistance_ohm',dict(sheet=1e-200,length=1e-200,width=1e-150),'Scaled sheet resistance'),
'D13-F02':(k.via,'resistance_ohm',dict(rho=1e-150,length=1e-150,radius=1e-200),'Scaled via resistance'),
'D13-F03':(k.capacitor,'capacitance_f',dict(er=1e-200,area=1e-200,gap=1e-150),'Scaled capacitance'),
'D13-F04':(k.fringe,'capacitance_f',dict(epsilon=1e-200,area=1e-200,gap=1e-150,perimeter=0.,edge_per_m=0.),'Scaled bulk and fringe capacitance'),
'D13-F09':(k.skin,'depth_m',dict(rho=1e-150,mu=1e-200,f=1e-200),'Square-root-domain skin depth'),
'D13-F10':(k.debye,'real,loss',dict(eps_static=1e150,eps_infinity=1.,tau=1e150,omega=1e150),'Reciprocal dielectric-loss branch'),
'D13-F11':(k.xtalk,'victim_step_v',dict(c_mutual=1e-200,c_ground=1e-150,aggressor_step=1e-200),'Wide-exponent charge division'),
'D13-F13':(k.tdr,'reflection,return_time_s',dict(z0=1e-150,load=1e-150,length=1e-150,velocity=1e150),'Scaled reflectometry'),
'D14-F11':(k.green,'green',dict(k=1e-100,distance=8e102,epsilon=1e-150),'Log-domain Green function'),
'D14-F14':(k.impedance,'resistance_ohm,reactance_ohm',dict(frequency=1e-200,mu=1e-200,conductivity=1e-150),'Scaled surface impedance'),
'D14-F15':(k.debye_hz,'real_epsilon,imag_epsilon',dict(es=1e150,einf=1.,tau=1e150,f=1e150),'Reciprocal Debye dielectric'),
'D15-F05':(k.contact,'resistance_k_w',dict(h=1e-200,area=1e-100),'Exponent-balanced thermal contact'),
'D15-F06':(k.convection,'heat_w',dict(h=1e-200,area=1e-200,surface=1e150,ambient=1.),'Scaled Newton cooling'),
'D15-F08':(k.conjugate,'heat_w,interface_k',dict(thickness=1e-150,k=1e-200,h=1e-200,area=1e-150,wall_temperature=1e150,fluid_temperature=1.),'Conductance-domain conjugate resistance'),
'D15-F12':(k.tim,'resistance_k_w',dict(thickness=1e-200,k=1e150,area=1e-150,contact_r_area=0.),'Scaled series TIM resistance'),
'D11-F02':(k.setup,'slack_ns',dict(period=1e100,arrival=1.,setup=1e100,uncertainty=0.),'Compensated setup slack'),
'D11-F03':(k.hold,'slack_ns',dict(arrival=1e100,hold=1.,uncertainty=1e100),'Compensated hold slack'),
'D17-F03':(k.bti,'delta_v',dict(coefficient=1e-150,time=1e150,exponent=3.),'Log-domain BTI aging'),
'D17-F19':(k.response_surface,'prediction',dict(x=[1e8+i for i in range(10)],y=[i*i for i in range(10)],query=1e8+4.5),'Centered scaled polynomial regression'),
}
D={
'D06-F06':(d.crossbar,dict(requests=[0]*128,outputs=128,cycles=10000),'Output-indexed contention schedule'),
'D06-F10':(d.credits,dict(credits=1,latency=10000,flits=10000,cycles=100000),'Closed-form periodic credit schedule'),
'D08-F09':(d.pins,dict(signals={f's{i}':[f'P{j}' for j in range(350)] for i in range(350)}),'Sparse augmenting matching'),
'D14-F10':(d.tlm,dict(cells=10000,steps=10000,source=0),'Exact cyclic pulse propagation'),
'D16-F03':(d.stimulus,dict(width=16,weight=8,count=10,seed=7),'Without-replacement combinadic rank sampling'),
'D16-F20':(d.lvs,dict(types_a=['N']*8,types_b=['N']*8,edges_a=[[i,i+1,'R'] for i in range(7)],edges_b=[[i,(i+1)%8,'R'] for i in range(8)]),'Degree-refined graph isomorphism'),
'D18-F02':(g.polygon_boolean,dict(a=[[i,i,i+2,i+2] for i in range(40)],b=[[i+.5,i+.25,i+2.5,i+2.25] for i in range(40)],operation='xor'),'Difference-array planar Boolean'),
'D18-F04':(g.csg,dict(size_a=[.004,.003,.002],size_b=[.002,.004,.001],offset=[.001,-.001,.0005],operation='difference'),'Indexed orthogonal solid CSG'),
'D18-F05':(g.extrude,dict(width=.01,depth=.03,height=.004),'Analytic rectangular extrusion mesh'),
'D18-F06':(g.tessellate,dict(radius=.001,height=.005,tolerance=.000002),'Chord-bounded cylinder sweep'),
'D18-F12':(g.bvh,dict(boxes=[[i,0,0,i+2,1,1] for i in range(2000)],query=[0.,0.,0.,2000.,2.,2.]),'Vectorized exact AABB overlap'),
'D18-F15':(g.barrel,dict(drill=.0002,plating=.000000001,length=.002),'Analytic annular via sweep'),
}
def observe(out: '_EDAAny',key: '_EDAAny') -> '_EDAAny':return np.asarray([out['metrics'][x] for x in key.split(',')],float)
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    with mp.workdps(125):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        if fid=='D01-F17':
            t=mp.exp(-2*a['distance']*mp.sqrt(2*a['mass_ratio']*mp.mpf(k.M0)*mp.mpf(k.Q)*a['barrier_ev'])/mp.mpf(k.HBAR));occ=a['capture']*t/(a['capture']*t+a['emission']);z=[mp.mpf(k.Q)*a['traps_m2']*a['emission']*occ,occ]
        elif fid=='D01-F20':z=[1/(1/a['bulk']+1/a['acoustic']+1/a['roughness'])]
        elif fid=='D01-F22':
            f=1/(1+a['degeneracy']*mp.exp((a['fermi']-a['donor_energy'])/(mp.mpf(k.KB_EV)*a['temperature'])));z=[a['nd']*f,f]
        elif fid=='D02-F01':
            s=mp.sqrt(2*a['d']*a['t']);z=[s,a['dose']/(mp.sqrt(2*mp.pi)*s)]
        elif fid=='D02-F08':
            c=a['b']*a['t']+a['x0']**2+a['a']*a['x0'];z=[(mp.sqrt(a['a']**2+4*c)-a['a'])/2]
        elif fid=='D02-F09':
            x=a['initial'];A=a['a'];B=a['b'];T=a['time'];E=a['enhancement'];s=a['scale']
            if E==0:z=[(mp.sqrt((A+2*x)**2+4*B*T)-A)/2]
            else:
                # Independent adaptive quadrature on physical depth with bracketed root.
                from scipy.integrate import quad
                from scipy.optimize import brentq
                aa,bb,ee,ss,xx,tt=map(float,(A,B,E,s,x,T));upper=bb*(1+ee)*tt/(aa+2*xx)
                if tt==0:z=[xx]
                else:
                    def fun(v: '_EDAAny') -> '_EDAAny':return quad(lambda u:(aa+2*(xx+u))/(bb*(1+ee*math.exp(-(xx+u)/ss))),0,v,epsabs=1e-14,epsrel=1e-10)[0]-tt
                    z=[xx+brentq(fun,0,upper,xtol=1e-30,rtol=1e-12)]
        elif fid=='D02-F13':
            c=a['total_atoms']/(a['volume1']+a['partition']*a['volume2']);z=[c,c*a['partition']]
        elif fid=='D02-F17':
            f=a['bulk_concentration']/(1/a['k_surface']+1/a['k_mass']);z=[f,f*a['time']*a['volume_per_molecule']]
        elif fid=='D02-F21':z=[(a['chemical_rate']+a['ion_flux']*a['yield_atoms']*a['atomic_volume'])*a['time']]
        elif fid=='D12-F01':z=[a['alpha']*a['c']*a['v']**2*a['f']]
        elif fid=='D12-F02':z=[a['peak_current']*a['voltage']*a['duration']*a['rate']/2]
        elif fid=='D12-F04':z=[a['a']*a['area']*a['voltage']*a['field']**2*mp.exp(-a['b']/a['field']) if a['field'] else 0]
        elif fid=='D13-F01':z=[a['sheet']*a['length']/a['width']]
        elif fid=='D13-F02':z=[a['rho']*a['length']/(mp.pi*a['radius']**2)]
        elif fid=='D13-F03':z=[mp.mpf(k.EPS0)*a['er']*a['area']/a['gap']]
        elif fid=='D13-F04':z=[a['epsilon']*a['area']/a['gap']+a['perimeter']*a['edge_per_m']]
        elif fid=='D13-F09':z=[mp.sqrt(a['rho']/(mp.pi*a['f']*a['mu']))]
        elif fid=='D13-F10':
            v=a['eps_infinity']+(a['eps_static']-a['eps_infinity'])/(1+1j*a['tau']*a['omega']);z=[v.real,-v.imag]
        elif fid=='D13-F11':z=[a['aggressor_step']*a['c_mutual']/(a['c_ground']+a['c_mutual'])]
        elif fid=='D13-F13':z=[(a['load']-a['z0'])/(a['load']+a['z0']),2*a['length']/a['velocity']]
        elif fid=='D14-F11':z=[mp.exp(-a['k']*a['distance'])/(2*a['epsilon']*a['k'])]
        elif fid=='D14-F14':
            r=mp.sqrt(mp.pi*a['frequency']*a['mu']/a['conductivity']);z=[r,r]
        elif fid=='D14-F15':
            v=a['einf']+(a['es']-a['einf'])/(1+2j*mp.pi*a['f']*a['tau']);z=[v.real,v.imag]
        elif fid=='D15-F05':z=[1/(a['h']*a['area'])]
        elif fid=='D15-F06':z=[a['h']*a['area']*(a['surface']-a['ambient'])]
        elif fid=='D15-F08':
            q=(a['wall_temperature']-a['fluid_temperature'])/(a['thickness']/(a['k']*a['area'])+1/(a['h']*a['area']));z=[q,a['fluid_temperature']+q/(a['h']*a['area'])]
        elif fid=='D15-F12':z=[(a['thickness']/a['k']+a['contact_r_area'])/a['area']]
        elif fid=='D11-F02':z=[mp.fsum([a['period'],-a['arrival'],-a['setup'],-a['uncertainty']])]
        elif fid=='D11-F03':z=[mp.fsum([a['arrival'],-a['hold'],-a['uncertainty']])]
        elif fid=='D17-F03':z=[a['coefficient']*a['time']**a['exponent']]
        elif fid=='D17-F19':
            A=mp.matrix([[1,x,mp.mpf(x)**2] for x in p['x']]);y=mp.matrix(p['y']);w,_=mp.qr_solve(A,y);z=[w[0]+w[1]*a['query']+w[2]*a['query']**2]
        else:raise KeyError(fid)
        return np.array([float(x) for x in z])
def checks(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'dict[str, _EDAAny]':
    m=o['metrics'];v=observe(o,N[fid][1]);ok=np.isfinite(v).all()
    if fid in ('D01-F17','D01-F22'):ok &= 0<=v[1]<=1 and v[0]>=0
    elif fid=='D02-F13':ok &= math.isclose(m['c1']*p['volume1']+m['c2']*p['volume2'],p['total_atoms'],rel_tol=1e-9,abs_tol=1e-300)
    elif fid=='D02-F01':ok &= len(o['series']['concentration_m3'])==p['n'] and min(o['series']['concentration_m3'])>=0
    elif fid in ('D11-F02','D11-F03'):ok &= m['passes']==(v[0]>=0)
    elif fid=='D13-F13':ok &= abs(v[0])<=1 and v[1]>=0
    elif fid=='D14-F15':ok &= v[0]>0 and v[1]<=0
    elif fid=='D15-F08':ok &= min(p['wall_temperature'],p['fluid_temperature'])<=m['interface_k']<=max(p['wall_temperature'],p['fluid_temperature'])
    elif fid=='D15-F06':ok &= v[0]*(p['surface']-p['ambient'])>=0
    elif fid=='D17-F19':ok &= m['rmse']>=0
    else:ok &= np.all(v>=0) if fid!='D13-F11' else v[0]*p['aggressor_step']>=0
    return {'physical_and_contract_invariants':bool(ok)}
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D06-F06':
        pending=list(range(len(p['requests'])));grants=[]
        for t in range(p['cycles']):
            if not pending:break
            for out in range(p['outputs']):
                ids=[i for i in pending if p['requests'][i]==out]
                if ids:i=min(ids);pending.remove(i);grants.append([t,i,out])
        return o['grants']==grants and m['grants']==len(grants) and m['completed']==(not pending)
    if fid=='D06-F10':
        # Independent service-time recurrence.
        sent=[]
        for i in range(p['flits']):
            t=max((sent[-1]+1 if sent else 0),sent[i-p['credits']]+p['latency'] if i>=p['credits'] else 0)
            if t>=p['cycles']:break
            sent.append(t)
        complete=len(sent)==p['flits'];return m['sent']==len(sent) and m['completed']==complete and m['stalled_cycles']==(sent[-1]+1 if complete else p['cycles'])-len(sent)
    if fid=='D08-F09':
        q=o['mapping'];return set(q)==set(p['signals']) and len(set(q.values()))==len(q)==m['assigned'] and all(v in p['signals'][s] for s,v in q.items())
    if fid=='D14-F10':
        v=o['voltage'];i=(p['source']+p['steps'])%p['cells'];return len(v)==p['cells'] and v[i]==1 and sum(x*x for x in v)==m['energy']==1 and m['peak_cell']==i
    if fid=='D16-F03':
        v=o['vectors'];return len(v)==len(set(v))==p['count']==m['valid']==m['unique'] and all(type(x)is int and 0<=x<2**p['width'] and x.bit_count()==p['weight'] for x in v)
    if fid=='D16-F20':
        n=len(p['types_a']);B=Counter((min(i,j),max(i,j),t) for i,j,t in p['edges_b'])
        def valid(q: '_EDAAny') -> '_EDAAny':return all(p['types_a'][i]==p['types_b'][q[i]] for i in range(n)) and Counter((min(q[i],q[j]),max(q[i],q[j]),t) for i,j,t in p['edges_a'])==B
        if m['equivalent']:return sorted(o['mapping'])==list(range(n)) and valid(o['mapping'])
        return not any(valid(q) for q in itertools.permutations(range(n)))
    if fid=='D18-F02':
        a,b=p['a'],p['b'];xs=sorted({x for r in a+b for x in (r[0],r[2])});ys=sorted({y for r in a+b for y in (r[1],r[3])});expected=[]
        for x,X in zip(xs,xs[1:]):
            for y,Y in zip(ys,ys[1:]):
                A=any(r[0]<=x and X<=r[2] and r[1]<=y and Y<=r[3] for r in a);B=any(r[0]<=x and X<=r[2] and r[1]<=y and Y<=r[3] for r in b)
                if {'union':A or B,'intersection':A and B,'difference':A and not B,'xor':A!=B}[p['operation']]:expected.append([x,y,X,Y])
        return expected==o['rectangles'] and m['tiles']==len(expected) and math.isclose(m['area'],math.fsum((X-x)*(Y-y) for x,y,X,Y in expected),rel_tol=1e-12)
    if fid=='D18-F12':
        q=p['query'];ids=[i for i,b in enumerate(p['boxes']) if all(b[j]<=q[j+3] and q[j]<=b[j+3] for j in range(3))]
        return ids==o['indices'] and m['matches']==len(ids)
    if fid=='D18-F04':
        a,b,x=p['size_a'],p['size_b'],p['offset'];intersection=math.prod(max(0,min(a[i],x[i]+b[i])-max(0,x[i])) for i in range(3));v={'union':math.prod(a)+math.prod(b)-intersection,'intersection':intersection,'difference':math.prod(a)-intersection}[p['operation']]
    elif fid=='D18-F05':v=p['width']*p['depth']*p['height']
    elif fid=='D18-F06':v=math.pi*p['radius']**2*p['height']
    elif fid=='D18-F15':v=math.pi*p['plating']*(p['drill']+p['plating'])*p['length']
    else:raise KeyError(fid)
    # Validate actual tessellated geometric volume, independent of mesh indexing:
    # native CAD duplicates face vertices. Candidate meshes also undergo manifold test below.
    geo=o['geometry'];V=np.asarray(geo['vertices_m']);F=np.asarray(geo['surface_triangles']);W=V-V[0];a,b,c=W[F[:,0]],W[F[:,1]],W[F[:,2]]
    vol=abs(math.fsum(np.einsum('ij,ij->i',a,np.cross(b,c)))/6)
    return math.isclose(m['volume_m3'],v,rel_tol=1e-6) and math.isclose(vol,v,rel_tol=.05)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);entries=N if fid in N else D;fn=entries[fid][0];r=[];outputs={}
    ref=reference(fid,p) if fid in N else None
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            times=[]
            for _ in range(3):
                t=time.perf_counter();o=clean(f(**p));times.append(time.perf_counter()-t)
            if fid in N:err=error(observe(o,N[fid][1]),ref);ch=checks(fid,p,o)
            else:
                ok=certify(fid,p,o)
                if name=='upgrade' and fid in ('D18-F04','D18-F05','D18-F06','D18-F15'):ok=ok and g.mesh_checks(o,o['metrics']['volume_m3'])
                ch={'exact_independent_verification':bool(ok)};err=0. if ok else 1.
            grade=100*max(0.,1-err);r.append(dict(option=name,grade=grade,error=err,eligible=grade>=95 and all(ch.values()),checks=ch,seconds=float(np.median(times))));outputs[name]=o
        except Exception as e:r.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=r;improved=u['eligible'] and (not c['eligible'] or (c['error']>1e-14 and u['error']<c['error']*.5) or u['seconds']*2<c['seconds'])
    pick='upgrade' if improved else 'core' if c['eligible'] else None
    ret=dict(family_id=fid,upgrade_id=fid+'-U038',principle=entries[fid][-1],comparison=r,material_improvement=improved,selected=pick,scope=model.scope)
    if include_output:ret['output']=outputs.get(pick)
    return ret
