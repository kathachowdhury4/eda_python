"""Synthetic automotive research fixtures: no road-ready controller, target ECU or AUTOSAR certification."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,json
from pathlib import Path
from .workflow031 import finite,seal
from .spec import require
def cell_pack(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'cells','current_a','dt_s','ambient_k','balance_threshold','balance_current_a'},'Pack schema')
    cells=s['cells'];I=s['current_a'];dt=s['dt_s'];T0=s['ambient_k'];th=s['balance_threshold'];ib=s['balance_current_a']
    require(isinstance(cells,list) and 1<=len(cells)<=512 and isinstance(I,list) and 1<=len(I)<=100000 and len(cells)*len(I)<=1000000 and all(finite(x) for x in I+[dt,T0,th,ib]) and dt>0 and T0>0 and 0<=th<=1 and ib>=0,'Pack bounds')
    state=[];Q=[];params=[]
    for c in cells:
      require(set(c)=={'capacity_ah','soc','temperature_k','r_ref_ohm','r_temp_per_k','thermal_capacity_j_k','heat_transfer_w_k','ocv_empty_v','ocv_full_v'} and all(finite(x) for x in c.values()),'Cell contract')
      q=c['capacity_ah']*3600;z=c['soc'];T=c['temperature_k'];r=c['r_ref_ohm'];C=c['thermal_capacity_j_k'];h=c['heat_transfer_w_k']
      require(q>0 and 0<=z<=1 and T>0 and r>0 and C>0 and h>0 and 0<c['ocv_empty_v']<c['ocv_full_v'],'Cell bounds')
      state.append([z,T]);Q.append(q);params.append((r,c['r_temp_per_k'],C,h,c['ocv_empty_v'],c['ocv_full_v']))
    initial=[x[0] for x in state];charges=[0.]*len(cells);history=[]
    for i in I:
      lo=min(x[0] for x in state);voltage=0.;power=0.;balance=[];res=0.
      for j,((z,T),q,(r,alpha,C,h,a,b)) in enumerate(zip(state,Q,params)):
        bleed=ib if z-lo>th else 0.;cur=i+bleed;R=r*(1+alpha*(T-T0));require(R>0,'Resistance outside model domain')
        zn=z-cur*dt/q;require(0<=zn<=1,'Cell SOC outside model domain')
        V=a+(b-a)*zn-cur*R;require(V>0,'Terminal voltage outside domain');heat=cur*cur*R+bleed*V
        e=-math.expm1(-h*dt/C);Tn=T+(T0+heat/h-T)*e;require(Tn>0 and math.isfinite(Tn),'Thermal model domain')
        state[j]=[zn,Tn];charges[j]+=cur*dt;voltage+=V;power+=heat;balance.append(bleed);res=max(res,abs(q*(initial[j]-zn)-charges[j]))
      history.append(dict(soc=[x[0] for x in state],temperature_k=[x[1] for x in state],pack_voltage_v=voltage,heat_w=power,balance_current_a=balance,charge_residual_c=res))
    return dict(scope='series cells, frozen per-step resistance and exact lumped thermal updates, synthetic bleed; no calibrated pack or safety controller',history=history)
def capacity_estimator(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'current_a','soc','dt_s','rated_ah'},'Capacity calibration schema')
    i=s['current_a'];z=s['soc'];dt=s['dt_s'];rated=s['rated_ah'];require(isinstance(i,list) and isinstance(z,list) and 2<=len(i)<=100000 and len(z)==len(i)+1 and all(finite(x) for x in i+z+[dt,rated]) and dt>0 and rated>0 and all(0<=x<=1 for x in z),'Estimator bounds')
    d=[z[j]-z[j+1] for j in range(len(i))];den=sum(x*x for x in d);require(den>1e-12,'Insufficient SOC excitation')
    q=sum(x*y*dt for x,y in zip(d,i))/den;require(q>0,'Nonpositive capacity fit')
    residual=math.sqrt(sum((x*q-y*dt)**2 for x,y in zip(d,i))/len(i))
    return dict(capacity_ah=q/3600,soh=q/(3600*rated),charge_rms_residual_c=residual,scope='least-squares capacity from independent measured SOC and current, not online electrochemical observer')
def periodic(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'horizon_ticks','tasks'},'Schedule schema')
    H=s['horizon_ticks'];ts=s['tasks'];require(type(H)is int and 1<=H<=100000 and isinstance(ts,list) and 1<=len(ts)<=256,'Schedule bounds')
    names=set()
    for t in ts:
      require(set(t)=={'name','period','deadline','cost','priority','phase'} and type(t['name'])is str and t['name'].isidentifier() and t['name'] not in names and all(type(t[k])is int for k in ('period','deadline','cost','priority','phase')) and 0<t['cost']<=t['deadline']<=t['period'] and 0<=t['phase']<t['period'] and t['priority']>=0,'Task contract');names.add(t['name'])
    import heapq
    queue=[];trace=[];done=[];miss=[];serial=0
    for tick in range(H):
      for t in ts:
       if tick>=t['phase'] and (tick-t['phase'])%t['period']==0:
        serial+=1;heapq.heappush(queue,(t['priority'],serial,tick,tick+t['deadline'],t['cost'],t['name']))
      if not queue:continue
      p,k,start,deadline,left,n=heapq.heappop(queue);trace.append((tick,n,start));left-=1
      if left:heapq.heappush(queue,(p,k,start,deadline,left,n))
      else:
       d=dict(name=n,release=start,finish=tick+1,deadline=deadline,met=tick+1<=deadline);done.append(d)
       if not d['met']:miss.append(d)
    for p,k,start,deadline,left,n in queue:
      if deadline<=H:miss.append(dict(name=n,release=start,finish=None,deadline=deadline,met=False))
    return dict(scope='single-core preemptive fixed-priority synthetic tick scheduler',trace=trace,completed=done,misses=miss,pending=len(queue))
def rte(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'release','profile','signals','runnables','horizon_ticks'},'RTE contract')
    require(s['profile'] in ('Classic','Adaptive') and type(s['release'])is str and s['release'] in ('research-v1','research-v2'),'Internal project version only')
    sig=s['signals'];runs=s['runnables'];H=s['horizon_ticks'];require(isinstance(sig,dict) and 1<=len(sig)<=256 and all(type(k)is str and k.isidentifier() and finite(v) for k,v in sig.items()) and isinstance(runs,list) and 1<=len(runs)<=256 and type(H)is int and 1<=H<=10000,'RTE bounds')
    names=set();writers=set()
    for r in runs:
      require(set(r)=={'name','period','input','output','gain','offset'} and type(r['name'])is str and r['name'].isidentifier() and r['name'] not in names and r['input'] in sig and r['output'] in sig and r['output'] not in writers and type(r['period'])is int and r['period']>0 and all(finite(r[k]) for k in ('gain','offset')),'Runnable contract')
      names.add(r['name']);writers.add(r['output'])
    state=dict(sig);hist=[]
    for tick in range(H):
      nexts={r['output']:r['gain']*state[r['input']]+r['offset'] for r in runs if tick%r['period']==0}
      require(all(finite(x) for x in nexts.values()),'Nonfinite signal');state.update(nexts);hist.append(dict(tick=tick,signals=dict(state)))
    return dict(profile=s['profile'],release=s['release'],scope='versioned internal RTE-like sampled signal graph, synchronous snapshot, not AUTOSAR conformance',history=hist)
def network(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'protocol','nominal_bps','data_bps','frames','retry_limit'},'Network fixture schema')
    prot=s['protocol'];n=s['nominal_bps'];d=s['data_bps'];fs=s['frames'];retry=s['retry_limit']
    require(prot in ('CAN-FD abstract','LIN abstract','Ethernet abstract') and all(finite(x) and x>0 for x in (n,d)) and isinstance(fs,list) and 1<=len(fs)<=10000 and type(retry)is int and 0<=retry<=16,'Network bounds')
    out=[];t=0.
    for f in fs:
      require(set(f)=={'release_s','header_bits','data_bits','errors','jitter_s'} and finite(f['release_s']) and f['release_s']>=0 and type(f['header_bits'])is int and f['header_bits']>0 and type(f['data_bits'])is int and f['data_bits']>=0 and type(f['errors'])is int and f['errors']>=0 and finite(f['jitter_s']) and f['jitter_s']>=0,'Frame schema')
      rate=d if prot=='CAN-FD abstract' else n;duration=f['header_bits']/n+f['data_bits']/rate;attempts=min(f['errors']+1,retry+1);start=max(t,f['release_s']+f['jitter_s']);t=start+attempts*duration;out.append(dict(start_s=start,finish_s=t,attempts=attempts,delivered=f['errors']<=retry,response_s=t-f['release_s']))
    return dict(scope='serialized abstract frame budget, deterministic error and jitter injection; no bit encoding, bus arbitration or standard conformance',protocol=prot,frames=out)
def scenario(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'dt_s','steps','initial_speed_m_s','target_speed_m_s','mass_kg','gain_n_per_m_s','drag_n_per_m_s','max_force_n','dropout'},'Scenario schema')
    dt,N,v,ref,m,k,b,F,drop=(s[x] for x in ('dt_s','steps','initial_speed_m_s','target_speed_m_s','mass_kg','gain_n_per_m_s','drag_n_per_m_s','max_force_n','dropout'))
    require(all(finite(x) for x in (dt,v,ref,m,k,b,F)) and dt>0 and min(v,ref,b)>=0 and min(m,k,F)>0 and type(N)is int and 1<=N<=100000 and isinstance(drop,list) and all(type(x)is int and 0<=x<N for x in drop),'Synthetic scenario bounds')
    hist=[];lost=set(drop);x=0.;mode='ACTIVE'
    for j in range(N):
      mode='INHIBITED' if j in lost else ('HOLD' if abs(ref-v)<1e-9 else 'ACTIVE')
      f=0. if mode=='INHIBITED' else max(-F,min(F,k*(ref-v)))
      if b>0:
       a=-math.expm1(-b*dt/m);vn=v+(f/b-v)*a;dx=f/b*dt+(v-f/b)*a*m/b
      else:vn=v+f*dt/m;dx=v*dt+.5*f/m*dt**2
      require(vn>=0,'Reverse velocity outside fixture');v=vn;x+=dx;hist.append(dict(t=(j+1)*dt,speed_m_s=v,position_m=x,force_n=f,mode=mode))
    return dict(scope='synthetic sampled longitudinal point-mass plant, no road safety claim',history=hist)
@_eda_instrument("brd_vehicle032.execute")
def execute(s: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(set(s)=={'analysis','controls'} and s['analysis'] in ('pack','capacity','periodic','rte','network','scenario','diagnostics'),'Automotive fixture')
    r={'pack':cell_pack,'capacity':capacity_estimator,'periodic':periodic,'rte':rte,'network':network,'scenario':scenario,'diagnostics':diagnostics}[s['analysis']](s['controls'])
    d=Path(dest);d.mkdir(parents=True,exist_ok=False);(d/'project.json').write_text(json.dumps(s,indent=2));(d/'results.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
def diagnostics(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'codes','samples'},'Diagnostic configuration')
    codes=s['codes'];samples=s['samples'];require(isinstance(codes,dict) and 1<=len(codes)<=256 and all(type(k)is str and k.isidentifier() and type(v)is int and 1<=v<=10000 for k,v in codes.items()) and isinstance(samples,list) and 1<=len(samples)<=100000,'Diagnostic bounds')
    counts={k:0 for k in codes};latched=set();hist=[]
    for x in samples:
      require(set(x)=={'active','clear'} and isinstance(x['active'],list) and set(x['active'])<=set(codes) and type(x['clear'])is bool,'Diagnostic sample')
      if x['clear']:latched.clear();counts={k:0 for k in codes}
      for k in codes:
       counts[k]=counts[k]+1 if k in x['active'] else 0
       if counts[k]>=codes[k]:latched.add(k)
      hist.append(sorted(latched))
    return dict(scope='synthetic configured debounced DTC latching and explicit clear, no UDS protocol',history=hist)
