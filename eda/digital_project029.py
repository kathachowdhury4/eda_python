"""Hierarchical JSON combinational RTL, four-state timed gate simulation, synthesis and STA.
Explicit structural ports/gates only; no Verilog language or foundry signoff.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,json,hashlib,heapq,itertools,math
from pathlib import Path
from .spec import require
from .digital import order,truth,eval_net,GATES
from .logic_advanced import share,logic4,scan

def name(x: '_EDAAny') -> '_EDAAny':return type(x) is str and x.isidentifier() and len(x)<=32
def elaborate(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'top','modules'} and isinstance(spec['modules'],dict) and 1<=len(spec['modules'])<=64 and spec['top'] in spec['modules'],'Hierarchy schema')
    mods=spec['modules'];gates=[];counter=0
    for mk,m in mods.items():
        require(name(mk) and isinstance(m,dict) and set(m)=={'inputs','outputs','gates','instances'},'Module schema')
        require(all(isinstance(m[k],list) for k in ('inputs','outputs','gates','instances')) and all(name(x) for x in m['inputs']+m['outputs']) and len(set(m['inputs']+m['outputs']))==len(m['inputs']+m['outputs']),'Unique ports')
        require(len(m['inputs'])>=1 and len(m['outputs'])>=1,'Nonempty ports')
    def build(mk: '_EDAAny',ports: '_EDAAny',stack: '_EDAAny') -> None:
        nonlocal counter
        require(mk not in stack and len(stack)<16,'Recursive or deep hierarchy');m=mods[mk]
        local=dict(ports);decl=set(m['inputs'])|set(m['outputs']);drivers=set()
        for gate in m['gates']:
            require(isinstance(gate,dict) and set(gate)=={'id','op','args'} and name(gate['id']) and gate['op'] in GATES and isinstance(gate['args'],list) and all(name(x) for x in gate['args']),'Structural gate')
            k=gate['id'];require(k not in drivers and k not in m['inputs'],'Multiple drivers');drivers.add(k);decl.add(k)
        instnames=set()
        for ins in m['instances']:
            require(isinstance(ins,dict) and set(ins)=={'name','module','connections'} and name(ins['name']) and ins['name'] not in instnames and ins['module'] in mods,'Instance schema');instnames.add(ins['name']);child=mods[ins['module']]
            con=ins['connections'];require(isinstance(con,dict) and set(con)==set(child['inputs']+child['outputs']) and all(name(x) for x in con.values()),'Exact instance port map')
            for k in child['outputs']:
                w=con[k];require(w not in drivers and w not in m['inputs'],'Multiple drivers');drivers.add(w);decl.add(w)
        require(set(m['outputs'])<=drivers,'Undriven output')
        for n in sorted(decl):
            if n not in local:
                counter+=1;local[n]=f'_internal_{counter}'
        for g in m['gates']:
            require(set(g['args'])<=decl,'Unknown local wire');gates.append(dict(id=local[g['id']],op=g['op'],args=[local[x] for x in g['args']]));require(len(gates)<=256,'Flattened gate budget')
        for ins in m['instances']:
            require(set(ins['connections'].values())<=decl,'Unknown instance wire')
            build(ins['module'],{k:local[v] for k,v in ins['connections'].items()},stack+[mk])
    top=mods[spec['top']];ports=top['inputs']+top['outputs'];require(not any(x.startswith('_internal_') for x in ports),'Reserved generated net prefix')
    build(spec['top'],{x:x for x in ports},[])
    net=dict(inputs=top['inputs'],outputs=top['outputs'],gates=gates);order(net);return net

def equivalence(left: '_EDAAny',right: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(left['inputs']==right['inputs'] and left['outputs']==right['outputs'],'Exact port correspondence');a,b=order(left),order(right)
    total=0
    for bits in itertools.product((0,1),repeat=len(left['inputs'])):
        total+=1;v=dict(zip(left['inputs'],bits));x=eval_net(left,v,sequence=a);y=eval_net(right,v,sequence=b)
        if x!=y:return dict(equivalent=False,checked_vectors=total,counterexample=dict(inputs=v,left=x,right=y))
    return dict(equivalent=True,checked_vectors=total,counterexample=None)

def timing(net: '_EDAAny',corners: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net);require(isinstance(corners,dict) and 1<=len(corners)<=32,'Timing corners');out={}
    for label,c in corners.items():
        require(name(label) and isinstance(c,dict) and set(c)=={'delays_ns','period_ns','setup_ns','hold_ns','uncertainty_ns'},'Timing corner schema')
        delays=c['delays_ns'];require(isinstance(delays,dict) and set(delays)=={g['op'] for g in seq},'Gate delay coverage')
        for k,v in delays.items():require(isinstance(v,list) and len(v)==2 and all(type(x) in (int,float) and math.isfinite(x) and x>=0 for x in v) and v[0]<=v[1],'Early/late delay')
        for k in ('period_ns','setup_ns','hold_ns','uncertainty_ns'):require(type(c[k]) in (float,int) and math.isfinite(c[k]) and c[k]>=0,'Timing constraint')
        require(c['period_ns']>0,'Clock period')
        earliest={x:0. for x in net['inputs']};latest=earliest.copy();paths={x:[x] for x in net['inputs']}
        for g in seq:
            name_=g['id'];a,b=delays[g['op']];earliest[name_]=min(earliest[x] for x in g['args'])+a;pred=max(g['args'],key=lambda x:latest[x]);latest[name_]=latest[pred]+b;paths[name_]=paths[pred]+[name_]
        out[label]={o:dict(early_ns=earliest[o],late_ns=latest[o],setup_slack_ns=c['period_ns']-latest[o]-c['setup_ns']-c['uncertainty_ns'],hold_slack_ns=earliest[o]-c['hold_ns']-c['uncertainty_ns'],critical_path=paths[o]) for o in net['outputs']}
    return out

def timed_simulation(net: '_EDAAny',transitions: '_EDAAny',delays: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net);require(isinstance(delays,dict) and set(delays)=={g['op'] for g in seq} and all(type(v) is int and 1<=v<=1000000 for v in delays.values()),'Integer positive gate delay ticks')
    require(isinstance(transitions,list) and 1<=len(transitions)<=10000,'Transition budget');prev=-1;queue=[];serial=0
    for t in transitions:
        require(isinstance(t,dict) and set(t)=={'tick','inputs'} and type(t['tick']) is int and prev<t['tick']<=10**12 and isinstance(t['inputs'],dict) and set(t['inputs'])==set(net['inputs']) and all(x in ('0','1','X','Z') for x in t['inputs'].values()),'Monotonic full input vectors')
        prev=t['tick']
        for k,v in t['inputs'].items():heapq.heappush(queue,(prev,serial,k,v,0));serial+=1
    require(transitions[0]['tick']>=0,'Nonnegative time')
    state={i:'X' for i in net['inputs']+[g['id'] for g in seq]};fans={i:[] for i in state};pending={g['id']:0 for g in seq};desired={g['id']:'X' for g in seq}
    for g in seq:
        for a in set(g['args']):fans[a].append(g)
    trace=[];steps=0
    while queue:
        at=queue[0][0];affected={};changed={}
        while queue and queue[0][0]==at:
            _,_,i,v,token=heapq.heappop(queue);steps+=1;require(steps<=1000000,'Timed event budget')
            if i in pending and token!=pending[i]:continue
            if state[i]!=v:
                state[i]=v;changed[i]=v
                for g in fans[i]:affected[g['id']]=g
        for i,g in affected.items():
            val=logic4(g['op'],[state[a] for a in g['args']])['metrics']['output']
            if val==desired[i]:continue
            desired[i]=val;pending[i]+=1
            if val!=state[i]:heapq.heappush(queue,(at+delays[g['op']],serial,i,val,pending[i]));serial+=1
        if changed:trace.append(dict(tick=at,changes=changed,outputs={o:state[o] for o in net['outputs']}))
    return dict(trace=trace,final_outputs={o:state[o] for o in net['outputs']},processed_events=steps,scope='integer tick inertial gate event model; no cell timing library')

def scan_replay(flops: '_EDAAny',chains: '_EDAAny',vectors: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    s=scan(flops,chains);groups=s['chains'];require(isinstance(vectors,list) and 1<=len(vectors)<=10000,'Scan vectors')
    states=[[0]*len(g) for g in groups];rows=[]
    for v in vectors:
        require(isinstance(v,list) and len(v)==len(groups) and all(type(b)is int and b in (0,1) for b in v),'Binary scan inputs')
        outputs=[x[-1] for x in states];states=[[b]+x[:-1] for b,x in zip(v,states)];rows.append(dict(scan_out=outputs,state=dict(zip(flops,[b for group in states for b in group]))))
    return dict(chains=groups,trace=rows,scope='balanced explicit scan chain and shift; not scan-mux insertion into HDL')

@_eda_instrument("digital_project029.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'hierarchy','timing_corners','simulation','scan'},'Digital project schema')
    net=elaborate(spec['hierarchy']);optimized=share(net)['netlist'];formal=equivalence(net,optimized);require(formal['equivalent'],'Synthesis equivalence')
    sim=spec['simulation'];require(isinstance(sim,dict) and set(sim)=={'transitions','delays_ticks'},'Simulation schema')
    sc=spec['scan'];require(isinstance(sc,dict) and set(sc)=={'flops','chains','vectors'},'Scan schema')
    out=dict(netlist=net,optimized_netlist=optimized,formal=formal,timing=timing(net,spec['timing_corners']),simulation=timed_simulation(net,sim['transitions'],sim['delays_ticks']),scan=scan_replay(**sc))
    dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',out)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return out
@_eda_instrument("digital_project029.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
