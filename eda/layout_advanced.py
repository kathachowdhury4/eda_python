"""Physical design, timing, power and interconnect calculations."""
from typing import Any as _EDAAny
import math,itertools,heapq
import numpy as np
from scipy.special import logsumexp
from .spec import model,result,require,positive,nonnegative,ValidationError
from .digital import NET,order
@model("D09-F02","Sequence-pair macro packing","Construct relative horizontal/vertical precedence from two permutations and positive rectangles; no rotation","layout units",dict(sizes={"A":[2.,1.],"B":[3.,2.]},positive_seq=["A","B"],negative_seq=["A","B"]),dict(width=5.,height=2.))
def sequence_pair(sizes: 'dict[str, _EDAAny]',positive_seq: 'list[_EDAAny]',negative_seq: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(sizes)<=200 and len(positive_seq)==len(negative_seq)==len(sizes) and set(positive_seq)==set(negative_seq)==set(sizes),"Sequence permutations")
    require(all(len(x)==2 and min(x)>0 for x in sizes.values()),"Rectangle dimensions")
    ip={v:i for i,v in enumerate(positive_seq)};im={v:i for i,v in enumerate(negative_seq)}
    x={v:0. for v in positive_seq};y={v:0. for v in positive_seq}
    for a in positive_seq:
        for b in positive_seq[ip[a]+1:]:
            if im[a]<im[b]:x[b]=max(x[b],x[a]+sizes[a][0])
    for a in positive_seq[::-1]:
        for b in positive_seq[:ip[a]]:
            if im[a]<im[b]:y[b]=max(y[b],y[a]+sizes[a][1])
    W=max(x[a]+sizes[a][0] for a in sizes);H=max(y[a]+sizes[a][1] for a in sizes)
    return result({"width":W,"height":H,"area":W*H},locations={a:[x[a],y[a]] for a in sizes})
@model("D09-F09","Log-sum-exp wirelength","Smooth maximum minus minimum for coordinate vectors; stable logarithmic implementation","layout units",dict(points=[[0.,0.],[0.,0.]],gamma=1.),dict(smooth_wirelength=4*math.log(2)))
def lse(points: 'list[_EDAAny]',gamma: 'float') -> 'dict[str, _EDAAny]':
    positive(gamma=gamma);a=np.array(points,float);require(a.ndim==2 and a.shape[1]==2 and 1<=len(a)<=10000,"Pin array")
    return result({"smooth_wirelength":float(gamma*np.sum(logsumexp(a/gamma,axis=0)+logsumexp(-a/gamma,axis=0)))})
@model("D09-F10","Weighted-average wirelength","Softmax-weighted positive and negative extrema, stable shifted exponentials","layout units",dict(points=[[0.,0.],[2.,0.]],gamma=1.),dict(smooth_wirelength=2*math.tanh(1)))
def weighted_wire(points: 'list[_EDAAny]',gamma: 'float') -> 'dict[str, _EDAAny]':
    positive(gamma=gamma);a=np.array(points,float);require(a.ndim==2 and a.shape[1]==2 and 1<=len(a)<=10000,"Pin array")
    p=np.exp((a-a.max(axis=0))/gamma);m=np.exp((-a+a.min(axis=0))/gamma)
    return result({"smooth_wirelength":float(np.sum((a*p).sum(axis=0)/p.sum(axis=0)-(a*m).sum(axis=0)/m.sum(axis=0)))})
@model("D09-F17","Row Tetris legalization","Greedy closest legal start across rows for single-height integer-site cells; exact overlap prevention","sites",dict(widths={"a":2,"b":2},targets={"a":[0,0],"b":[1,0]},rows=1,sites=5),dict(placed=2,overlap=False))
def legalize(widths: 'dict[str, _EDAAny]',targets: 'dict[str, _EDAAny]',rows: 'int',sites: 'int') -> 'dict[str, _EDAAny]':
    require(1<=rows<=50 and 1<=sites<=1000 and 1<=len(widths)<=500 and set(widths)==set(targets),"Row bounds")
    occ=np.zeros((rows,sites),bool);positions={}
    for c in sorted(widths,key=lambda k:(targets[k][0],k)):
        w=widths[c];require(type(w)is int and 1<=w<=sites and len(targets[c])==2,"Invalid width/target")
        best=None
        for row in range(rows):
            for s in range(sites-w+1):
                if not occ[row,s:s+w].any():
                    cost=abs(s-targets[c][0])+abs(row-targets[c][1]);candidate=(cost,row,s)
                    if best is None or candidate<best:best=candidate
        require(best is not None,f"No legal position for {c}")
        _,r,x=best;occ[r,x:x+w]=True;positions[c]=[x,r]
    return result({"placed":len(positions),"overlap":False,"used_sites":int(occ.sum())},positions=positions)
@model("D09-F15","Spectral bipartition","Unweighted/weighted positive graph Laplacian; Fiedler vector median split, connected graph only","graph",dict(adjacency=[[0.,1.,0.,0.],[1.,0.,1.,0.],[0.,1.,0.,1.],[0.,0.,1.,0.]]),dict(cut_weight=1.))
def spectral(adjacency: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    a=np.array(adjacency,float);require(a.ndim==2 and a.shape[0]==a.shape[1] and 2<=len(a)<=200 and np.allclose(a,a.T) and np.all(a>=0) and np.allclose(np.diag(a),0),"Invalid graph")
    w,v=np.linalg.eigh(np.diag(a.sum(axis=1))-a);require(w[1]>1e-10,"Disconnected graph")
    p=np.argsort(v[:,1]);left=p[:len(p)//2];right=p[len(p)//2:];return result({"cut_weight":a[np.ix_(left,right)].sum(),"lambda2":w[1]},partitions=[left,right])
@model("D10-F09","Manhattan pattern routing","Evaluate two L-shaped single-layer paths against supplied blocked coordinates","tracks",dict(start=[0,0],goal=[2,3],blocked=[[0,1]]),dict(length=5))
def pattern(start: 'list[_EDAAny]',goal: 'list[_EDAAny]',blocked: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(start)==len(goal)==2 and all(type(x)is int for x in start+goal) and max(map(abs,start+goal))<=1000,"Coordinates")
    block={tuple(p) for p in blocked}
    def line(a: '_EDAAny',b: '_EDAAny') -> 'list[_EDAAny]':
        if a[0]==b[0]:return [(a[0],j) for j in range(a[1],b[1]+(1 if b[1]>=a[1] else -1),1 if b[1]>=a[1] else -1)]
        return [(i,a[1]) for i in range(a[0],b[0]+(1 if b[0]>=a[0] else -1),1 if b[0]>=a[0] else -1)]
    a,b=tuple(start),tuple(goal)
    for corner in [(a[0],b[1]),(b[0],a[1])]:
        path=line(a,corner)+line(corner,b)[1:]
        if not any(p in block for p in path):return result({"length":len(path)-1},path=path)
    raise ValidationError("Both L routes obstructed")
@model("D10-F11","Via cost selection","Choose minimum feasible weighted resistance/capacitance/cost via option subject to current and geometry constraints","score",dict(options=[{"name":"a","r":1.,"c":2.,"cost":1.,"max_i":.01},{"name":"b","r":.5,"c":1.,"cost":2.,"max_i":.1}],current=.05,weights=[1.,1.,1.]),dict(selected="b",score=3.5))
def via_select(options: 'list[_EDAAny]',current: 'float',weights: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    nonnegative(current=current);require(1<=len(options)<=100 and len(weights)==3 and min(weights)>=0,"Via options")
    choices=[]
    for v in options:
        require(set(v)=={"name","r","c","cost","max_i"},"Via schema");nonnegative(r=v["r"],c=v["c"],cost=v["cost"],max_i=v["max_i"])
        if v["max_i"]>=current:choices.append((sum(a*b for a,b in zip(weights,[v["r"],v["c"],v["cost"]])),v["name"]))
    require(choices,"No current-feasible via");score,name=min(choices);return result({"selected":name,"score":score})
@model("D10-F18","Balanced H-tree clock v1","Recursive H-tree on square domain, equal Manhattan path depths for 4^levels sinks","layout units",dict(span=8.,levels=1),dict(sinks=4,root_to_leaf_length=4.,skew_length=0.))
def htree(span: 'float',levels: 'int') -> 'dict[str, _EDAAny]':
    positive(span=span);require(1<=levels<=5,"Tree depth")
    paths=[];edges=[]
    def branch(x: '_EDAAny',y: '_EDAAny',s: '_EDAAny',d: '_EDAAny',path: '_EDAAny') -> None:
        if d==0:paths.append(path);return
        for a in (-1,1):
            xx=x+a*s/4;edges.append([[x,y],[xx,y]])
            for b in (-1,1):
                yy=y+b*s/4;edges.append([[xx,y],[xx,yy]]);branch(xx,yy,s/2,d-1,path+s/2)
    branch(0,0,span,levels,0.);return result({"sinks":len(paths),"root_to_leaf_length":paths[0],"skew_length":max(paths)-min(paths)},edges=edges)
@model("D11-F04","Recovery/removal timing","Single asynchronous control release against next and previous active clock edges","ns",dict(release=4.,previous_clock=0.,next_clock=10.,recovery=2.,removal=1.),dict(recovery_slack=4.,removal_slack=3.))
def recovery(release: 'float',previous_clock: 'float',next_clock: 'float',recovery: 'float',removal: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(recovery=recovery,removal=removal);require(previous_clock<=release<=next_clock and previous_clock<next_clock,"Edge order")
    return result({"recovery_slack":next_clock-release-recovery,"removal_slack":release-previous_clock-removal})
@model("D11-F05","Clock uncertainty aggregation","Independent Gaussian jitter RSS plus deterministic bounded skew; supplied sigma multiplier","ns",dict(sigmas=[.3,.4],deterministic=.2,multiplier=3.),dict(uncertainty_ns=1.7))
def uncertainty(sigmas: 'list[_EDAAny]',deterministic: 'float',multiplier: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(deterministic=deterministic,multiplier=multiplier);require(1<=len(sigmas)<=1000 and min(sigmas)>=0,"Jitter vector")
    return result({"uncertainty_ns":deterministic+multiplier*math.sqrt(sum(x*x for x in sigmas))})
@model("D11-F06","Generated clock edges","Ideal frequency division/multiplication and phase offset for finite clock edge count","ns",dict(parent_period=10.,divide=2,multiply=1,phase_ns=2.,edges=3),dict(period_ns=20.,last_edge_ns=42.))
def clocks(parent_period: 'float',divide: 'int',multiply: 'int',phase_ns: 'float',edges: 'int') -> 'dict[str, _EDAAny]':
    positive(parent_period=parent_period,divide=divide,multiply=multiply);require(1<=edges<=10000,"Edge count")
    T=parent_period*divide/multiply;y=[phase_ns+i*T for i in range(edges)];return result({"period_ns":T,"last_edge_ns":y[-1]},edges_ns=y)
@model("D11-F13","OCV simple derating","Apply supplied early/late factors to path segment delays","ns",dict(delays=[1.,2.],early=.9,late=1.1),dict(early_ns=2.7,late_ns=3.3))
def ocv(delays: 'list[_EDAAny]',early: 'float',late: 'float') -> 'dict[str, _EDAAny]':
    positive(early=early,late=late);require(0<early<=late and 1<=len(delays)<=10000 and min(delays)>=0,"Derating bounds");return result({"early_ns":early*sum(delays),"late_ns":late*sum(delays)})
@model("D11-F15","Statistical path timing","Linear sum of independent Gaussian arrival segments; not reconvergent max statistical STA","ns",dict(means=[1.,2.],sigmas=[.3,.4]),dict(mean_ns=3.,sigma_ns=.5))
def ssta(means: 'list[_EDAAny]',sigmas: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(means)==len(sigmas)>0 and min(sigmas)>=0,"Delay distribution arrays")
    return result({"mean_ns":sum(means),"sigma_ns":math.sqrt(sum(x*x for x in sigmas))})
@model("D12-F07","Vectorless probability propagation","Independence approximation per gate; reconvergent correlations not modeled","probability",dict(net=NET,probabilities={"a":.5,"b":.5,"c":.5}),dict(first_output_probability=.625))
def vectorless(net: '_EDAAny',probabilities: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    require(set(probabilities)==set(net["inputs"]) and all(0<=p<=1 for p in probabilities.values()),"Input probabilities")
    p=dict(probabilities)
    for g in order(net):
        values=[p[x] for x in g["args"]];op=g["op"]
        if op in ("AND","NAND"):a=math.prod(values);p[g["id"]]=a if op=="AND" else 1-a
        elif op in ("OR","NOR"):a=math.prod(1-x for x in values);p[g["id"]]=1-a if op=="OR" else a
        elif op=="XOR":p[g["id"]]=(1-math.prod(1-2*x for x in values))/2
        else:p[g["id"]]=values[0] if op=="BUF" else 1-values[0]
    return result({"first_output_probability":p[net["outputs"][0]]},probabilities=p)
@model("D12-F12","Clock gating savings","Clock capacitance and active fraction, includes gating overhead at full frequency","SI",dict(capacitance=1e-12,overhead_cap=1e-13,voltage=1.,frequency=1e9,active_fraction=.25),dict(saved_w=.00065))
def clock_gating(capacitance: 'float',overhead_cap: 'float',voltage: 'float',frequency: 'float',active_fraction: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(capacitance=capacitance,overhead_cap=overhead_cap,voltage=voltage,frequency=frequency);require(0<=active_fraction<=1,"Invalid active fraction")
    original=capacitance*voltage**2*frequency;gated=(capacitance*active_fraction+overhead_cap)*voltage**2*frequency
    return result({"saved_w":original-gated,"original_w":original,"gated_w":gated})
@model("D12-F13","Power-gating leakage","Weighted active/sleep leakage with transition energy overhead","SI",dict(active_w=.01,sleep_w=.001,active_fraction=.5,transition_j=1e-6,transitions_per_s=100.),dict(average_w=.0056))
def leakage(active_w: 'float',sleep_w: 'float',active_fraction: 'float',transition_j: 'float',transitions_per_s: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(active_w=active_w,sleep_w=sleep_w,transition_j=transition_j,transitions_per_s=transitions_per_s);require(0<=active_fraction<=1,"Invalid duty fraction")
    return result({"average_w":active_w*active_fraction+sleep_w*(1-active_fraction)+transition_j*transitions_per_s})
@model("D12-F16","PDN impedance response","Series R-L source impedance in parallel with ideal decoupling capacitor, one port","SI",dict(r=.1,l=1e-9,c=1e-6,frequencies=[1000.,1000000.]),dict(first_magnitude=0.0999999259604177),rtol=1e-4)
def pdn_z(r: 'float',l: 'float',c: 'float',frequencies: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    positive(r=r,l=l,c=c);require(1<=len(frequencies)<=1000 and min(frequencies)>0,"Frequency grid")
    s=2j*np.pi*np.array(frequencies);z=1/(1/(r+s*l)+s*c);return result({"first_magnitude":abs(z[0])},{"frequency_hz":frequencies,"impedance_ohm":abs(z)})
@model("D12-F17","Ideal decap allocation","Lower-bound capacitance to supply constant current for time at maximum voltage droop","SI",dict(current=.1,duration=1e-6,max_droop=.01),dict(required_cap_f=1e-5))
def decap(current: 'float',duration: 'float',max_droop: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(current=current,duration=duration);positive(max_droop=max_droop);return result({"required_cap_f":current*duration/max_droop})
@model("D13-F13","Time-domain reflectometry","Single impedance step voltage reflection coefficient, delayed return on lossless line","SI",dict(z0=50.,load=100.,length=1.,velocity=2e8),dict(reflection=1/3,return_time_s=1e-8),atol=1e-13)
def tdr(z0: 'float',load: 'float',length: 'float',velocity: 'float') -> 'dict[str, _EDAAny]':
    positive(z0=z0,velocity=velocity);nonnegative(load=load,length=length);return result({"reflection":(load-z0)/(load+z0),"return_time_s":2*length/velocity})
@model("D13-F11","Capacitive victim crosstalk","Instantaneous charge sharing with one aggressor step and victim grounded capacitance; no driver dynamics","SI",dict(c_mutual=1e-12,c_ground=3e-12,aggressor_step=1.),dict(victim_step_v=.25))
def xtalk(c_mutual: 'float',c_ground: 'float',aggressor_step: 'float') -> 'dict[str, _EDAAny]':
    positive(c_ground=c_ground);nonnegative(c_mutual=c_mutual);return result({"victim_step_v":aggressor_step*c_mutual/(c_ground+c_mutual)})
