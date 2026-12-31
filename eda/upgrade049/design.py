"""Exact FPGA placement/resource allocation, layout and verification analysis."""
from typing import Any as _EDAAny
from collections import Counter,defaultdict
from fractions import Fraction as F
import math,heapq
from ..spec import require,result,positive
from ..digital import order
from .digital import _possible

def carry_chain(width: '_EDAAny',a: '_EDAAny',b: '_EDAAny',carry_in: '_EDAAny',chain_length: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=128 and all(type(x)is int for x in (a,b,carry_in,chain_length)) and 0<=a<2**width and 0<=b<2**width and carry_in in (0,1) and 1<=chain_length<=128,'Adder constraints')
    full=a+b+carry_in;s=full&((1<<width)-1);chain=[];bits=[];cin=carry_in
    for start in range(0,width,chain_length):
        n=min(chain_length,width-start);m=(1<<n)-1;x=a>>start&m;y=b>>start&m
        prop=int((x^y)==m);gen=int(x+y>m);cout=gen|(prop&cin)
        chain.append(dict(first_bit=start,width=n,generate=gen,propagate=prop,carry_in=cin,carry_out=cout))
        for j in range(n):
            prefix=(1<<(j+1))-1;out=((x&prefix)+(y&prefix)+cin)>>(j+1)
            bits.append(dict(bit=start+j,sum=(s>>(start+j))&1,carry=out))
        cin=cout
    return result(dict(sum=s,carry_out=full>>width,chains=len(chain)),bits=bits,chain_segments=chain)

def lut_ram(depth: '_EDAAny',width: '_EDAAny',lut_depth: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(all(type(x)is int for x in (depth,width,lut_depth)) and 1<=depth<=2**24 and 1<=width<=4096 and 1<=lut_depth<=4096,'Memory dimensions')
    banks=(depth+lut_depth-1)//lut_depth;last=depth-(banks-1)*lut_depth;total=banks*width
    return result(dict(luts=total,unused_bit_capacity=total*lut_depth-depth*width,address_mux_levels=(banks-1).bit_length()),bank_layout=dict(banks=banks,full_bank_depth=lut_depth,last_bank_depth=last,luts_per_bank=width,address_bits=(depth-1).bit_length(),bank_select_bits=(banks-1).bit_length(),in_bank_address_bits=(lut_depth-1).bit_length()))

def _scaled_ints(values: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    ratio=[F(x).as_integer_ratio() for x in values];den=max(y for x,y in ratio)
    # All finite Python float/int input ratios have powers-of-two denominators.
    return [x*(den//y) for x,y in ratio],den

def _hungarian(C: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Exact rectangular primal-dual augmenting paths. u and v satisfy
    # u_i+v_j <= C_ij, v_j <= 0; each selected edge is tight.
    n=len(C);m=len(C[0]);u=[0]*(n+1);v=[0]*(m+1);p=[0]*(m+1);way=[0]*(m+1)
    for i in range(1,n+1):
        p[0]=i;j0=0;minimum=[None]*(m+1);used=[False]*(m+1)
        while True:
            used[j0]=True;i0=p[j0];delta=None;j1=0;row=C[i0-1]
            for j in range(1,m+1):
                if not used[j]:
                    cur=row[j-1]-u[i0]-v[j]
                    if minimum[j] is None or cur<minimum[j]:minimum[j]=cur;way[j]=j0
                    if delta is None or minimum[j]<delta:delta=minimum[j];j1=j
            for j in range(m+1):
                if used[j]:u[p[j]]+=delta;v[j]-=delta
                elif j:minimum[j]-=delta
            j0=j1
            if p[j0]==0:break
        while True:
            j1=way[j0];p[j0]=p[j1];j0=j1
            if j0==0:break
    out=[-1]*n
    for j in range(1,m+1):
        if p[j]:out[p[j]-1]=j-1
    return out,u[1:],v[1:]

def fpga_place(anchors: '_EDAAny',sites: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(anchors)==len(weights)<=len(sites)<=500 and min(weights)>0 and all(len(p)==2 for p in anchors+sites) and len({tuple(p) for p in sites})==len(sites),'Site model')
    coords,dc=_scaled_ints([q for p in anchors+sites for q in p]);w,dw=_scaled_ints(weights);N=len(anchors);A=list(zip(coords[::2],coords[1::2]));B=A[N:];A=A[:N]
    C=[[w[i]*(abs(x-a)+abs(y-b)) for a,b in B] for i,(x,y) in enumerate(A)];k,u,v=_hungarian(C);den=dc*dw;cost=sum(C[i][j] for i,j in enumerate(k))
    # Certificates use exact integer numerators. Strings avoid accidental
    # JSON integer truncation by downstream JavaScript implementations.
    return result(dict(cost=float(F(cost,den)),assigned=N),positions=[sites[j] for j in k],assignment=k,primal_dual_certificate=dict(denominator=str(den),objective_numerator=str(cost),row_potential=[str(x) for x in u],column_potential=[str(x) for x in v]))

def partition_reuse(previous: '_EDAAny',current: '_EDAAny') -> 'dict[str, _EDAAny]':
    same=[k for k in current if k in previous and current[k]==previous[k]]
    changed=sorted(k for k in current if k in previous and current[k]!=previous[k]);new=sorted(set(current)-set(previous));deleted=sorted(set(previous)-set(current))
    actions=[dict(partition=k,action='reuse' if k in same else 'rebuild_modified' if k in previous else 'build_new') for k in sorted(current)]
    actions.extend(dict(partition=k,action='retire') for k in deleted)
    return result(dict(reused=len(same),changed=len(current)-len(same),new_partitions=len(new),modified_partitions=len(changed),retired_partitions=len(deleted)),partitions=same,actions=actions,invalidated=changed+deleted)

def floorplan(a: '_EDAAny',b: '_EDAAny',direction: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(a)==len(b)==2 and min(a+b)>0 and direction in ('horizontal','vertical'),'Invalid rectangle cut')
    A,B=list(map(F,a)),list(map(F,b));occupied=A[0]*A[1]+B[0]*B[1]
    candidates=[]
    for d in ('horizontal','vertical'):
        w,h=(A[0]+B[0],max(A[1],B[1])) if d=='horizontal' else (max(A[0],B[0]),A[1]+B[1]);area=w*h
        candidates.append((d,w,h,area))
    d,w,h,area=next(x for x in candidates if x[0]==direction);best=min(candidates,key=lambda x:(x[3],x[0]))
    return result(dict(width=float(w),height=float(h),area=float(area),unoccupied_area=float(area-occupied),utilization=float(occupied/area)),rectangles=[dict(name='A',x=0,y=0,w=a[0],h=a[1]),dict(name='B',x=a[0] if d=='horizontal' else 0,y=0 if d=='horizontal' else a[1],w=b[0],h=b[1])],alternatives=[dict(direction=d,width=float(w),height=float(h),area=float(s)) for d,w,h,s in candidates],minimum_area_direction=best[0])

def eventsim(net: '_EDAAny',delays: '_EDAAny',events: '_EDAAny') -> 'dict[str, _EDAAny]':
    gates=order(net);require(len(gates)<=250 and len(events)<=1000 and set(delays)=={g['id'] for g in gates} and all(type(d)is int and 1<=d<=10000 for d in delays.values()),'Gate/delay budget');require(net['outputs'],'At least one output')
    all_waves={x:[] for x in net['inputs']};seen=set()
    for e in events:
        require(isinstance(e,dict) and set(e)=={'time','signal','value'} and type(e['time']) is int and 0<=e['time']<=1000000 and e['signal'] in all_waves and e['value'] in ('0','1','X','Z'),'Invalid input event')
        key=(e['time'],e['signal']);require(key not in seen,'Ambiguous simultaneous input writes');seen.add(key);all_waves[e['signal']].append((e['time'],e['value']))
    # Topological temporal convolution. Each gate consumes the union of
    # transition times on its inputs, and emits the corresponding transport-
    # delayed transitions. No global event-queue propagation is needed.
    for name,raw in all_waves.items():
        prev='X';out=[]
        for t,v in sorted(raw):
            if v!=prev:out.append([t,v]);prev=v
        all_waves[name]=out
    processed=len(events);gate_counts={}
    for g in gates:
        name=g['id'];args=g['args'];current={a:'X' for a in args};updates=defaultdict(list)
        for a in set(args):
            for t,v in all_waves[a]:updates[t].append((a,v))
        out=[];prev='X'
        for t,rows in sorted(updates.items()):
            for a,v in rows:current[a]=v
            vals=[{int(current[a])} if current[a] in ('0','1') else {0,1} for a in args];S=_possible(g['op'],vals);v=str(next(iter(S))) if len(S)==1 else 'X'
            if v!=prev:out.append([t+delays[name],v]);prev=v
        processed+=len(updates);require(processed<=100000,'Event budget exceeded');gate_counts[name]=len(updates);all_waves[name]=out
    traces={s:all_waves[s] for s in net['outputs']};first=traces[net['outputs'][0]];known=[t for t,v in first if v in ('0','1')]
    return result(dict(final_output=first[-1][1] if first else 'X',first_known_time=known[0] if known else None,last_event_time=first[-1][0] if first else None,events_processed=processed),waveforms=traces,gate_input_batches=gate_counts,internal_waveforms={g['id']:all_waves[g['id']] for g in gates})

def cover(bins: '_EDAAny',observed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(bins)>0 and len(set(bins))==len(bins),'Bins must be unique')
    C=Counter(observed);expected=set(bins);missing=sorted(x for x in expected if not C[x]);counts=[[x,C[x]] for x in bins];unknown=[[x,C[x]] for x in sorted(set(C)-expected)]
    return result(dict(coverage=1-len(missing)/len(bins),missing=missing),bin_counts=counts,unknown_observations=unknown,successful_bin_samples=sum(C[x] for x in expected),uncovered_bins=missing)

def cdc(crossings: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(crossings)<=10000,'Crossing bound')
    bad=[];groups=defaultdict(lambda:[0,0,0]);actions=[]
    for i,(a,b,depth) in enumerate(crossings):
        require(isinstance(a,str) and isinstance(b,str) and type(depth)is int and depth>=0,'CDC metadata')
        if a==b:continue
        groups[a,b][0]+=1
        if depth<2:
            bad.append(i);groups[a,b][1]+=1;groups[a,b][2]+=2-depth;actions.append(dict(index=i,source=a,destination=b,additional_stages=2-depth))
    return result(dict(unsafe=len(bad),cross_domain_edges=sum(v[0] for v in groups.values())),indices=bad,domain_pairs=[dict(source=a,destination=b,crossings=n,unsafe=m,additional_stages=s) for (a,b),(n,m,s) in sorted(groups.items())],minimum_stage_repairs=actions)

def rdc(crossings: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(crossings)<=10000,'Crossing bound')
    bad=[];groups=defaultdict(lambda:[0,0]);actions=[]
    for i,(a,b,sync) in enumerate(crossings):
        require(isinstance(a,str) and isinstance(b,str) and type(sync)is bool,'RDC metadata')
        if a==b:continue
        groups[a,b][0]+=1
        if not sync:
            bad.append(i);groups[a,b][1]+=1;actions.append(dict(index=i,source_reset=a,destination_reset=b,required='synchronized_deassertion'))
    return result(dict(unsafe=len(bad),cross_reset_edges=sum(x[0] for x in groups.values())),indices=bad,domain_pairs=[dict(source=a,destination=b,crossings=n,unsafe=m) for (a,b),(n,m) in sorted(groups.items())],synchronization_repairs=actions)

def scan(flops: '_EDAAny',chains: 'int') -> 'dict[str, _EDAAny]':
    require(type(chains)is int and 1<=chains<=len(flops)<=10000 and len(set(flops))==len(flops),'Invalid scan chains')
    q,r=divmod(len(flops),chains);parts=[];p=0;links=[]
    for i in range(chains):
        n=q+(i<r);part=flops[p:p+n];p+=n;parts.append(part)
        # Explicit chain index and input/output ports, not name-based pseudo
        # nets that could collide with user supplied flop identifiers.
        links.append(dict(chain=i,scan_in_target=part[0],scan_out_source=part[-1],connections=[[x,y] for x,y in zip(part,part[1:])]))
    return result(dict(max_length=max(map(len,parts)),min_length=min(map(len,parts)),parallel_shift_cycles=max(map(len,parts)),serial_shift_cycles=len(flops)),chains=parts,scan_connectivity=links)
