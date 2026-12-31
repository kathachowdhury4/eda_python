"""COO matrix stamping and equilibrated sparse/dense circuit solves."""
from typing import Any as _EDAAny
import numpy as np
import math
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from ..spec import require,positive,result


def stamp(elements: '_EDAAny',frequency: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    require(1<=len(elements)<=250,'circuit bounds')
    nodes=set();sources=[]
    for e in elements:
        require(isinstance(e,dict) and set(e)=={'type','a','b','value'},'element schema')
        t=e['type'];require(t in ('R','V','I') if frequency is None else t in ('R','V','I','C','L'),'element type')
        require(all(isinstance(e[k],str) and 0<len(e[k])<=64 for k in ('a','b')) and e['a']!=e['b'],'endpoints')
        require(type(e['value']) in (int,float),'numeric value')
        if t in ('R','C','L'):require(e['value']>0,'positive passive value')
        nodes.update((e['a'],e['b']))
        if t=='V':sources.append(e)
    require('0' in nodes and len(nodes)>1,'ground required')
    names=sorted(nodes-{'0'});idx={k:i for i,k in enumerate(names)};n=len(names)+len(sources)
    entries={};rhs=np.zeros(n,dtype=complex if frequency is not None else float);iv=0
    def add(i: '_EDAAny',j: '_EDAAny',x: '_EDAAny') -> None:
        if i is not None and j is not None:entries[i,j]=entries.get((i,j),0)+x
    for e in elements:
        a,b=idx.get(e['a']),idx.get(e['b']);t=e['type'];v=e['value']
        if t=='V':
            j=len(names)+iv;iv+=1
            add(a,j,1);add(b,j,-1);add(j,a,1);add(j,b,-1);rhs[j]=v
        elif t=='I':
            if a is not None:rhs[a]-=v
            if b is not None:rhs[b]+=v
        else:
            if t=='R':g=1/v
            elif t=='C':g=2j*math.pi*frequency*v
            else:g=1/(2j*math.pi*frequency*v)
            add(a,a,g);add(b,b,g);add(a,b,-g);add(b,a,-g)
    row,col=zip(*entries);A=coo_matrix((list(entries.values()),(row,col)),shape=(n,n),dtype=rhs.dtype).tocsc()
    return names,A,rhs


def solve(A: '_EDAAny',b: '_EDAAny',dense: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    # Scale rows, then columns, leaving the physical solution unscaled.
    if dense:
        G=A.toarray();row=np.max(abs(G),axis=1);require(np.all(row>0),'floating row')
        B=G/row[:,None];col=np.max(abs(B),axis=0);require(np.all(col>0),'floating column')
        x=np.linalg.solve(B/col,b/row)/col
    else:
        # Use a direct factorization for modest coefficient range, otherwise equilibrate.
        nz=abs(A.data[A.data!=0]);require(len(nz)>0,'empty matrix')
        if nz.min()>=nz.max()*1e-6:x=splu(A).solve(b)
        else:
            row=np.asarray(abs(A).max(axis=1).toarray()).ravel();require(np.all(row>0),'floating row')
            B=diags(1/row)@A;col=np.asarray(abs(B).max(axis=0).toarray()).ravel();require(np.all(col>0),'floating column')
            x=splu((B@diags(1/col)).tocsc()).solve(b/row)/col
    residual=float(np.linalg.norm(A@x-b,np.inf));require(np.all(np.isfinite(x)) and residual<=1e-7*max(1.,float(np.linalg.norm(b,np.inf))),'circuit residual')
    return x,residual


def dc(elements: '_EDAAny',probe: '_EDAAny') -> 'dict[str, _EDAAny]':
    names,A,b=stamp(elements);require(probe=='0' or probe in names,'probe')
    # Small dense networks use LAPACK; large sparse systems retain sparsity.
    x,r=solve(A,b,dense=len(b)<=64)
    return result(dict(probe_v=0. if probe=='0' else x[names.index(probe)],residual=r),node_voltages={'0':0.,**dict(zip(names,x[:len(names)]))},source_currents=x[len(names):])


def sparse(elements: '_EDAAny',probe: '_EDAAny') -> 'dict[str, _EDAAny]':
    names,A,b=stamp(elements);require(probe=='0' or probe in names,'probe');x,r=solve(A,b)
    return result(dict(probe_v=0. if probe=='0' else x[names.index(probe)],residual=r),node_voltages={'0':0.,**dict(zip(names,x[:len(names)]))},source_currents=x[len(names):])


def ac(elements: '_EDAAny',probe: '_EDAAny',frequencies: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(frequencies)<=500 and min(frequencies)>0,'frequency grid')
    mag=[];phase=[]
    for f in frequencies:
        names,A,b=stamp(elements,f);require(probe in names,'probe')
        x,_=solve(A,b,dense=len(b)<=64);v=x[names.index(probe)];mag.append(abs(v));phase.append(np.angle(v,deg=True))
    return result(dict(first_magnitude=mag[0]),dict(frequency_hz=frequencies,magnitude=mag,phase_deg=phase))


def pdn(elements: '_EDAAny',probe: '_EDAAny',nominal: '_EDAAny') -> 'dict[str, _EDAAny]':
    names,A,b=stamp(elements);require(probe=='0' or probe in names,'probe');x,r=solve(A,b,dense=len(b)<=64)
    v=0. if probe=='0' else x[names.index(probe)]
    return result(dict(probe_v=v,residual=r,droop_v=math.fsum([nominal,-v])),node_voltages={'0':0.,**dict(zip(names,x[:len(names)]))},source_currents=x[len(names):])
