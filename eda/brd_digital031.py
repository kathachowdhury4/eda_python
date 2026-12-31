"""Restricted primitive Verilog, exhaustive stuck-at ATPG, SAT and finite-state proofs."""
from typing import Any as _EDAAny
import re
from itertools import product
from .digital import order,eval_net
from .spec import require
from .catalog import hash_value
from sympy import symbols,And,Or,Xor,Not
from sympy.logic.inference import satisfiable
def verilog(src: 'str') -> 'dict[_EDAAny, _EDAAny]':
    require(type(src)is str and len(src)<=100000,'HDL budget');src=re.sub(r'//[^\n]*','',src).strip()
    m=re.fullmatch(r'module\s+([A-Za-z_]\w*)\s*\(([^()]*)\)\s*;(.+)endmodule',src,re.S)
    require(m is not None,'One structural Verilog module required')
    ports=[x.strip() for x in m[2].split(',')];ins=[];outs=[];wires=[];g=[]
    for stmt in m[3].split(';'):
      stmt=stmt.strip()
      if not stmt:continue
      d=re.fullmatch(r'(input|output|wire)\s+([\w\s,]+)',stmt)
      if d:
       ns=[x.strip() for x in d[2].split(',')];require(all(x.isidentifier() for x in ns),'Scalar names');{'input':ins,'output':outs,'wire':wires}[d[1]].extend(ns);continue
      p=re.fullmatch(r'(and|or|xor|not|buf|nand|nor)\s+([A-Za-z_]\w*)\s*\(([^()]*)\)',stmt);require(p is not None,'Unsupported HDL statement')
      a=[x.strip() for x in p[3].split(',')];g.append(dict(id=a[0],op=p[1].upper(),args=a[1:]))
    require(len(set(ins+outs+wires))==len(ins+outs+wires) and set(ports)==set(ins+outs) and len(ports)==len(ins+outs) and {x['id'] for x in g}==set(outs+wires),'Port and wire declaration')
    n=dict(inputs=ins,outputs=outs,gates=g);order(n);return n

def atpg(net: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net);sites=net['inputs']+[x['id'] for x in seq];require(len(net['inputs'])<=10 and len(sites)<=128,'ATPG exhaustive bound')
    faults=[(x,b) for x in sites for b in (0,1)];cases=[]
    for v in product((0,1),repeat=len(net['inputs'])):
      x=dict(zip(net['inputs'],v));ref=eval_net(net,x,sequence=seq);cases.append((x,ref))
    detected=[];undetected=[]
    for f in faults:
      witness=next((x for x,y in cases if eval_net(net,x,f,seq)!=y),None)
      (detected if witness is not None else undetected).append(dict(site=f[0],stuck=f[1],vector=witness))
    return dict(detected=detected,undetected=undetected,coverage=len(detected)/len(faults),scope='single stuck-at faults, exhaustive bounded combinational site set')

def sat_equiv(a: '_EDAAny',b: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(a['inputs']==b['inputs'] and a['outputs']==b['outputs'],'Equivalence interface')
    sy=dict(zip(a['inputs'],symbols(' '.join(a['inputs']),seq=True)));ops={'AND':And,'OR':Or,'XOR':Xor,'NOT':Not,'BUF':lambda x:x,'NAND':lambda *x:Not(And(*x)),'NOR':lambda *x:Not(Or(*x))}
    def expr(n: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
      d=dict(sy)
      for g in order(n):d[g['id']]=ops[g['op']](*(d[x] for x in g['args']))
      return d
    x,y=expr(a),expr(b);res=satisfiable(Or(*(Xor(x[k],y[k]) for k in a['outputs'])))
    w=None if res is False else {k:int(bool(res.get(v,False))) for k,v in sy.items()}
    if w is not None:require(eval_net(a,w)!=eval_net(b,w),'SAT witness replay failed')
    return dict(equivalent=res is False,counterexample=w,input_sha256=hash_value([a,b]),scope='Boolean symmetric-difference SAT, no proof certificate from external solver')
def bmc(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'initial','transitions','bad','bound'},'Finite state contract')
    t=s['transitions'];init=s['initial'];bad=s['bad'];k=s['bound']
    require(isinstance(t,dict) and 1<=len(t)<=10000 and init in t and isinstance(bad,list) and set(bad)<=set(t) and type(k)is int and 0<=k<=10000 and all(isinstance(v,list) and set(v)<=set(t) for v in t.values()),'Finite state bounds')
    seen={init:[init]};front=[init];depth=0
    while front:
      for x in front:
        if x in bad:return dict(safe_within_bound=False,trace=seen[x],depth=depth,visited=len(seen),graph_sha256=hash_value(s))
      if depth==k:break
      new=[]
      for x in front:
        for y in t[x]:
          if y not in seen:seen[y]=seen[x]+[y];new.append(y)
      front=new;depth+=1
    return dict(safe_within_bound=True,trace=None,depth=depth,visited=len(seen),graph_sha256=hash_value(s))
