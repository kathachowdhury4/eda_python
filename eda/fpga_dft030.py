"""Original bounded generic K-LUT technology mapping and scan-enabled register simulation.
No vendor device mapping, bitstream, scan compression or HDL synthesis claims.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import itertools,json,hashlib,argparse
from pathlib import Path
from .spec import require
from .digital import order,eval_net,GATES
from .logic_advanced import scan
def map_luts(net: '_EDAAny',k: 'int') -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net);require(type(k)is int and 2<=k<=6,'Generic LUT input count')
    mapped=[];counter=0;used=set(net['inputs'])|{g['id'] for g in seq}
    def new() -> 'str | None':
        nonlocal counter
        while True:
            counter+=1;s=f'_lut_internal_{counter}'
            if s not in used:used.add(s);return s
    def make(gid: '_EDAAny',op: '_EDAAny',args: '_EDAAny') -> None:
        # Truth table bit index is little-endian input vector; no hidden cells.
        init=0
        for idx in range(1<<len(args)):
            bits=[(idx>>i)&1 for i in range(len(args))];init|=int(GATES[op](bits))<<idx
        mapped.append(dict(id=gid,inputs=list(args),init=init))
    for g in seq:
        args=g['args'];op=g['op'];gid=g['id']
        if len(args)<=k:make(gid,op,args);continue
        require(op not in ('NOT','BUF'),'Unary gate')
        base={'NAND':'AND','NOR':'OR'}.get(op,op);work=list(args)
        while len(work)>k:
            tmp=new();make(tmp,base,work[:k]);work=[tmp]+work[k:]
        make(gid,op,work)
    def evaluate(v: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        d=dict(v)
        for cell in mapped:
            i=sum(d[n]<<j for j,n in enumerate(cell['inputs']));d[cell['id']]=(cell['init']>>i)&1
        return {o:d[o] for o in net['outputs']}
    n=0
    for bits in itertools.product((0,1),repeat=len(net['inputs'])):
        v=dict(zip(net['inputs'],bits));require(eval_net(net,v,sequence=seq)==evaluate(v),'LUT equivalence');n+=1
    return dict(scope='generic K-LUT gate decomposition and exact combinational equivalence; no physical FPGA device mapping',inputs=net['inputs'],outputs=net['outputs'],luts=mapped,verified_vectors=n,lut_count=len(mapped),max_inputs=k)

def scan_insert(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'flops','chains','vectors'},'Scan insertion schema')
    flops=spec['flops'];chains=spec['chains'];vectors=spec['vectors'];require(isinstance(flops,list) and 1<=len(flops)<=1000 and all(type(f)is str and f.isidentifier() for f in flops) and type(chains)is int and isinstance(vectors,list) and 1<=len(vectors)<=10000,'Scan inputs')
    groups=scan(flops,chains)['chains'];state={f:0 for f in flops};rows=[]
    # Explicit mux wiring: each D pin selects normal functional input, or preceding scan node.
    wiring={}
    for i,g in enumerate(groups):
        for j,f in enumerate(g):wiring[f]=dict(functional_d=f,scan_d=f'scan_in_{i}' if j==0 else g[j-1])
    for v in vectors:
        require(isinstance(v,dict) and set(v)=={'scan_enable','functional_d','scan_in','reset'} and type(v['scan_enable'])is bool and type(v['reset'])is bool and isinstance(v['functional_d'],dict) and set(v['functional_d'])==set(flops) and all(type(x)is int and x in (0,1) for x in v['functional_d'].values()) and isinstance(v['scan_in'],list) and len(v['scan_in'])==chains and all(type(x)is int and x in (0,1) for x in v['scan_in']),'Scan test vector')
        before=dict(state);scan_out=[before[g[-1]] for g in groups]
        for i,g in enumerate(groups):
            for j,f in enumerate(g):state[f]=0 if v['reset'] else (v['scan_in'][i] if j==0 else before[g[j-1]]) if v['scan_enable'] else v['functional_d'][f]
        rows.append(dict(scan_out=scan_out,state=dict(state)))
    return dict(scope='explicit synchronous register-bank scan mux insertion and functional/shift/reset replay; no actual cell library',chains=groups,wiring=wiring,trace=rows)

@_eda_instrument("fpga_dft030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'netlist','k','scan'},'FPGA/DFT schema')
    r=dict(fpga=map_luts(spec['netlist'],spec['k']),dft=scan_insert(spec['scan']));dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',r)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
@_eda_instrument("fpga_dft030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
