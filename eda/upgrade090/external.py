"""Independent Xyce solver and SymPy SAT comparisons on explicit research fixtures.
No laboratory, foundry, ISO or independent product certification is asserted.
"""
from typing import Any as _EDAAny
import csv,hashlib,itertools,math,os,subprocess,tempfile
from pathlib import Path
import numpy as np
from ..spec import require

XYCE=Path(__file__).resolve().parents[2]/'third_party/qualification080/xyce-rpm/usr/local/XyceNF_7.10/bin/Xyce'

def xyce_rc(R: '_EDAAny',C: '_EDAAny',level: '_EDAAny',duration: '_EDAAny',step: '_EDAAny',threshold: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..upgrade089.ams import event_rc
    require(all(math.isfinite(x) and x>0 for x in (R,C,level,duration,step)) and 0<threshold<level and 10<=duration/step<=100000,"RC benchmark budget")
    require(XYCE.is_file(),"Independent Xyce binary unavailable")
    rise=min(step*1e-4,R*C*1e-5)
    deck=f"""Independent RC waveform benchmark
Vin in 0 PULSE(0 {level:.17g} 0 {rise:.17g} {rise:.17g} {duration*2:.17g} {duration*4:.17g})
R1 in out {R:.17g}
C1 out 0 {C:.17g} IC=0
.TRAN {step:.17g} {duration:.17g} UIC
.PRINT TRAN FORMAT=CSV V(out)
.END
"""
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);(p/'rc.cir').write_text(deck)
        r=subprocess.run([str(XYCE),'-o','reference','rc.cir'],cwd=p,capture_output=True,text=True,timeout=90)
        require(r.returncode==0 and 'error' not in r.stderr.lower(),"Xyce reference execution rejected")
        files=list(p.glob('*.csv'))+list(p.glob('*.prn'));require(len(files)==1,"Unique Xyce transient output")
        rows=[]
        with files[0].open() as f:
            if files[0].suffix=='.prn':
                header=f.readline().split();parsed=(dict(zip(header,line.split())) for line in f if line.strip() and line.split()[0].isdigit())
            else:parsed=csv.DictReader(f)
            for row in parsed:
                row={k.strip().upper():v for k,v in row.items() if k}
                if row.get('TIME') is None or row.get('V(OUT)') is None:continue
                rows.append((float(row['TIME']),float(row['V(OUT)'])))
        require(len(rows)>=10,"Xyce time series")
        a=np.asarray(rows,float);require(np.isfinite(a).all() and np.all(np.diff(a[:,0])>=0),"Xyce time series order")
        # Remove any duplicated initial timestamp, evaluate the independent
        # exact RC event kernel at the solver's actual sample times.
        t,ix=np.unique(a[:,0],return_index=True);v=a[ix,1]
        if t[0]>0:t=np.r_[0.,t];v=np.r_[0.,v]
        local=event_rc(t.tolist(),[level]*(len(t)-1),R,C,0,threshold)
        y=np.asarray(local['voltage']);error=float(np.linalg.norm(y-v)/max(np.linalg.norm(v),1e-30))
        cross=next((float(t[j]+(threshold-v[j])*(t[j+1]-t[j])/(v[j+1]-v[j])) for j in range(len(t)-1) if v[j]<threshold<=v[j+1]),None)
        local_cross=local['crossings'][0]['time'] if local['crossings'] else None
        return dict(engine='XyceNF 7.10.0',engine_sha256=hashlib.sha256(XYCE.read_bytes()).hexdigest(),deck_sha256=hashlib.sha256(deck.encode()).hexdigest(),samples=len(t),relative_error=error,grade=100*max(0.,1-error),reference_threshold_s=cross,local_threshold_s=local_cross,scope='independent simulated RC waveform; no measured or full mixed-signal signoff')

def formal_sat(inputs: '_EDAAny',first: '_EDAAny',second: '_EDAAny',outputs: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Independent SymPy SAT proof cross-checks the EDA exhaustive engine."""
    import sympy as sp
    from sympy.logic.inference import satisfiable
    from ..upgrade086.digital import equivalence
    require(1<=len(inputs)<=12 and len(inputs)==len(set(inputs)) and len(first)<=500 and len(second)<=500 and len(outputs)>0,"Formal benchmark budget")
    syms={k:sp.Symbol('input_'+str(i)) for i,k in enumerate(inputs)}
    clauses=[];serial=0
    def new() -> '_EDAAny':
        nonlocal serial
        serial+=1
        return sp.Symbol('gate_'+str(serial))
    def clause(*v: '_EDAAny') -> None:clauses.append(sp.Or(*v))
    N=sp.Not
    def buf(z: '_EDAAny',a: '_EDAAny',neg: 'bool'=False) -> None:
        a=N(a) if neg else a;clause(N(z),a);clause(z,N(a))
    def xor(z: '_EDAAny',a: '_EDAAny',b: '_EDAAny') -> None:
        clause(a,b,N(z));clause(N(a),N(b),N(z));clause(a,N(b),z);clause(N(a),b,z)
    def expr(net: '_EDAAny') -> 'list[_EDAAny]':
        values=dict(syms)
        for name,op,ins in net:
            require(name not in values and ins and all(x in values for x in ins),"Topological gate")
            terms=[values[x] for x in ins];v=new()
            if op in ('BUF','NOT'):
                require(len(terms)==1,"Unary gate");buf(v,terms[0],op=='NOT')
            else:
                require(len(terms)>=2 and op in ('AND','NAND','OR','NOR','XOR','XNOR'),"Gate operator")
                inverted=op in ('NAND','NOR','XNOR');z=new() if inverted else v
                if op in ('AND','NAND'):
                    for t in terms:clause(N(z),t)
                    clause(z,*(N(t) for t in terms))
                elif op in ('OR','NOR'):
                    for t in terms:clause(z,N(t))
                    clause(N(z),*terms)
                else:
                    prev=terms[0]
                    for i,t in enumerate(terms[1:]):
                        q=z if i==len(terms)-2 else new();xor(q,prev,t);prev=q
                if inverted:buf(v,z,True)
            values[name]=v
        require(all(k in values for k in outputs),"Output identity")
        return [values[k] for k in outputs]
    A,B=expr(first),expr(second)
    diff=[]
    for a,b in zip(A,B):
        q=new();xor(q,a,b);diff.append(q)
    clause(*diff)
    formula=sp.And(*clauses)
    witness=satisfiable(formula,algorithm='dpll2');independent=witness is False
    local=equivalence(inputs,first,second,outputs)
    return dict(independent_equivalent=independent,local_equivalent=local['equivalent'],agreement=independent==local['equivalent'],witness=None if independent else {k:bool(witness.get(v,False)) for k,v in syms.items()},engine='SymPy DPLL2 SAT',scope='bounded combinational gate equivalence; no HDL sequential signoff')

def calibrate_mos(vgs: '_EDAAny',vds: '_EDAAny',ids: '_EDAAny',evaluate: '_EDAAny',initial: '_EDAAny',bounds: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Explicit bounded parameter calibration; callable engine is passed by local code only.
    Fit and validation are separated using deterministic held-out records.
    """
    from scipy.optimize import least_squares
    vg,vd,y=map(lambda z:np.asarray(z,float),(vgs,vds,ids));p=np.asarray(initial,float)
    require(vg.ndim==1 and vg.shape==vd.shape==y.shape and len(vg)>=max(12,4*len(p)) and np.isfinite(y).all() and len(p)<=30,"Calibration data")
    held=np.arange(len(y))%4==0;train=~held;scale=max(np.max(np.abs(y)),1e-30)
    def residual(x: '_EDAAny') -> '_EDAAny':
        pred=np.asarray(evaluate(vg[train],vd[train],x),float);require(pred.shape==y[train].shape and np.isfinite(pred).all(),"Calibration simulator failure")
        return (pred-y[train])/scale
    r=least_squares(residual,p,bounds=bounds,ftol=1e-11,xtol=1e-11,gtol=1e-11,max_nfev=500)
    require(r.success and np.linalg.matrix_rank(r.jac)==len(p),"Unidentifiable fit")
    pred=np.asarray(evaluate(vg[held],vd[held],r.x));e=float(np.linalg.norm(pred-y[held])/max(np.linalg.norm(y[held]),1e-30))
    return dict(parameters=r.x.tolist(),training_count=int(train.sum()),heldout_count=int(held.sum()),heldout_relative_error=e,heldout_grade=100*max(0,1-e),scope='calibration engine; actual model card and measurements must be provided')

def bsim3_sweep(vth0: '_EDAAny',u0: '_EDAAny',drain_v: 'float'=1.) -> 'dict[_EDAAny, _EDAAny]':
    """Fresh built-in Xyce BSIM3 sweep (level 9); no licensed foundry card used."""
    require(.05<=vth0<=1.2 and 10<=u0<=1500 and .05<=drain_v<=2,"BSIM3 parameter bounds")
    deck=f"""BSIM3 research calibration fixture
Vg g 0 0
Vd d 0 {drain_v:.17g}
M1 d g 0 0 nmod L=1u W=10u
.MODEL nmod NMOS LEVEL=9 VTH0={vth0:.17g} U0={u0:.17g} TOX=1e-8
.DC Vg 0.1 1.5 0.1
.PRINT DC FORMAT=CSV V(g) I(Vd)
.END
"""
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);(p/'b.cir').write_text(deck);proc=subprocess.run([str(XYCE),'-o','reference','b.cir'],cwd=p,capture_output=True,text=True,timeout=60)
        text=proc.stdout+proc.stderr
        require(proc.returncode==0 and 'M level 9 (BSIM3)' in text and 'parameter ignored' not in text.lower(),"BSIM3 engine rejected")
        files=list(p.glob('*.prn'))+list(p.glob('*.csv'));require(len(files)==1,"BSIM3 output")
        with files[0].open() as f:
            if files[0].suffix=='.prn':
                head=f.readline().split();parsed=(dict(zip(head,line.split())) for line in f if line.strip() and line.split()[0].isdigit())
            else:parsed=csv.DictReader(f)
            a=[(float(row['V(G)']),-float(row['I(VD)'])) for row in parsed if row.get('V(G)')]
        require(len(a)==15 and np.isfinite(a).all(),"BSIM3 sweep coverage")
        return dict(vgs_V=[x for x,y in a],ids_A=[y for x,y in a],drain_V=drain_v,deck_sha256=hashlib.sha256(deck.encode()).hexdigest(),scope='native Xyce BSIM3 research card')
def bsim3_calibrate(reference: 'list[_EDAAny]',initial: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Calibrate VTH0/U0 on two bias sweeps; held-out voltage points are not fit."""
    from scipy.optimize import least_squares
    require(type(reference) is list and 1<=len(reference)<=4 and len(initial)==2,"Reference sweep data")
    drains=[r['drain_V'] for r in reference];require(len(set(drains))==len(drains),"Duplicate drain bias")
    y=[]
    for r in reference:
        require(np.allclose(r['vgs_V'],np.linspace(.1,1.5,15),rtol=0,atol=1e-8) and len(r['ids_A'])==15 and np.isfinite(r['ids_A']).all(),"BSIM3 grid")
        y.extend(r['ids_A'])
    y=np.asarray(y,float);held=np.arange(len(y))%4==0;train=~held;scale=max(np.max(abs(y)),1e-30)
    def evaluate(p: '_EDAAny') -> '_EDAAny':
        return np.concatenate([bsim3_sweep(float(p[0]),float(p[1]),float(d))['ids_A'] for d in drains])
    def fun(p: '_EDAAny') -> '_EDAAny':return (evaluate(p)[train]-y[train])/scale
    r=least_squares(fun,initial,bounds=([.05,10],[1.2,1500]),x_scale=[.5,400],diff_step=1e-4,max_nfev=100,ftol=1e-10,gtol=1e-10,xtol=1e-10)
    require(r.success and np.linalg.matrix_rank(r.jac)==2,"BSIM3 parameter fit failed or unidentifiable")
    pred=evaluate(r.x);error=float(np.linalg.norm(pred[held]-y[held])/max(np.linalg.norm(y[held]),1e-30))
    return dict(vth0=float(r.x[0]),u0=float(r.x[1]),grade=100*max(0,1-error),heldout_relative_error=error,training_points=int(train.sum()),heldout_points=int(held.sum()),engine='Xyce native BSIM3 level 9',scope='fit to supplied bias data; synthetic fixtures are not foundry measurements')

def xyce_electrothermal(ambient: '_EDAAny',Rth: '_EDAAny',conductance: '_EDAAny',tempco: '_EDAAny',maximum: '_EDAAny',points: 'int') -> 'dict[_EDAAny, _EDAAny]':
    """Independent lumped electrothermal DC solution in electrical analogy.
    Thermal node voltage represents temperature rise; current represents power.
    """
    from ..upgrade088.physics import electrothermal_device
    require(ambient>0 and Rth>0 and conductance>0 and tempco>=0 and maximum>0 and type(points) is int and 5<=points<=100 and Rth*conductance*tempco*maximum**2<.9,"Stable electrothermal reference")
    deck=f"""Independent electrothermal analogue
Vb d 0 0
Bload d 0 I={{{conductance:.17g}*(1+{tempco:.17g}*V(t))*V(d)}}
Bheat 0 t I={{{conductance:.17g}*(1+{tempco:.17g}*V(t))*V(d)*V(d)}}
Rth t 0 {Rth:.17g}
.DC Vb 0 {maximum:.17g} {maximum/(points-1):.17g}
.PRINT DC FORMAT=CSV V(d) V(t) I(Vb)
.END
"""
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);(p/'et.cir').write_text(deck);r=subprocess.run([str(XYCE),'-o','reference','et.cir'],cwd=p,capture_output=True,text=True,timeout=60)
        require(r.returncode==0 and 'error' not in r.stderr.lower(),"Reference electrothermal failure")
        files=list(p.glob('*.prn'))+list(p.glob('*.csv'));require(len(files)==1,"Electrothermal output")
        with files[0].open() as f:
            if files[0].suffix=='.prn':
                header=f.readline().split();rows=(dict(zip(header,line.split())) for line in f if line.strip() and line.split()[0].isdigit())
            else:rows=csv.DictReader(f)
            a=np.asarray([(float(x['V(D)']),float(x['V(T)']),-float(x['I(VB)'])) for x in rows if x.get('V(D)')],float)
        require(a.shape==(points,3) and np.isfinite(a).all(),"Reference sweep shape")
        expected=electrothermal_device(a[:,0].tolist(),ambient,Rth,conductance,tempco)
        truth=np.column_stack([a[:,1],a[:,2]]);local=np.column_stack([np.array(expected['temperature'])-ambient,expected['current']]);errors=np.linalg.norm(truth-local,axis=0)/np.maximum(np.linalg.norm(truth,axis=0),1e-30);err=float(errors.max())
        return dict(samples=points,temperature_rise_relative_error=float(errors[0]),current_relative_error=float(errors[1]),grade=100*max(0,1-err),deck_sha256=hashlib.sha256(deck.encode()).hexdigest(),scope='independent Xyce lumped electrothermal analogue; no laboratory measurement or distributed field validation')
