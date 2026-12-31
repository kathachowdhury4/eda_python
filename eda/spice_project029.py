"""Bounded SPICE RLCVI parser, linear modified nodal DC/AC/transient and thermal noise.
Independent sources (constant real amplitudes) only; no general SPICE grammar or device decks.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import re,math,json,hashlib,argparse
from pathlib import Path
import numpy as np
from .spec import require,ValidationError,clean
from .circuits import mna
SUFFIX={'':1.,'t':1e12,'g':1e9,'meg':1e6,'k':1e3,'m':1e-3,'u':1e-6,'n':1e-9,'p':1e-12,'f':1e-15}
def number(s: '_EDAAny') -> '_EDAAny':
    m=re.fullmatch(r'([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)(meg|[tgkmunpf])?',s.lower());require(m is not None,'Unsupported numeric literal')
    v=float(m[1])*SUFFIX[m[2] or ''];require(math.isfinite(v),'Finite numeric value');return v
def parse(text: 'str') -> 'list[_EDAAny]':
    require(type(text)is str and len(text)<=100000,'Netlist text budget');elements=[];names=set();ended=False
    for line in text.splitlines():
        row=line.strip()
        if not row or row.startswith('*'):continue
        require(not ended,'Statements after .end')
        if row.lower()=='.end':ended=True;continue
        p=row.split();require(len(p) in (4,5),'RLCVI name node node value only')
        nm,a,b=p[0].lower(),p[1].lower(),p[2].lower();kind=nm[0].upper() if nm else '';require(kind in 'RLCVI' and len(nm)>1 and nm not in names and a!=b and re.fullmatch(r'[a-z0-9_]+',a) and re.fullmatch(r'[a-z0-9_]+',b),'Unique element and simple nodes');names.add(nm)
        require(len(p)==4 or kind in ('V','I') and p[3].lower() in ('dc','ac'),'Source literal')
        if len(p)==5: require(p[3].lower() in ('dc','ac'),'Source token')
        value=number(p[-1]);require(kind in ('I','V') or value>0,'Positive passive value');elements.append(dict(type=kind,a=a,b=b,value=value))
    require(ended and 1<=len(elements)<=250,'Netlist ends with .end and contains elements');return elements
def matrices(elements: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    names=sorted({e[k] for e in elements for k in ('a','b') if e[k]!='0'});require('0' in {e[k] for e in elements for k in ('a','b')} and names,'Ground required')
    idx={n:i for i,n in enumerate(names)};branches=[e for e in elements if e['type'] in ('V','L')];n=len(names)+len(branches);G=np.zeros((n,n));C=G.copy();z=np.zeros(n);bindex=len(names)
    def incidence(e: '_EDAAny') -> '_EDAAny':
        w=np.zeros(n)
        for key,sign in (('a',1),('b',-1)):
            if e[key]!='0':w[idx[e[key]]]+=sign
        return w
    for e in elements:
        w=incidence(e);k=e['type'];v=e['value']
        if k=='R':G+=np.outer(w,w)/v
        elif k=='C':C+=np.outer(w,w)*v
        elif k=='I':z-=w*v
        else:
            G[:,bindex]+=w;G[bindex,:]+=w
            if k=='V':z[bindex]=v
            else:C[bindex,bindex]=-v
            bindex+=1
    return names,G,C,z
def solve(A: '_EDAAny',b: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    try:x=np.linalg.solve(A,b)
    except np.linalg.LinAlgError as e:raise ValidationError('Singular circuit matrix') from e
    require(np.isfinite(x).all(),'Invalid circuit response');err=float(np.max(abs(A@x-b)));require(err<=1e-8*max(1.,np.max(abs(b))),'MNA residual');return x,err
def run(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'netlist','analysis','probe','controls'},'SPICE project schema')
    e=parse(spec['netlist']);names,G,C,z=matrices(e);probe=spec['probe'];require(probe in names,'Probe node');i=names.index(probe);mode=spec['analysis'];d=spec['controls'];require(isinstance(d,dict),'Controls')
    # Literal value is used as amplitude for the selected analysis; reject explicit AC/DC mismatch.
    for line in spec['netlist'].splitlines():
        p=line.split()
        if len(p)==5 and p[0] and p[0][0].upper() in ('I','V'):
            require((p[3].lower()=='ac')==(mode in ('ac','noise')),'Explicit source qualifier does not match analysis')
    if mode=='dc':
        require(not d,'DC controls');x,err=solve(G,z);return clean(dict(probe_v=x[i],node_voltages=dict(zip(names,x[:len(names)])),residual=err))
    if mode in ('ac','noise'):
        require(set(d)==({'frequencies_hz'} if mode=='ac' else {'frequencies_hz','temperature_k'}),'Frequency controls');fs=d['frequencies_hz'];require(isinstance(fs,list) and 1<=len(fs)<=10000 and all(type(f) in (int,float) and 0<f<1e18 for f in fs),'Positive frequency list')
        if mode=='noise':require(type(d['temperature_k']) in (int,float) and 0<d['temperature_k']<1e5,'Temperature')
        rows=[]
        for f in fs:
            A=G+2j*math.pi*f*C
            if mode=='ac':
                x,err=solve(A,z);rows.append(dict(frequency_hz=f,real_v=float(x[i].real),imag_v=float(x[i].imag),magnitude_v=float(abs(x[i])),residual=err))
            else:
                # Unit current transfer for each resistor with independent Johnson noise.
                total=0.
                for r in e:
                    if r['type']!='R':continue
                    w=np.zeros(len(z))
                    for k,sgn in [('a',1),('b',-1)]:
                        if r[k]!='0':w[names.index(r[k])]+=sgn
                    x,_=solve(A,w);total+=4*1.380649e-23*d['temperature_k']/r['value']*abs(x[i])**2
                rows.append(dict(frequency_hz=f,voltage_psd_v2_hz=total))
        return clean(dict(rows=rows))
    require(mode=='transient' and set(d)=={'dt_s','source_scale'},'Transient controls');dt=d['dt_s'];sc=d['source_scale']
    require(type(dt) in (int,float) and 0<dt<1e6 and isinstance(sc,list) and 1<=len(sc)<=10000 and all(type(x) in (int,float) and math.isfinite(x) for x in sc),'Time/source controls')
    # backward Euler with zero prehistory and user-provided common source scale.
    A=G+C/dt;x=np.zeros(len(z));rows=[dict(time_s=0.,probe_v=0.,residual=0.)]
    from scipy.linalg import lu_factor,lu_solve
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        try:lu=lu_factor(A)
        except (ValueError,Warning) as ex:raise ValidationError('Singular transient matrix') from ex
    for j,s in enumerate(sc,1):
        b=z*s+C@x/dt;x=lu_solve(lu,b);require(np.isfinite(x).all(),'Invalid transient');err=float(np.max(abs(A@x-b)));require(err<=1e-8*max(1.,np.max(abs(b))),'Transient MNA residual');rows.append(dict(time_s=j*dt,probe_v=float(x[i]),residual=err))
    return dict(rows=rows,scope='linear RLC backward Euler, zero initial storage, common source waveform')
@_eda_instrument("spice_project029.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    r=run(spec);dest=Path(dest);require(not dest.exists(),'New output dir');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',r)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
@_eda_instrument("spice_project029.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
