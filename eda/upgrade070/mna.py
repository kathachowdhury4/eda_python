"""Nonlinear RLCVI + reduced compact device circuit solver.
Three-terminal current and charge Jacobians from the original reduced device
kernels, modified nodal analysis, Newton line search, DC/AC/implicit transient.
No exact SPICE model release, Verilog-A, foundry PDK or unrestricted netlists.
"""
from typing import Any as _EDAAny
import math,re
import numpy as np
from scipy.linalg import solve as dense_solve
from ..compact_research import MODELS
from ..upgrade056.device import evaluate
from ..errors import ValidationError,NumericalError

def require(x: '_EDAAny',msg: '_EDAAny') -> None:
    if not x:raise ValidationError(msg)
def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x)
def valid(x: '_EDAAny') -> '_EDAAny':return type(x) is str and re.fullmatch('[A-Za-z0-9_]{1,48}',x) is not None

class Circuit:
    def __init__(self: 'Circuit',spec: 'dict[_EDAAny, _EDAAny]') -> None:
        require(type(spec) is dict and set(spec)=={'elements','devices'},'Reduced circuit schema')
        elems=spec['elements'];devices=spec['devices']
        require(type(elems) is list and type(devices) is list and 1<=len(elems)+len(devices)<=200,'Circuit element budget')
        names=set();nodes={'0'}
        def name(n: '_EDAAny') -> None:
            require(valid(n) and n not in names,'Duplicate or invalid element name');names.add(n)
        self.elements=[];self.devices=[]
        for e in elems:
            require(type(e) is dict and {'name','kind','a','b','value'}<=set(e) and set(e)<={'name','kind','a','b','value','waveform','ac_magnitude','ac_phase_deg','control_p','control_n','control_branch'},'Linear element schema')
            name(e['name']);k=e['kind'];a,b=e['a'],e['b'];v=e['value']
            require(k in ('R','L','C','I','V','G','E','F','H') and valid(a) and valid(b) and a!=b and finite(v) and (k in ('I','V','G','E','F','H') or v>0),'Invalid linear element')
            if 'waveform' in e:
                w=e['waveform'];require(k in ('I','V') and type(w) is list and 1<=len(w)<=10000 and all(type(row) is list and len(row)==2 and all(finite(x) for x in row) for row in w) and w[0][0]==0 and all(a[0]<b[0] for a,b in zip(w,w[1:])),'Invalid piecewise linear source')
            if 'ac_magnitude' in e or 'ac_phase_deg' in e:require(k in ('I','V') and finite(e.get('ac_magnitude',0.)) and e.get('ac_magnitude',0.)>=0 and finite(e.get('ac_phase_deg',0.)),'Invalid AC source')
            controls=set(e)&{'control_p','control_n','control_branch'}
            if k in ('G','E'):
                require(controls=={'control_p','control_n'} and valid(e['control_p']) and valid(e['control_n']) and e['control_p']!=e['control_n'],'Voltage control nodes')
                nodes|={e['control_p'],e['control_n']}
            elif k in ('F','H'):require(controls=={'control_branch'} and valid(e['control_branch']),'Current control branch')
            else:require(not controls,'Unexpected control terminals')
            self.elements.append(dict(e));nodes|={a,b}
        for d in devices:
            require(type(d) is dict and {'name','family_id','terminals','parameters'}<=set(d)<={'name','family_id','terminals','parameters','revision','parasitics'},'Compact-device schema')
            name(d['name']);fid=d['family_id'];pins=d['terminals'];require(type(fid) is str and fid in MODELS and type(pins) is list and len(pins)==3 and all(valid(x) for x in pins) and len(set(pins))==3,'Three distinct control/output/return nodes required')
            require(type(d['parameters']) is dict,'Device parameters');params=MODELS[fid].params(d['parameters'])
            revision=d.get('revision','RCD-U056');require(revision in ('RCD-U056','RCD-U077'),'Original reduced device revision required')
            require(revision=='RCD-U077' or 'parasitics' not in d,'Parasitics require U077 compact revision')
            if revision=='RCD-U077':
                from ..upgrade077.device import parasitics
                parasitics(d.get('parasitics'))
            self.devices.append({**d,'parameters':params,'revision':revision});nodes.update(pins)
        # Reject floating networks before a zero residual can mask a singular topology.
        adjacency={n:set() for n in nodes}
        for e in self.elements:
            if e['kind'] in ('R','V','L','E','H'):
                adjacency[e['a']].add(e['b']);adjacency[e['b']].add(e['a'])
        for d in self.devices:
            a,b,c=d['terminals'];adjacency[b].add(c);adjacency[c].add(b)
            # The control terminal may be insulated: never assume a DC path.
        seen={'0'};front=['0']
        while front:
            for n in adjacency[front.pop()]-seen:seen.add(n);front.append(n)
        require(seen==nodes,'Floating DC node or insulated gate without bias path')
        self.nodes=sorted(nodes-{'0'});self.idx={x:i for i,x in enumerate(self.nodes)}
        branches=[e for e in self.elements if e['kind'] in ('V','L','E','H')];self.branch={e['name']:len(self.nodes)+i for i,e in enumerate(branches)}
        self.N=len(self.nodes)+len(branches);require(1<=len(self.nodes)<=100 and self.N<=200,'MNA dimension budget')
        self.G=np.zeros((self.N,self.N));self.C=self.G.copy();self.source=[]
        def incidence(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
            q=np.zeros(self.N)
            if a!='0':q[self.idx[a]]=1
            if b!='0':q[self.idx[b]]=-1
            return q
        for e in self.elements:
            k=e['kind'];v=e['value'];w=incidence(e['a'],e['b'])
            if k=='R':self.G+=np.outer(w,w)/v
            elif k=='C':self.C+=np.outer(w,w)*v
            elif k=='I':self.source.append((e,-w))
            elif k=='G':
                u=incidence(e['control_p'],e['control_n']);self.G+=v*np.outer(w,u)
            elif k=='F':
                require(e['control_branch'] in self.branch,'Unknown current-sense branch')
                self.G[:,self.branch[e['control_branch']]]+=v*w
            else:
                j=self.branch[e['name']];self.G[:,j]+=w;self.G[j,:]+=w
                if k=='V':
                    unit=np.zeros(self.N);unit[j]=1;self.source.append((e,unit))
                elif k=='L':self.C[j,j]=-v
                elif k=='E':
                    self.G[j,:]-=v*incidence(e['control_p'],e['control_n'])
                elif k=='H':
                    require(e['control_branch'] in self.branch and self.branch[e['control_branch']]!=j,'Invalid current-sense branch')
                    self.G[j,self.branch[e['control_branch']]]-=v
        self.stamps=[]
        for d in self.devices:
            B=np.zeros((self.N,3))
            for j,p in enumerate(d['terminals']):
                if p!='0':B[self.idx[p],j]=1
            self.stamps.append((d,B))
    def z(self: 'Circuit',time: '_EDAAny'=None,ac: 'bool'=False) -> '_EDAAny':
        out=np.zeros(self.N,dtype=complex if ac else float)
        for e,vec in self.source:
            if ac:
                value=e.get('ac_magnitude',0.)*np.exp(1j*math.pi*e.get('ac_phase_deg',0.)/180)
            elif time is not None and 'waveform' in e:
                w=np.array(e['waveform']);value=np.interp(time,w[:,0],w[:,1])
            else:value=e['value']
            out+=vec*value
        return out
    def nonlinear(self: 'Circuit',x: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        I=np.zeros(self.N);Q=np.zeros(self.N);J=np.zeros((self.N,self.N));C=J.copy();data={}
        for d,B in self.stamps:
            v=B.T@x;p=d['parameters'].copy();gate='vbe' if 'vbe' in p else 'vgs';out='vce' if 'vbe' in p else 'vds'
            p[gate]=float(v[0]-v[2]);p[out]=float(v[1]-v[2])
            if d['revision']=='RCD-U077':
                from ..upgrade077.device import evaluate as upgraded
                dev=upgraded(d['family_id'],p,0.,d.get('parasitics'))
            else:dev=evaluate(d['family_id'],p,0.)
            current=np.asarray(dev['currents_a']);charge=np.asarray(dev['terminal_charges_c']);g=np.asarray(dev['conductance_matrix_s']);c=np.asarray(dev['capacitance_matrix_f'])
            require(abs(current.sum())<=1e-12*max(1.,np.max(abs(current))) and abs(charge.sum())<=1e-12*max(1.,np.max(abs(charge))),'Device terminal conservation')
            I+=B@current;Q+=B@charge;J+=B@g@B.T;C+=B@c@B.T
            data[d['name']]={'family_id':d['family_id'],'revision':d['revision'],'currents_a':current.tolist(),'charges_c':charge.tolist(),'power_w':dev['metrics']['power_w'],'control_voltage_v':p[gate],'output_voltage_v':p[out]}
        return I,Q,J,C,data
    def initial(self: 'Circuit',node_voltages: '_EDAAny'=None) -> '_EDAAny':
        x=np.zeros(self.N)
        if node_voltages is not None:
            require(type(node_voltages) is dict and set(node_voltages)<=set(self.nodes) and all(finite(v) for v in node_voltages.values()),'Invalid initial node bias')
            for n,v in node_voltages.items():x[self.idx[n]]=v
        else:
            try:x=dense_solve(self.G,self.z(),assume_a='gen',check_finite=True)
            except (ValueError, np.linalg.LinAlgError):pass
        return x
    def residual(self: 'Circuit',x: '_EDAAny',z: '_EDAAny',previous: '_EDAAny'=None,dt: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
        i,q,j,c,data=self.nonlinear(x);linear=self.G@x;F=linear+i-z;J=self.G+j;scale=np.maximum(np.maximum(abs(linear),abs(i)),abs(z))
        if previous is not None:
            old,oldq=previous;dyn=(self.C@(x-old)+q-oldq)/dt;F+=dyn;J=J+(self.C+c)/dt;scale=np.maximum(scale,abs(dyn))
        scale=np.maximum(scale,1e-10)
        return F,J,scale,q,data
    def newton(self: 'Circuit',x: '_EDAAny',z: '_EDAAny',previous: '_EDAAny'=None,dt: '_EDAAny'=None,rtol: 'float'=1e-9,atol: 'float'=1e-12,max_iter: 'int'=80) -> 'tuple[_EDAAny, ...]':
        x=np.asarray(x,dtype=float).copy();history=[]
        for it in range(max_iter):
            try:F,J,S,q,data=self.residual(x,z,previous,dt)
            except (ValueError,OverflowError) as e:raise ValidationError('Initial or iterated bias outside reduced-model envelope; supply valid node biases') from e
            require(np.isfinite(F).all() and np.isfinite(J).all() and np.isfinite(S).all(),'Nonfinite MNA state')
            score=float(np.max(np.abs(F)/(atol+rtol*S)));history.append(score)
            if score<=1:
                # A solution to a singular system is not a unique operating point.
                scaled=J/np.maximum(np.max(abs(J),axis=1,keepdims=True),1e-300)
                scaled=scaled/np.maximum(np.max(abs(scaled),axis=0,keepdims=True),1e-300)
                if np.linalg.matrix_rank(scaled)<self.N:raise NumericalError('Rank-deficient MNA Jacobian')
                return x,q,data,history,F
            try:step=dense_solve(J,-F,assume_a='gen',check_finite=True)
            except Exception as e:raise NumericalError('Singular nonlinear MNA Jacobian') from e
            w=1.
            for _ in range(35):
                y=x+w*step
                try:fy,_,sy,_,_=self.residual(y,z,previous,dt)
                except (ValueError,OverflowError):w*=.5;continue
                if np.max(np.abs(fy)/(atol+rtol*S))<score:x=y;break
                w*=.5
            else:raise NumericalError('Nonlinear MNA Newton line search failed')
        raise NumericalError('Nonlinear MNA iteration limit')
    def display(self: 'Circuit',x: '_EDAAny') -> 'dict[str, _EDAAny]':return {'node_voltages_v':{k:float(x[j]) for k,j in self.idx.items()},'branch_currents_a':{k:float(x[j]) for k,j in self.branch.items()}}
    def dc(self: 'Circuit',initial_node_voltages: '_EDAAny'=None,time: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
        x,q,data,h,F=self.newton(self.initial(initial_node_voltages),self.z(time))
        return x,q,{'status':'PASS',**self.display(x),'device_states':data,'newton_iterations':len(h),'scaled_residual_history':h,'max_absolute_residual':float(np.max(abs(F)))}
    def ac(self: 'Circuit',frequencies_hz: 'list[_EDAAny]',initial_node_voltages: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
        require(type(frequencies_hz) is list and 1<=len(frequencies_hz)<=10000 and all(finite(f) and f>0 for f in frequencies_hz),'AC frequency list')
        x,_,dc=self.dc(initial_node_voltages);_,_,g,c,_=self.nonlinear(x);rows=[];z=self.z(ac=True)
        for f in frequencies_hz:
            A=self.G+g+2j*math.pi*f*(self.C+c)
            try:v=dense_solve(A,z,assume_a='gen')
            except Exception as e:raise NumericalError('Singular small-signal MNA') from e
            residual=float(np.linalg.norm(A@v-z)/max(np.linalg.norm(z),1e-30));require(np.isfinite(v).all() and residual<1e-7,'AC residual')
            rows.append({'frequency_hz':f,'node_voltages':{k:{'real_v':float(v[j].real),'imag_v':float(v[j].imag),'magnitude_v':float(abs(v[j])),'phase_deg':float(np.angle(v[j],deg=True))} for k,j in self.idx.items()},'relative_residual':residual})
        return {'status':'PASS','dc':dc,'rows':rows,'scope':'small-signal linearization using charge and current Jacobians at a converged DC bias'}
    def transient(self: 'Circuit',duration_s: '_EDAAny',dt_s: '_EDAAny',initial_node_voltages: '_EDAAny'=None,adaptive: 'bool'=True,rtol: 'float'=1e-3,atol_v: 'float'=1e-6,atol_a: 'float'=1e-9,max_steps: 'int'=10000) -> 'dict[str, _EDAAny]':
        require(all(finite(v) and v>0 for v in (duration_s,dt_s,rtol,atol_v,atol_a)) and type(adaptive) is bool and type(max_steps) is int and 1<=max_steps<=20000,'Transient controls')
        x,q,dc=self.dc(initial_node_voltages,time=0.);t=0.;history=[{'time_s':t,**self.display(x)}];accepted=0;rejected=0
        breakpoints=sorted({row[0] for e in self.elements for row in e.get('waveform',[]) if 0<row[0]<duration_s})+[duration_s]
        step=min(dt_s,duration_s);minstep=duration_s*1e-12
        while t<duration_s-1e-15*duration_s:
            require(accepted+rejected<max_steps,'Adaptive transient step budget')
            target=next(b for b in breakpoints if b>t+1e-15*duration_s)
            h=min(step,target-t)
            try:
                full,qf,df,hist,ff=self.newton(x,self.z(t+h),(x,q),h)
                if adaptive:
                    half,qh,_,_,_=self.newton(x,self.z(t+h/2),(x,q),h/2)
                    two,qt,data,hist,ff=self.newton(half,self.z(t+h),(half,qh),h/2)
                    # Different absolute tolerances for voltages and branch currents.
                    abs_tol=np.full(self.N,atol_v);abs_tol[len(self.nodes):]=atol_a
                    err=float(np.max(abs(two-full)/(abs_tol+rtol*np.maximum(abs(two),abs(full)))))
                else:two,qt,data,err=full,qf,df,0.
            except NumericalError:
                if not adaptive or h<=minstep:raise
                step=h/2;rejected+=1;continue
            if adaptive and err>1:
                step=max(minstep,h*max(.1,.8/math.sqrt(err)));rejected+=1
                if h<=minstep:raise NumericalError('Transient LTE tolerance unreachable')
                continue
            t+=h
            if abs(target-t)<=1e-14*duration_s:t=target
            x,q=two,qt;accepted+=1
            history.append({'time_s':t,**self.display(x),'device_states':data,'lte_score':err,'newton_iterations':len(hist),'max_absolute_residual':float(np.max(abs(ff)))})
            if adaptive:step=min(dt_s*10,h*min(2.,max(.5,.9/math.sqrt(max(err,1e-12)))))
        return {'status':'PASS','dc':dc,'accepted_steps':accepted,'rejected_steps':rejected,'rows':history,'scope':'charge-conservative backward Euler MNA with optional step doubling and piecewise-linear independent sources; no foundry deck or general SPICE netlist'}
