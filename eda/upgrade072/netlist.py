"""Hierarchical, parameterized SPICE-like parsing into reduced MNA.
No external file directives, scripting, proprietary device cards or arbitrary
Verilog-A. Includes RLCVI, E/G/F/H and explicit original RCD family devices.
"""
from typing import Any as _EDAAny
import ast,re,math
import numpy as np
from ..errors import ValidationError
from ..upgrade070.mna import Circuit,require
from ..compact_research import MODELS

_NUM=re.compile(r'(?<![\w.])((?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)([A-Za-z]+)?')
_SUFFIX={'t':1e12,'g':1e9,'meg':1e6,'k':1e3,'m':1e-3,'u':1e-6,'n':1e-9,'p':1e-12,'f':1e-15}
_ID=re.compile('[A-Za-z_][A-Za-z0-9_]{0,31}$')
_NODE=re.compile('[A-Za-z0-9_]{1,32}$')
def identifier(s: '_EDAAny') -> '_EDAAny':return bool(_ID.fullmatch(s)) and '__' not in s
def numeric(s: 'str',env: '_EDAAny') -> '_EDAAny':
    require(type(s) is str and len(s)<=200,'Expression length')
    s=s.strip()
    if s.startswith('{') and s.endswith('}'):s=s[1:-1]
    def sub(m: '_EDAAny') -> '_EDAAny':
        suffix=m.group(2)
        if suffix:
            require(suffix.lower() in _SUFFIX,'Unknown SPICE number suffix')
            return f'({float(m.group(1))*_SUFFIX[suffix.lower()]!r})'
        return m.group(1)
    s=_NUM.sub(sub,s)
    try:tree=ast.parse(s,mode='eval')
    except SyntaxError as e:raise ValidationError('Malformed numeric expression') from e
    require(sum(1 for _ in ast.walk(tree))<=80,'Expression complexity')
    def ev(n: '_EDAAny') -> '_EDAAny':
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):return float(n.value)
        if isinstance(n,ast.Name) and n.id.lower() in env:return env[n.id.lower()]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):return ev(n.operand)*(1 if isinstance(n.op,ast.UAdd) else -1)
        if isinstance(n,ast.BinOp):
            a,b=ev(n.left),ev(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
            if isinstance(n.op,ast.Pow):
                require(abs(b)<=12 and (a>=0 or b.is_integer()),'Exponent outside expression scope');return a**b
        raise ValidationError('Unsupported numeric expression')
    try:v=ev(tree.body)
    except (ArithmeticError,OverflowError) as e:raise ValidationError('Invalid expression arithmetic') from e
    require(type(v) is float and math.isfinite(v) and abs(v)<=1e100,'Numeric expression range')
    return v

def tokens(line: '_EDAAny') -> '_EDAAny':
    # Keep brace expressions and PWL parentheses together; reject malformed.
    out=re.findall(r'\{[^{}]*\}|[^\s{}=]+(?:=\{[^{}]*\}|=[^\s{}]+)?',line)
    require(re.sub(r'\s+','',''.join(out))==re.sub(r'\s+','',line),'Malformed netlist tokens')
    return out

def assignments(items: '_EDAAny',env: '_EDAAny',override: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    target=dict(env);seen=set()
    for x in items:
        require('=' in x,'Parameter assignment required')
        k,v=x.split('=',1);k=k.lower();require(identifier(k) and k not in seen,'Invalid duplicate parameter');seen.add(k)
        target[k]=override[k] if override is not None and k in override else numeric(v,target)
    return target,seen

def frequency_grid(mode: '_EDAAny',n: '_EDAAny',lo: '_EDAAny',hi: '_EDAAny') -> '_EDAAny':
    require(n.is_integer() and 1<=n<=10000 and 0<lo<=hi,'AC analysis frequency controls')
    if mode=='lin':return np.linspace(lo,hi,int(n)).tolist()
    require(mode in ('dec','oct'),'Unsupported AC sweep type')
    mult=10 if mode=='dec' else 2;count=int(math.floor(math.log(hi/lo,mult)*n+1e-10))+1
    require(count<=10000,'AC frequency grid budget')
    out=(lo*mult**(np.arange(count)/n)).tolist()
    if out[-1]<hi*(1-1e-12):out.append(hi)
    return out

def parse(text: 'str') -> '_EDAAny':
    require(type(text) is str and 1<=len(text)<=250000,'Netlist text limit')
    lines=[]
    for raw in text.splitlines():
        line=raw.strip()
        if not line or line.startswith('*'):continue
        line=line.split(';',1)[0].strip()
        if not line:continue
        if line.startswith('+'):
            require(bool(lines),'Orphan continuation');lines[-1]+=' '+line[1:].strip()
        else:lines.append(line)
    require(1<=len(lines)<=5000,'Netlist line budget')
    # First line may be explicit title via .title; implicit unstructured title
    # not accepted to avoid silently discarding a malformed first component.
    root=[];sub={};models={};params={};analyses=[];current=None;ended=False
    for line in lines:
        # SPICE PWL(...) is normalized into the explicit pair sequence.
        # Parentheses inside brace expressions are preserved.
        if re.match(r'^[vViI][A-Za-z0-9_]*\s',line):
            line=re.sub(r'(?i)\bpwl\s*\(([^()]*)\)',lambda m:'PWL '+m.group(1).replace(',',' '),line)
        t=tokens(line);kw=t[0].lower()
        require(not ended,'Statements after .end')
        if kw=='.title':
            require(current is None,'Title not allowed inside subcircuit');continue
        if kw=='.end':
            require(current is None and len(t)==1,'Unexpected .end');ended=True;continue
        if kw=='.subckt':
            require(current is None and len(t)>=3 and identifier(t[1]),'Subcircuit header')
            name=t[1].lower();require(name not in sub,'Duplicate subcircuit')
            split=next((i for i,x in enumerate(t[2:],2) if x.lower()=='params:' or '=' in x),len(t))
            pins=[x.lower() for x in t[2:split]]
            defaults=t[split+1:] if split<len(t) and t[split].lower()=='params:' else t[split:]
            require(pins and all(_NODE.fullmatch(x) and x!='0' and '__' not in x for x in pins) and len(set(pins))==len(pins),'Subcircuit pins')
            sub[name]={'pins':pins,'defaults':defaults,'body':[]};current=name;continue
        if kw=='.ends':
            require(current is not None and (len(t)==1 or len(t)==2 and t[1].lower()==current),'Mismatched .ends');current=None;continue
        if current is not None:
            require(not kw.startswith('.') or kw=='.param','Unsupported subcircuit directive')
            sub[current]['body'].append(t);continue
        if kw=='.param':
            params,_=assignments(t[1:],params);continue
        if kw=='.model':
            require(len(t)>=4 and identifier(t[1]) and t[2].upper() in ('RCD','RCD077') and t[3].upper() in MODELS,'Only explicit original RCD or RCD077 family model cards supported')
            name=t[1].lower();require(name not in models,'Duplicate model')
            fid=t[3].upper();values,keys=assignments(t[4:],params)
            model_params={k:values[k] for k in keys};revision='RCD-U077' if t[2].upper()=='RCD077' else 'RCD-U056'
            from ..upgrade077.device import DEFAULT_PARASITICS,parasitics
            paras={k:model_params.pop(k) for k in list(model_params) if k in DEFAULT_PARASITICS}
            require(not paras or revision=='RCD-U077','Parasitic card requires RCD077')
            if revision=='RCD-U077':parasitics(paras)
            MODELS[fid].params(model_params)
            models[name]=(fid,model_params,revision,paras);continue
        if kw in ('.op','.ac','.tran','.dc','.noise'):
            analyses.append(t);continue
        require(not kw.startswith('.'),'Unsupported netlist directive')
        root.append(t)
    require(current is None,'Unterminated subcircuit')
    return _flatten_and_build(root, sub, models, params, analyses)


def _flatten_and_build(root: '_EDAAny', sub: '_EDAAny', models: '_EDAAny', params: '_EDAAny', analyses: '_EDAAny') -> 'dict[str, _EDAAny]':
    elements=[];devices=[];names=set()
    def flatten(body: '_EDAAny',env: '_EDAAny',mapping: '_EDAAny',prefix: '_EDAAny',stack: '_EDAAny') -> None:
        require(len(stack)<=12,'Maximum subcircuit recursion depth')
        env=dict(env)
        def nod(x: '_EDAAny') -> '_EDAAny':
            x=x.lower();require(_NODE.fullmatch(x) is not None and '__' not in x,'Invalid or reserved net node')
            return '0' if x=='0' else mapping.get(x,prefix+x)
        for t in body:
            if t[0].lower()=='.param':env,_=assignments(t[1:],env);continue
            name=prefix+t[0].lower();require(identifier(t[0]) and len(name)<=48 and name not in names,'Invalid, duplicate or overlength instance name');names.add(name)
            k=t[0][0].upper()
            if k=='X':
                split=next((i for i,x in enumerate(t[1:],1) if '=' in x),len(t))
                require(split>=3,'Subcircuit instance');subname=t[split-1].lower()
                require(subname in sub and subname not in stack,'Missing or recursive subcircuit')
                d=sub[subname];actual=t[1:split-1];require(len(actual)==len(d['pins']),'Subcircuit pin count')
                local_map=dict(zip(d['pins'],map(nod,actual)))
                override,override_keys=assignments(t[split:],env)
                local,default_keys=assignments(d['defaults'],env,{k:override[k] for k in override_keys})
                require(override_keys<=default_keys,'Unknown subcircuit override')
                flatten(d['body'],local,local_map,name+'__',stack+[subname]);continue
            require(len(elements)+len(devices)<200,'Flattened element limit')
            if k in ('M','Q'):
                require(len(t)>=5 and t[4].lower() in models,'Reduced device model reference')
                fid,base,revision,paras=models[t[4].lower()];bipolar='vbe' in MODELS[fid].params(None)
                require((k=='Q')==bipolar,'RCD device terminal convention mismatch')
                ext,keys=assignments(t[5:],env);p=dict(base,**{x:ext[x] for x in keys})
                MODELS[fid].params(p);devices.append({'name':name,'family_id':fid,'terminals':[nod(t[2]),nod(t[1]),nod(t[3])],'parameters':p,'revision':revision,**({'parasitics':paras} if revision=='RCD-U077' else {})});continue
            require(k in ('R','L','C','I','V','G','E','F','H') and len(t)>=4,'Unsupported element kind or syntax')
            e={'name':name,'kind':k,'a':nod(t[1]),'b':nod(t[2])}
            if k in ('R','L','C'):
                require(len(t)==4,'Passive element syntax');e['value']=numeric(t[3],env)
            elif k in ('G','E'):
                require(len(t)==6,'Voltage-controlled source syntax');e.update(control_p=nod(t[3]),control_n=nod(t[4]),value=numeric(t[5],env))
            elif k in ('F','H'):
                require(len(t)==5 and identifier(t[3]),'Current-controlled source syntax');e.update(control_branch=prefix+t[3].lower(),value=numeric(t[4],env))
            else:
                i=3;e['value']=0.;seen_source=set()
                if t[i].lower() not in ('dc','ac','pwl'):
                    e['value']=numeric(t[i],env);i+=1;seen_source.add('dc')
                while i<len(t):
                    tag=t[i].lower();i+=1;require(tag not in seen_source,'Duplicate source clause');seen_source.add(tag)
                    if tag=='dc':
                        require(i<len(t),'DC source value');e['value']=numeric(t[i],env);i+=1
                    elif tag=='ac':
                        require(i<len(t),'AC source value');e['ac_magnitude']=numeric(t[i],env);i+=1
                        if i<len(t) and t[i].lower() not in ('dc','pwl','ac'):e['ac_phase_deg']=numeric(t[i],env);i+=1
                    elif tag=='pwl':
                        # Explicit PWL time/voltage pairs without parentheses.
                        stop=next((j for j in range(i,len(t)) if t[j].lower() in ('dc','ac')),len(t));vals=[numeric(x,env) for x in t[i:stop]]
                        require(len(vals)>=2 and len(vals)%2==0,'PWL time/value pairs');e['waveform']=[vals[j:j+2] for j in range(0,len(vals),2)];i=stop
                    else:raise ValidationError('Unsupported independent source clause')
            elements.append(e)
    flatten(root,params,{},'',[])
    circuit={'elements':elements,'devices':devices};Circuit(circuit)
    output=[]
    for i,t in enumerate(analyses):
        kind=t[0][1:].lower();a={'name':f'{kind}_{i+1}','kind':kind,'parameters':{}};p=a['parameters']
        if kind=='op':require(len(t)==1,'OP syntax');a['kind']='dc'
        elif kind=='ac':
            require(len(t)==5,'AC syntax');p['frequencies_hz']=frequency_grid(t[1].lower(),*[numeric(x,params) for x in t[2:]])
        elif kind=='tran':
            require(len(t)==3,'Transient syntax');p['dt_s']=numeric(t[1],params);p['duration_s']=numeric(t[2],params);a['kind']='transient'
        elif kind=='dc':
            require(len(t)==5 and identifier(t[1]),'DC sweep source syntax')
            p.update(source=t[1].lower(),start=numeric(t[2],params),stop=numeric(t[3],params),step=numeric(t[4],params));a['kind']='dc_sweep'
        elif kind=='noise':
            require(len(t)==7 and _NODE.fullmatch(t[1]) and identifier(t[2]),'Noise syntax')
            p.update(output_node=t[1].lower(),input_source=t[2].lower(),frequencies_hz=frequency_grid(t[3].lower(),*[numeric(x,params) for x in t[4:]]));a['kind']='noise'
        output.append(a)
    require(output,'At least one analysis required')
    return {'circuit':circuit,'analyses':output,'parameters':params,'hierarchy':sorted(sub),'model_cards':{k:{'family_id':v[0],'parameters':v[1],'revision':v[2],'parasitics':v[3]} for k,v in models.items()}}


