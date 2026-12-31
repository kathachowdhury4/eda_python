"""Traceable 400-family discovery and principle cards from implemented kernels."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import ast,hashlib,importlib,inspect,json,re
from functools import lru_cache
from pathlib import Path
from ..models import MODELS
from ..compact_research import MODELS as RESEARCH
from ..upgrade035.registry import UPGRADES
from ..upgrade036 import registry as r36,geometry,discrete,scaled
from ..upgrade054.reference import KERNELS as EXT
from ..upgrade059.reference import KERNELS as FIX
from ..upgrade057.array import farfield
from ..upgrade056 import device
from ..family_grid_extended import STRATEGIES
from ..spec import require,clean
ROOT=Path(__file__).resolve().parents[2]/'reports'
SRC=Path(__file__).resolve().parents[2]
@lru_cache(maxsize=1)
def mapping() -> 'dict[_EDAAny, _EDAAny]':
    data={}
    for fid,(fn,key,method,principle) in UPGRADES.items():data[fid]=(35,fn,method,principle,key)
    for fid,v in r36.CANDIDATES.items():data[fid]=(36,v[0],v[0].__name__,v[2],v[1])
    for fid,v in scaled.S.items():data[fid]=(36,v[0],v[0].__name__,v[-1],v[1])
    for d in (geometry.G,discrete.D):
        for fid,v in d.items():data[fid]=(36,v[0],v[0].__name__,v[-1],None)
    for version in range(37,54):
        r=importlib.import_module(f'eda.upgrade{version:03d}.registry')
        for fid,v in r.N.items():data[fid]=(version,v[0],v[0].__name__,v[-1],v[1])
        for fid,v in r.D.items():data[fid]=(version,v[0],v[0].__name__,v[-1],None)
    data['D14-F20']=(57,farfield,'Exact root-of-unity and compensated coherent sum','Coherent electromagnetic superposition, null cancellation', 'normalized_power')
    for fid,fn in FIX.items():data[fid]=(59,fn,fn.__name__,'Tutte-Berge cardinality bound' if fid=='D08-F02' else 'Constructive per-region capacity conservation', 'sites' if fid=='D08-F02' else 'placed')
    require(set(data)==set(MODELS),'Complete source mapping')
    return data

def _source(fn: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    file=Path(inspect.getsourcefile(fn)).resolve();source=inspect.getsource(fn)
    return dict(file=str(file.relative_to(SRC)),function=fn.__name__,sha256=hashlib.sha256(source.encode()).hexdigest(),module_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),first_line=inspect.getsourcelines(fn)[1],source=source)

def _expressions(source: '_EDAAny') -> 'list[_EDAAny]':
    """Actual selected AST equations, verbatim semantic expressions, not
    invented symbolic math. Excludes validation/control operations."""
    tree=ast.parse(source);out=[]
    for n in ast.walk(tree):
        if isinstance(n,(ast.Assign,ast.AnnAssign)):
            value=n.value
            if value is None:continue
            if any(isinstance(x,(ast.BinOp,ast.UnaryOp,ast.Call,ast.Compare)) for x in ast.walk(value)):
                s=ast.unparse(n)
                if len(s)<=240 and s not in out:out.append(s)
        if len(out)>=24:break
    return out

def _rows() -> 'dict[_EDAAny, _EDAAny]':
    p=ROOT/'upgrade053'/'family_register.json'
    return {r['family_id']:r for r in json.loads(p.read_text())}
def _evidence() -> 'dict[_EDAAny, _EDAAny]':
    p=ROOT/'upgrade061'/'family_audit.json'
    out={r['family_id']:r for r in json.loads(p.read_text())} if p.exists() else {}
    for fid,e in out.items():
        a=ROOT/'upgrade076'/'bindings'/fid/'manifest.json'
        if a.exists():
            m=json.loads(a.read_text());e['revised_planning_bindings']={'revision':'U076','passed':m['passed'],'minimum_grade':m['minimum_grade'],'historical_profile_qualified':False}
    b=ROOT/'upgrade077'/'summary.json'
    if b.exists():
        j=json.loads(b.read_text())
        for f,m in j['families'].items():
            if f in out and m['counts'].get('passed')==10000:out[f]['charge_upgrade']={'revision':'RCD-U077','passed':10000,'minimum_grade':m['min_grade'],'exact_standardized_release':False}
    return out
def card(fid: '_EDAAny',include_source: 'bool'=False) -> '_EDAAny':
    require(fid in MODELS or fid in RESEARCH,'Unknown family')
    r=_rows()[fid];e=_evidence().get(fid,{})
    if fid in MODELS:
        m=MODELS[fid];v,fn,method,principle,metric=mapping()[fid];src=_source(fn);s=dict(family_id=fid,name=r['name'],domain=r['domain'],qualification='bounded exact-family research upgrade; no external industry certification',method=method,principle=principle,design=r['design'],scope=m.scope,units=m.unit if hasattr(m,'unit') else r['unit'],upgrade_id=f'{fid}-U{v:03d}',primary_observable=metric,parameters=m.defaults,parameter_types={k:type(x).__name__ for k,x in m.defaults.items()},nominal_core_reference=m.reference,implemented_expressions=_expressions(src['source']),source={k:x for k,x in src.items() if k!='source'},evidence=e,available=True,exact_family=True)
        if fid in EXT:
            x=_source(EXT[fid]);s['extended_contract']=dict(parameters=STRATEGIES[fid].defaults,scope=STRATEGIES[fid].scope,source={k:v for k,v in x.items() if k!='source'},implemented_expressions=_expressions(x['source']))
        if include_source:s['source']['code']=src['source']
    else:
        m=RESEARCH[fid];src=_source(device._evaluate);s=dict(family_id=fid,name=r['name'],research_alternative=m.name,domain=r['domain'],qualification='exact standardized release unavailable; separate original differentiated research alternative',method='Forward automatic differentiation, explicit charge/current conservation, terminal admittance and implicit electrothermal circuit',principle=m.scope,design=r['design'],scope=m.scope,parameters=m.card(),parameter_ranges={k:list(v[:2]) for k,v in m.parameters_schema.items()},parameter_types={k:'float' for k in m.card()},upgrade_id=f'RCD-{fid}-U056',source={k:x for k,x in src.items() if k!='source'},evidence=e,available=True,exact_family=False)
        if 'charge_upgrade' in e:
            from ..upgrade077.device import evaluate as updated,DEFAULT_PARASITICS
            u=_source(updated);s.update(upgrade_id=f'RCD-{fid}-U077',method='Bias-dependent linear-channel charge moment, explicit overlap or bipolar depletion, automatic differentiation and terminal admittance',parasitic_parameters=DEFAULT_PARASITICS,source={k:v for k,v in u.items() if k!='source'})
            if include_source:s['source']['code']=u['source']
        elif include_source:s['source']['code']=src['source']
    return clean(s)
def discover(query: 'str'='',domain: '_EDAAny'=None,mode: 'str'='all',parameters: '_EDAAny'=None,limit: 'int'=30) -> '_EDAAny':
    require(type(query)is str and len(query)<=200 and (domain is None or type(domain)is str) and mode in ('all','exact_family','research_alternative') and type(limit)is int and 1<=limit<=400,'Discovery contract')
    require(parameters is None or isinstance(parameters,list) and len(parameters)<=100 and all(type(x)is str for x in parameters),'Required parameter names')
    terms=set(re.findall(r'[a-z0-9]+',query.lower()));results=[];rows=_rows()
    for f,r in rows.items():
        exact=f in MODELS
        if mode=='exact_family' and not exact or mode=='research_alternative' and exact:continue
        if domain and domain.lower() not in r['domain'].lower():continue
        c=card(f);param=set(c['parameters'])
        if parameters is not None and not set(parameters)<=param:continue
        names=set(re.findall(r'[a-z0-9]+',c['name'].lower()));principles=set(re.findall(r'[a-z0-9]+',(str(c['principle'])+' '+c['scope']+' '+c['design']+' '+str(c['method'])).lower()))
        hit=terms&(names|principles)
        if terms and not hit:continue
        score=4*len(terms&names)+len(terms&principles)
        results.append(dict(family_id=f,name=c['name'],domain=c['domain'],upgrade_id=c['upgrade_id'],principle=c['principle'],scope=c['scope'],exact_family=exact,qualification=c['qualification'],score=score,matched_terms=sorted(hit),evidence=c['evidence']))
    return sorted(results,key=lambda r:(-r['score'],r['family_id']))[:limit]
@_eda_instrument("upgrade062.catalog.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(isinstance(project,dict) and 'mode' in project,'Discovery request')
    mode=project['mode']
    if mode=='card':
        require(set(project)<={'mode','family_id','include_source'} and 'family_id' in project,'Card request');r=card(project['family_id'],project.get('include_source',False))
    elif mode=='search':
        require(set(project)<={'mode','query','domain','family_kind','parameters','limit'},'Search request');r=dict(families=discover(project.get('query',''),project.get('domain'),project.get('family_kind','all'),project.get('parameters'),project.get('limit',30)),ranking='exact literal term overlap, parameter filter and scope; selection is not certification')
    else:raise ValueError('Unknown discovery mode')
    d=Path(dest);d.mkdir();(d/'model_cards.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
