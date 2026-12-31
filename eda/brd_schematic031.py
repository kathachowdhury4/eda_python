"""Immutable versioned component library and explicit hierarchical net connectivity."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json,copy
from pathlib import Path
from .spec import require
from .workflow031 import seal
from .catalog import hash_value
def compile_design(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'library','instances','connections'},'Schematic schema')
    lib={};inst={};bom={};pins={}
    for x in s['library']:
        require(set(x)=={'part','revision','pins','footprint'} and type(x['part'])is str and x['part'].isidentifier() and type(x['revision'])is int and x['revision']>=1 and isinstance(x['pins'],list) and x['pins'] and len(set(x['pins']))==len(x['pins']) and all(type(p)is str and p.isidentifier() for p in x['pins']) and type(x['footprint'])is str and bool(x['footprint']),'Component revision')
        key=(x['part'],x['revision']);require(key not in lib,'Duplicate immutable part revision');lib[key]=x
    require(1<=len(s['instances'])<=10000,'Instance bound')
    for x in s['instances']:
        require(set(x)=={'path','part','revision'} and type(x['path'])is str and all(p.isidentifier() for p in x['path'].split('/')) and x['path'] not in inst,'Hierarchy instance path')
        k=(x['part'],x['revision']);require(k in lib,'Missing part revision');inst[x['path']]=k;bom[k]=bom.get(k,0)+1
        for p in lib[k]['pins']:pins[x['path']+':'+p]=None
    nets={}
    for n in s['connections']:
        require(set(n)=={'name','terminals'} and type(n['name'])is str and n['name'].isidentifier() and n['name'] not in nets and isinstance(n['terminals'],list) and len(n['terminals'])>=2,'Net contract')
        for p in n['terminals']:
            require(p in pins and pins[p] is None,'Missing terminal or shorted nets');pins[p]=n['name']
        nets[n['name']]=sorted(n['terminals'])
    require(all(x is not None for x in pins.values()),'Unconnected terminal')
    return dict(netlist=nets,cross_probe=pins,bom=[dict(part=k[0],revision=k[1],quantity=v,footprint=lib[k]['footprint']) for k,v in sorted(bom.items())],design_sha256=hash_value(s),scope='explicit hierarchical connection paths and versioned generic components; no manufacturing footprint geometry')
def revise(s: '_EDAAny',changes: '_EDAAny') -> '_EDAAny':
    require(set(changes)=={'connections'},'Only connection revision accepted')
    n=copy.deepcopy(s);n['connections']=copy.deepcopy(changes['connections']);compile_design(n);return n
@_eda_instrument("brd_schematic031.execute")
def execute(s: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    r=compile_design(s);d=Path(dest);d.mkdir(parents=True,exist_ok=False)
    for name,obj in [('design.json',s),('netlist.json',r['netlist']),('bom.json',r['bom']),('cross_probe.json',r['cross_probe'])]:(d/name).write_text(json.dumps(obj,indent=2))
    seal(d);return r
