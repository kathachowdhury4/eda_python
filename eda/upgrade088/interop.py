"""Explicit bounded exchange formats. No execution of input scripts or macros."""
from typing import Any as _EDAAny
import re,hashlib,xml.etree.ElementTree as ET
from ..spec import require

def lef_macros(text: 'str') -> 'dict[_EDAAny, _EDAAny]':
    """LEF macro subset: SIZE and rectangular OBS geometry in microns."""
    require(type(text) is str and len(text)<=4_000_000,"LEF text budget")
    clean=re.sub(r'#[^\n]*','',text);macros={}
    for m in re.finditer(r'\bMACRO\s+(\S+)\s+(.*?)\bEND\s+\1\b',clean,re.S):
        name,body=m.groups();size=re.search(r'\bSIZE\s+([\d.]+)\s+BY\s+([\d.]+)\s*;',body);require(size is not None and name not in macros,"Macro SIZE/identity")
        w,h=map(float,size.groups());require(w>0 and h>0,"Macro dimensions")
        ob=[];block=re.search(r'\bOBS\b(.*?)\bEND\b',body,re.S)
        if block:
            layer=None
            for token in re.finditer(r'LAYER\s+(\S+)\s*;|RECT\s+([\d. -]+)\s*;',block.group(1)):
                if token.group(1):layer=token.group(1)
                else:
                    q=list(map(float,token.group(2).split()));require(layer is not None and len(q)==4 and 0<=q[0]<q[2]<=w and 0<=q[1]<q[3]<=h,"LEF obstruction bounds");ob.append(dict(layer=layer,rect=q))
        macros[name]=dict(size=[w,h],obstructions=ob)
    require(bool(macros),"No supported LEF macros")
    lines=['VERSION 5.8 ;']
    for n,m in macros.items():
        lines+=['MACRO '+n,f"  SIZE {m['size'][0]} BY {m['size'][1]} ;"]
        if m['obstructions']:
            lines.append('  OBS')
            for o in m['obstructions']:lines+=['    LAYER '+o['layer']+' ;','    RECT '+' '.join(map(str,o['rect']))+' ;']
            lines.append('  END')
        lines.append('END '+n)
    return dict(macros=macros,canonical_lef='\n'.join(lines)+'\n',scope="LEF SIZE/RECT OBS subset; pins/polygons are not preserved")
def def_fixed(text: 'str') -> 'dict[_EDAAny, _EDAAny]':
    require(type(text) is str and len(text)<=4_000_000,"DEF text budget")
    out={}
    for name,ref,x,y,o in re.findall(r'-\s+(\S+)\s+(\S+)\s+\+\s+FIXED\s*\(\s*(-?\d+)\s+(-?\d+)\s*\)\s+(N|S|W|E|FN|FS|FW|FE)\s*;',text):
        require(name not in out,"Duplicate fixed component");out[name]=dict(macro=ref,xy=[int(x),int(y)],orientation=o)
    require(bool(out),"No fixed DEF subset");return out
def hierarchy(modules: 'dict[_EDAAny, _EDAAny]',top: '_EDAAny') -> 'list[_EDAAny]':
    """Flatten explicit typed combinational hierarchy with port maps; no HDL execution."""
    require(type(modules) is dict and top in modules and len(modules)<=10000,"Hierarchy")
    out=[]
    def visit(name: '_EDAAny',path: '_EDAAny',bindings: '_EDAAny',stack: '_EDAAny') -> None:
        require(name in modules and name not in stack and len(path)<1000 and len(out)<100000,"Recursive/unknown hierarchy or budget")
        m=modules[name];ports=m['ports'];require(set(bindings)==set(ports),"Complete port binding")
        def net(n: '_EDAAny') -> '_EDAAny':return bindings.get(n,path+'/'+n)
        names=set()
        for item in m['instances']:
            inst=item['name'];require(inst not in names,"Duplicate instance");names.add(inst)
            conn={p:net(n) for p,n in item['connections'].items()}
            if item['type'] in modules:visit(item['type'],path+'/'+inst,conn,stack|{name})
            else:out.append(dict(path=path+'/'+inst,type=item['type'],connections=conn))
    visit(top,top,{p:p for p in modules[top]['ports']},set())
    return out
def compare_netlists(first: '_EDAAny',second: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Exact normalized flattened connection comparison; no graph isomorphism."""
    def canon(rows: '_EDAAny') -> '_EDAAny':
        return sorted((r['path'],r['type'],tuple(sorted(r['connections'].items()))) for r in rows)
    a=canon(first);b=canon(second);return dict(equal=a==b,missing=[list(x) for x in sorted(set(a)-set(b))],extra=[list(x) for x in sorted(set(b)-set(a))])
def gf2_decompress(matrix: '_EDAAny',seed: '_EDAAny') -> '_EDAAny':
    import numpy as np
    A=np.asarray(matrix);x=np.asarray(seed);require(A.ndim==2 and x.ndim==1 and A.shape[1]==len(x) and A.size<=2_000_000 and np.all((A==0)|(A==1)) and np.all((x==0)|(x==1)),"Binary scan decompressor")
    return ((A.astype(np.int64)@x.astype(np.int64))%2).tolist()
def arxml(xml: 'str') -> 'dict[_EDAAny, _EDAAny]':
    require(type(xml) is str and len(xml)<=4_000_000 and '<!DOCTYPE' not in xml.upper() and '<!ENTITY' not in xml.upper(),"ARXML XML budget")
    root=ET.fromstring(xml);require(root.tag.rsplit('}',1)[-1]=='AUTOSAR',"AUTOSAR document")
    names=[];refs=[]
    for el in root.iter():
        key=el.tag.rsplit('}',1)[-1]
        if key=='SHORT-NAME':names.append(el.text or '')
        if key.endswith('-REF'):refs.append(dict(kind=key,path=el.text or '',dest=el.attrib.get('DEST')))
    require(all(names),"Empty short name")
    return dict(root=root.tag,short_names=names,references=refs,xml=ET.tostring(root,encoding='unicode'),scope="namespace-preserving XML structural roundtrip, not official XSD or AUTOSAR RTE conformance")
def bom(items: 'list[_EDAAny]') -> 'list[_EDAAny]':
    require(type(items) is list and len(items)<=100000,"BOM budget")
    refs=set();groups={}
    for r in items:
        key=(r['manufacturer'],r['mpn'],r['revision']);ref=r['reference']
        require(ref not in refs and all(key) and r['lifecycle'] in ('active','nrnd','obsolete','unknown'),"BOM identity/lifecycle")
        refs.add(ref);g=groups.setdefault(key,dict(manufacturer=key[0],mpn=key[1],revision=key[2],references=[],lifecycle=r['lifecycle']))
        require(g['lifecycle']==r['lifecycle'],"Inconsistent lifecycle data");g['references'].append(ref)
    return list(groups.values())
def layer_map(layers: '_EDAAny',allowed: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(layers)<=100000 and len(allowed)<=100000,"Layer mapping budget")
    pairs={tuple(x) for x in allowed};require(len(pairs)==len(allowed),"Duplicate authorized layer mapping")
    unknown=sorted({tuple(x) for x in layers}-pairs);return dict(valid=not unknown,unknown=[list(x) for x in unknown],scope="caller-supplied authorized layer pairs; not foundry signoff")
