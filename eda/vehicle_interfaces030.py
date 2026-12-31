"""Bounded ARXML-shaped component exchange and synthetic vehicle plant scenario.
Not AUTOSAR standard conformance or road-ready ADAS control.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse,xml.etree.ElementTree as ET
from pathlib import Path
from .spec import require,ValidationError
from .automotive_simulation import can_schedule
NS='http://autosar.org/schema/r4.0'
def tag(n: '_EDAAny') -> '_EDAAny':return '{'+NS+'}'+n
def name(x: '_EDAAny') -> '_EDAAny':return type(x)is str and x.isidentifier() and len(x)<=100
def graph(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'package','interfaces','components'},'Component exchange schema')
    p=spec['package'];interfaces=spec['interfaces'];components=spec['components'];require(name(p) and isinstance(interfaces,list) and 1<=len(interfaces)<=1000 and all(name(x) for x in interfaces) and len(set(interfaces))==len(interfaces) and isinstance(components,list) and 1<=len(components)<=1000,'Component graph bounds')
    names=set()
    for c in components:
        require(isinstance(c,dict) and set(c)=={'name','ports'} and name(c['name']) and c['name'] not in names and isinstance(c['ports'],list) and len(c['ports'])<=1000,'Unique component');names.add(c['name']);pn=set()
        for x in c['ports']:
            require(isinstance(x,dict) and set(x)=={'name','direction','interface'} and name(x['name']) and x['name'] not in pn and x['direction'] in ('provide','require') and x['interface'] in interfaces,'Port/interface');pn.add(x['name'])
    require(not names&set(interfaces),'Unique package elements');return spec
def write_arxml(spec: '_EDAAny',path: '_EDAAny') -> None:
    graph(spec);ET.register_namespace('',NS);root=ET.Element(tag('AUTOSAR'));pkgs=ET.SubElement(root,tag('AR-PACKAGES'));pkg=ET.SubElement(pkgs,tag('AR-PACKAGE'));ET.SubElement(pkg,tag('SHORT-NAME')).text=spec['package'];els=ET.SubElement(pkg,tag('ELEMENTS'))
    for n in spec['interfaces']:
        el=ET.SubElement(els,tag('SENDER-RECEIVER-INTERFACE'));ET.SubElement(el,tag('SHORT-NAME')).text=n
    for c in spec['components']:
        el=ET.SubElement(els,tag('APPLICATION-SW-COMPONENT-TYPE'));ET.SubElement(el,tag('SHORT-NAME')).text=c['name'];ps=ET.SubElement(el,tag('PORTS'))
        for p in c['ports']:
            provide=p['direction']=='provide';port=ET.SubElement(ps,tag('P-PORT-PROTOTYPE' if provide else 'R-PORT-PROTOTYPE'));ET.SubElement(port,tag('SHORT-NAME')).text=p['name'];ref=ET.SubElement(port,tag('PROVIDED-INTERFACE-TREF' if provide else 'REQUIRED-INTERFACE-TREF'),DEST='SENDER-RECEIVER-INTERFACE');ref.text='/'+spec['package']+'/'+p['interface']
    ET.ElementTree(root).write(path,encoding='utf-8',xml_declaration=True)
def read_arxml(path: '_EDAAny') -> '_EDAAny':
    raw=Path(path).read_bytes();require(len(raw)<=2000000 and b'<!' not in raw.upper(),'Bounded XML; no DTD/entities')
    try:r=ET.fromstring(raw)
    except ET.ParseError as ex:raise ValidationError('Malformed XML') from ex
    def exact(el: '_EDAAny',names: '_EDAAny') -> 'list[_EDAAny]':
        require(el is not None and [x.tag for x in el]==[tag(n) for n in names] and not el.attrib,'Unsupported XML structure')
        return list(el)
    require(r.tag==tag('AUTOSAR'),'Namespace/root');pkgs,=exact(r,['AR-PACKAGES']);pkg,=exact(pkgs,['AR-PACKAGE']);sn,els=exact(pkg,['SHORT-NAME','ELEMENTS']);p=sn.text
    require(name(p) and len(sn)==0 and not sn.attrib and not els.attrib,'Package name');interfaces=[];components=[]
    for el in els:
        if el.tag==tag('SENDER-RECEIVER-INTERFACE'):
            n,=exact(el,['SHORT-NAME']);require(not len(n) and not n.attrib,'Interface name only');interfaces.append(n.text)
        elif el.tag==tag('APPLICATION-SW-COMPONENT-TYPE'):
            n,ports=exact(el,['SHORT-NAME','PORTS']);require(not len(n) and not n.attrib and not ports.attrib,'Component shape');rows=[]
            for port in ports:
                require(port.tag in (tag('P-PORT-PROTOTYPE'),tag('R-PORT-PROTOTYPE')),'Unsupported port');pro=port.tag==tag('P-PORT-PROTOTYPE');pn,ref=exact(port,['SHORT-NAME','PROVIDED-INTERFACE-TREF' if pro else 'REQUIRED-INTERFACE-TREF'])
                require(not len(pn) and not pn.attrib and not len(ref) and ref.attrib=={'DEST':'SENDER-RECEIVER-INTERFACE'} and type(ref.text)is str and ref.text.startswith('/'+p+'/') and ref.text.count('/')==2,'Unsupported interface reference');rows.append(dict(name=pn.text,direction='provide' if pro else 'require',interface=ref.text.split('/')[-1]))
            components.append(dict(name=n.text,ports=rows))
        else:raise ValidationError('Unsupported package element')
    return graph(dict(package=p,interfaces=interfaces,components=components))
def simulate_scenario(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'initial_gap_m','ego_speed_m_s','lead_speed_m_s','dt_s','ego_accel_m_s2','lead_accel_m_s2','sensor_valid'},'Scenario schema')
    gap,v,w,dt,ea,la,valid=(spec[k] for k in ('initial_gap_m','ego_speed_m_s','lead_speed_m_s','dt_s','ego_accel_m_s2','lead_accel_m_s2','sensor_valid'))
    require(all(type(x) in (int,float) and math.isfinite(x) and x>=0 for x in (gap,v,w)) and type(dt) in (int,float) and math.isfinite(dt) and 0<dt<=1 and isinstance(ea,list) and isinstance(la,list) and isinstance(valid,list) and 1<=len(ea)==len(la)==len(valid)<=10000 and all(type(x) in (int,float) and math.isfinite(x) for x in ea+la) and all(type(x)is bool for x in valid),'Scenario bounds')
    def advance(v: '_EDAAny',a: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        # Exact constant acceleration over period, with nonnegative speed and stationary after stopping.
        t=min(dt,-v/a) if a<0 and v+a*dt<0 else dt;return max(0.,v+a*t),v*t+.5*a*t*t
    rows=[];collision=False
    for i,(a,b,ok) in enumerate(zip(ea,la,valid),1):
        v,ex=advance(v,a);w,lx=advance(w,b);gap+=lx-ex;collision|=gap<=0
        rows.append(dict(time_s=i*dt,gap_m=gap,ego_speed_m_s=v,lead_speed_m_s=w,synthetic_range_m=gap if ok and gap>=0 else None,sensor_valid=ok,collision_at_or_before_sample=collision))
    return dict(scope='synthetic one-dimensional prescribed acceleration plant and range dropout; sampled collision only, no ADAS controller or safety case',history=rows)
@_eda_instrument("vehicle_interfaces030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'components','scenario','network'},'Vehicle interface project schema')
    g=graph(spec['components']);s=simulate_scenario(spec['scenario']);n=can_schedule(spec['network']);dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    write_arxml(g,dest/'components.arxml');require(read_arxml(dest/'components.arxml')==g,'Component roundtrip')
    r=dict(component_roundtrip=g,scenario=s,network=n,scope='restricted original ARXML-shaped subset; no XSD/AUTOSAR runtime conformance')
    for name,v in [('project.json',spec),('results.json',r)]: (dest/name).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
@_eda_instrument("vehicle_interfaces030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
