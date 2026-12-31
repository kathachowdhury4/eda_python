"""Parametric rigid BRep assembly, conservative duplicate healing and STEP roundtrip.
Box/cylinder solids only; no general freeform CAD repair, hierarchy or arbitrary STEP import.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse
from pathlib import Path
from .spec import require
def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x)
def vec(x: '_EDAAny',n: '_EDAAny') -> '_EDAAny':return isinstance(x,list) and len(x)==n and all(finite(a) for a in x)
@_eda_instrument("brep_assembly029.inspect")
def inspect(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    import cadquery as cq
    require(isinstance(spec,dict) and set(spec)=={'parts','heal_duplicates','overlap_tolerance_m3'} and type(spec['heal_duplicates']) is bool,'Assembly schema')
    parts=spec['parts'];tol=spec['overlap_tolerance_m3'];require(finite(tol) and 0<=tol<=1e-12 and isinstance(parts,list) and 1<=len(parts)<=64,'Part/overlap budget')
    objects=[];metadata=[];removed=[];names=set()
    for p in parts:
        require(isinstance(p,dict) and set(p)=={'name','material','kind','size_m','translation_m','rotation_z_deg'},'Part schema')
        name=p['name'];material=p['material'];require(type(name) is str and 0<len(name)<=100 and name not in names and type(material) is str and 0<len(material)<=100,'Unique named parts with material');names.add(name)
        kind=p['kind'];size=p['size_m'];tr=p['translation_m'];a=p['rotation_z_deg']
        require(kind in ('box','cylinder') and vec(size,3 if kind=='box' else 2) and min(size)>1e-8 and max(size)<=1 and vec(tr,3) and max(map(abs,tr))<=10 and finite(a),'Primitive dimensions/pose')
        if kind=='box':shape=cq.Workplane('XY').box(*(x*1000 for x in size),centered=(False,False,False)).val();expected=math.prod(size)
        else:shape=cq.Workplane('XY').circle(size[0]*1000).extrude(size[1]*1000).val();expected=math.pi*size[0]**2*size[1]
        shape=shape.rotate((0,0,0),(0,0,1),a).translate(tuple(x*1000 for x in tr)).clean()
        require(shape.isValid() and math.isclose(shape.Volume()*1e-9,expected,rel_tol=1e-8),'Invalid BRep or volume')
        duplicate=None
        for other,m in zip(objects,metadata):
            intersection=shape.intersect(other);overlap=intersection.Volume()*1e-9
            if math.isclose(overlap,expected,rel_tol=1e-9,abs_tol=1e-24) and math.isclose(overlap,m['volume_m3'],rel_tol=1e-9,abs_tol=1e-24):
                require(spec['heal_duplicates'] and material==m['material'],'Duplicate or conflicting BRep solid');duplicate=m['name'];break
            require(overlap<=min(tol,1e-8*min(expected,m['volume_m3'])),'Interpenetrating assembly solids')
        if duplicate:removed.append(dict(part=name,retained=duplicate));continue
        bb=shape.BoundingBox();center=shape.Center()
        metadata.append(dict(name=name,material=material,volume_m3=expected,center_m=[center.x/1000,center.y/1000,center.z/1000],bounds_m=[bb.xmin/1000,bb.ymin/1000,bb.zmin/1000,bb.xmax/1000,bb.ymax/1000,bb.zmax/1000]));objects.append(shape)
    compound=cq.Compound.makeCompound(objects);require(compound.isValid(),'Invalid assembly compound')
    dest=Path(dest);require(not dest.exists(),'New destination required');dest.mkdir(parents=True)
    step=dest/'assembly.step';cq.exporters.export(compound,str(step));back=cq.importers.importStep(str(step)).solids().vals()
    require(len(back)==len(objects) and all(s.isValid() for s in back),'STEP solid roundtrip')
    def signature(s: '_EDAAny') -> 'list[_EDAAny]':
        c=s.Center();return [s.Volume()*1e-9,c.x/1000,c.y/1000,c.z/1000]
    unmatched=[signature(s) for s in back]
    for m in metadata:
        expected=[m['volume_m3'],*m['center_m']];matches=[i for i,b in enumerate(unmatched) if math.isclose(expected[0],b[0],rel_tol=1e-7,abs_tol=1e-23) and all(math.isclose(a,v,rel_tol=1e-7,abs_tol=1e-10) for a,v in zip(expected[1:],b[1:]))];require(bool(matches),'STEP pose or volume mismatch');unmatched.pop(matches[0])
    summary=dict(scope='rigid box/cylinder assembly with exact overlap check and same-material coincident solid removal',part_count=len(objects),volume_m3=sum(m['volume_m3'] for m in metadata),parts=metadata,removed_duplicates=removed,step_roundtrip_solid_count=len(back))
    for name,data in [('project.json',spec),('results.json',summary)]: (dest/name).write_text(json.dumps(data,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return summary
@_eda_instrument("brep_assembly029.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();inspect(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
