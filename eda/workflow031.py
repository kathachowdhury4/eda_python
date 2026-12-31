"""Shared, bounded project execution, integrity, scheduling, optimization and reference admission."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import hashlib,json,math,os,re,tempfile,threading,argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from .spec import require,clean,ValidationError
from .catalog import hash_value
def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x)
def canonical(x: '_EDAAny') -> '_EDAAny':return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)
def digest(p: '_EDAAny') -> '_EDAAny':return hashlib.sha256(p.read_bytes()).hexdigest()
def seal(root: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    root=Path(root);files=[p for p in root.iterdir() if p.name!='manifest.json']
    require(files and all(p.is_file() and not p.is_symlink() for p in files),'Flat regular output files required')
    manifest={p.name:digest(p) for p in sorted(files)};(root/'manifest.json').write_text(json.dumps(manifest,indent=2));return manifest
def verify(root: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    root=Path(root);m=root/'manifest.json';require(m.is_file() and not m.is_symlink() and m.stat().st_size<=1000000,'Manifest required')
    data=json.loads(m.read_text());require(isinstance(data,dict) and 1<=len(data)<=1000,'Manifest schema')
    actual={p.name for p in root.iterdir() if p.name!='manifest.json'};require(actual==set(data),'Missing or unexpected output file')
    for name,h in data.items():
        require(type(name)is str and name not in ('.','..','manifest.json') and Path(name).name==name and type(h)is str and re.fullmatch('[0-9a-f]{64}',h) is not None,'Safe manifest entry')
        p=root/name;require(p.is_file() and not p.is_symlink() and digest(p)==h,'Artifact hash mismatch')
    return dict(verified=True,count=len(data),manifest_sha256=digest(m))
def handlers() -> 'dict[str, _EDAAny]':
    from . import engineering_project,spice_project029,digital_project029,package_layout030,physical_signoff030,field_models030,rf_analysis030,fpga_dft030,vehicle_interfaces030,reliability030,cooling_channel031,integration031,decomposition031,brd_schematic031,brd_vehicle032,brd_device032,brd_design032
    from .upgrade059 import unified as registry
    from .upgrade056 import project as compact_upgrade
    from .upgrade058 import project as maxwell_3d
    from .upgrade062 import catalog as model_discovery
    from .upgrade077 import project as compact_charge_v2
    from .upgrade076 import binding as revised_binding
    from .upgrade073 import project as open_maxwell
    from .upgrade074 import project as multiport_rf
    from .upgrade072 import project as hierarchical_spice
    from .upgrade071 import project as capacitance_3d
    from .upgrade071 import coupling as coupled_pex
    from .upgrade070 import project as nonlinear_circuit
    from .upgrade069 import project as scattering_3d
    from .upgrade068 import project as bipolar_3d
    from .upgrade063 import project as tcad_3d
    from .upgrade064 import project as transport_3d
    return {'engineering':engineering_project.execute,'spice':spice_project029.execute,'digital':digital_project029.execute,'package':package_layout030.execute,'physical':physical_signoff030.execute,'field':field_models030.execute,'rf':rf_analysis030.execute,'fpga':fpga_dft030.execute,'vehicle':vehicle_interfaces030.execute,'reliability':reliability030.execute,'cooling':cooling_channel031.execute,'integration':integration031.execute,'decomposition':decomposition031.execute,'schematic':brd_schematic031.execute,'vehicle_research':brd_vehicle032.execute,'device_research':brd_device032.execute,'design_research':brd_design032.execute,'model_upgrade':registry.execute,'mesh_refinement':registry.refine_project,'compact_research_upgrade':compact_upgrade.execute,'maxwell_transient_3d':maxwell_3d.execute,'model_discovery':model_discovery.execute,'tcad_equilibrium_3d':tcad_3d.execute,'tcad_carrier_transport_3d':transport_3d.execute,'tcad_bipolar_3d':bipolar_3d.execute,'maxwell_scattering_3d':scattering_3d.execute,'nonlinear_compact_circuit':nonlinear_circuit.execute,'capacitance_extraction_3d':capacitance_3d.execute,'coupled_capacitance_circuit':coupled_pex.execute,'hierarchical_spice_research':hierarchical_spice.execute,'multiport_rf_network':multiport_rf.execute,'open_maxwell_3d':open_maxwell.execute,'revised_model_binding':revised_binding.execute,'compact_charge_upgrade':compact_charge_v2.execute}
def run(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'kind','project'} and isinstance(spec['project'],dict) and spec['kind'] in handlers(),'Unified project request')
    require(len(canonical(spec))<=2000000,'Project input budget');dest=Path(dest);require(not dest.exists() and dest.parent.is_dir(),'New output path required')
    # Solver writes into an isolated temporary folder. Promote only verified output.
    with tempfile.TemporaryDirectory(dir=dest.parent,prefix='.staging-') as t:
        tmp=Path(t)/'result';r=handlers()[spec['kind']](spec['project'],tmp);verify(tmp)
        (tmp/'workflow.json').write_text(json.dumps(dict(kind=spec['kind'],request_sha256=hash_value(spec),result_sha256=hash_value(clean(r))),indent=2));seal(tmp);v=verify(tmp)
        require(not dest.exists(),'Output destination collision');tmp.rename(dest)
    return dict(kind=spec['kind'],result=clean(r),provenance=v)
def batch(specs: '_EDAAny',dest: '_EDAAny',workers: 'int'=2,cancel: '_EDAAny'=None) -> 'list[_EDAAny]':
    require(isinstance(specs,list) and 1<=len(specs)<=256 and type(workers)is int and 1<=workers<=4,'Batch bounds')
    keys=[];hashes=set()
    for j in specs:
        require(isinstance(j,dict) and set(j)=={'id','request'} and type(j['id'])is str and re.fullmatch('[A-Za-z0-9_-]{1,64}',j['id']) and j['id'] not in keys,'Unique safe job id')
        h=hash_value(j['request']);require(h not in hashes,'Distinct inputs required');keys.append(j['id']);hashes.add(h)
    dest=Path(dest);require(not dest.exists(),'New batch folder');dest.mkdir(parents=True)
    ev=cancel or threading.Event()
    def one(j: '_EDAAny') -> 'dict[_EDAAny, _EDAAny] | None':
        if ev.is_set():return dict(id=j['id'],status='cancelled')
        try:r=run(j['request'],dest/j['id']);return dict(id=j['id'],status='succeeded',manifest=r['provenance']['manifest_sha256'])
        except Exception as e:_eda_handled_error(e);return dict(id=j['id'],status='failed',error_type=type(e).__name__)
    with ThreadPoolExecutor(max_workers=workers) as ex:rows=list(ex.map(one,specs))
    (dest/'batch.json').write_text(json.dumps(rows,indent=2));return rows
def admission(spec: '_EDAAny',root: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'model_id','version','request','reference','tolerance','metric_path'},'Admission contract')
    id=spec['model_id'];version=spec['version'];path=spec['metric_path'];ref=spec['reference'];tol=spec['tolerance']
    require(type(id)is str and re.fullmatch('[A-Za-z0-9_-]{1,64}',id) and type(version)is int and version>0 and isinstance(path,list) and 1<=len(path)<=12 and all(type(x)is str or type(x)is int for x in path) and finite(ref) and finite(tol) and 0<tol<=.05,'Reference admission inputs')
    root=Path(root);root.mkdir(exist_ok=True);dest=root/f'{id}-v{version}';require(not dest.exists(),'Immutable model version already exists')
    with tempfile.TemporaryDirectory(dir=root,prefix='.admit-') as t:
        d=Path(t)/'verified';r=run(spec['request'],d);x=r['result']
        try:
            for key in path:x=x[key]
        except (KeyError,IndexError,TypeError) as e:raise ValidationError('Reference metric not found') from e
        require(finite(x),'Finite scalar result')
        grade=None if ref==0 else 100*max(0.,1-abs(x-ref)/abs(ref));require((abs(x)<=1e-12 if ref==0 else grade>=95 and abs(x-ref)<=abs(ref)*tol),'Independent reference gate failed')
        record=dict(model_id=id,version=version,reference=ref,actual=x,grade=grade,scope='caller-provided reference, independently testable; not certified model admission')
        (d/'admission.json').write_text(json.dumps(record,indent=2));seal(d);verify(d);d.rename(dest)
    return record
def optimize(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(spec)=={'voltage_v','target_current_a','max_power_w','resistances_ohm'},'Optimization schema')
    V,I,P,R=(spec[x] for x in ('voltage_v','target_current_a','max_power_w','resistances_ohm'))
    require(all(finite(x) and x>0 for x in (V,I,P)) and isinstance(R,list) and 1<=len(R)<=100000 and all(finite(r) and r>0 for r in R) and len(set(R))==len(R),'Optimization inputs')
    rows=[dict(resistance_ohm=r,current_a=V/r,power_w=V*V/r,objective=abs(V/r-I)) for r in R];feasible=[x for x in rows if x['power_w']<=P];require(bool(feasible),'Infeasible design grid')
    best=min(feasible,key=lambda r:(r['objective'],r['power_w'],r['resistance_ohm']))
    # Pareto frontier sorted by power, retain strict objective improvements.
    frontier=[];obj=math.inf
    for r in sorted(feasible,key=lambda x:(x['power_w'],x['objective'])):
        if r['objective']<obj:frontier.append(r);obj=r['objective']
    return dict(scope='finite resistance design grid: current error and power',best=best,pareto=frontier,feasible_count=len(feasible),evaluations=len(rows))
def surrogate(spec: '_EDAAny') -> '_EDAAny':
    require(set(spec)=={'train_x','train_y','validation_x','validation_y','predict_x','degree','tolerance'},'Surrogate schema')
    tx,ty,vx,vy,px,deg,tol=(spec[k] for k in ('train_x','train_y','validation_x','validation_y','predict_x','degree','tolerance'))
    require(all(isinstance(x,list) and 1<=len(x)<=10000 and all(finite(v) for v in x) for x in (tx,ty,vx,vy,px)) and len(tx)==len(ty) and len(vx)==len(vy) and type(deg)is int and 1<=deg<=6 and len(set(tx))>=deg+2 and not set(tx)&set(vx) and finite(tol) and 0<tol<=.05,'Train/holdout contract')
    lo,hi=min(tx),max(tx);require(all(lo<=x<=hi for x in vx+px),'Outside training envelope')
    # Numerically conditioned polynomial regression with strict independent holdout.
    def basis(x: '_EDAAny') -> '_EDAAny':return np.polynomial.polynomial.polyvander(2*(np.array(x)-lo)/(hi-lo)-1,deg)
    coef,_,rank,_=np.linalg.lstsq(basis(tx),ty,rcond=None);require(rank==deg+1,'Rank-deficient surrogate')
    pred=basis(vx)@coef;err=float(np.max(np.abs(pred-vy)));scale=max(abs(np.asarray(vy)));require(err<=tol*scale if scale else err<=1e-12,'Holdout accuracy gate')
    return clean(dict(scope='bounded polynomial response surrogate, supplied independent validation points',coefficients=coef,validation_predictions=pred,validation_max_abs_error=err,grade=None if scale==0 else 100*(1-err/scale),predictions=basis(px)@coef,training_domain=[lo,hi]))
def export_analysis(kind: '_EDAAny',spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(kind in ('optimization','surrogate'),'Analysis kind');r={'optimization':optimize,'surrogate':surrogate}[kind](spec);d=Path(dest);require(not d.exists(),'New output');d.mkdir(parents=True)
    (d/'project.json').write_text(json.dumps(spec,indent=2));(d/'results.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);verify(d);return r
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();run(json.loads(Path(a.project).read_text()),a.output)
