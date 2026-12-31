"""Supplemental synthetic operating points. Original unbound allocations remain immutable."""
from typing import Any as _EDAAny, Iterator as _EDAIterator
from eda.architecture import handled_error as _eda_handled_error
import collections,copy,importlib,math,random
import numpy as np
from ..models import MODELS
from ..family_grid import recipe_index,strategy,configuration
from ..catalog import hash_value
from ..spec import clean
from ..upgrade035 import registry as old
from ..upgrade036 import registry as new,scaled,discrete,geometry
from ..upgrade054.reference import KERNELS,verify

def evaluate(fid: '_EDAAny',version: '_EDAAny',p: '_EDAAny',*,include_output: 'bool'=False) -> 'dict[_EDAAny, _EDAAny]':
    if version==59:
        from ..upgrade059.reference import KERNELS as fix,verify as proof
        o=clean(fix[fid](**p));ok=proof(fid,p,o);ref=[True];actual=[ok];err=0. if ok else 1.;checks={'independent_corrected_packing':ok}
    elif fid in KERNELS and set(p)==set(strategy(fid,201).defaults):
        o=clean(KERNELS[fid](**p));ok=verify(fid,p,o);ref=[True];actual=[ok];err=0. if ok else 1.;checks={'independent_extended_contract':ok}
    elif version==36:
        if fid in geometry.G:
            o=clean(geometry.G[fid][0](**p));ok=bool(geometry.certify(fid,p,o));ref=[True];actual=[ok];err=0. if ok else 1.;checks={'independent_geometry_and_physics':ok}
        elif fid in scaled.S:
            fn,key,_,_=scaled.S[fid];o=clean(fn(**p));ref=scaled.reference(fid,p);actual=np.array([o["metrics"][key]]);err=new.error(actual,ref);checks=scaled.check(fid,p,o)
        elif fid in discrete.D:
            o=clean(discrete.D[fid][0](**p));ok=bool(discrete.certify(fid,p,o));ref=[True];actual=[ok];err=0. if ok else 1.;checks={'exact_independent_verification':ok}
        elif fid in new.CANDIDATES:
            fn,key,_,_=new.CANDIDATES[fid];o=clean(fn(**p));ref=new.reference(fid,p);actual=new.observe(o,key);err=new.error(actual,ref);checks=new.principles(fid,p,o)
        else:
            fn,key,_,_=old.UPGRADES[fid];o=clean(fn(**p));ref=old.reference(fid,p,o);actual=old.observed(fid,o,key);err=old.error(actual,ref);checks=old.physical(fid,p,o)
    else:
        reg=importlib.import_module(f'eda.upgrade{version:03d}.registry')
        if fid in reg.N:
            fn,key,_,_=reg.N[fid];o=clean(fn(**p));ref=reg.reference(fid,p);actual=reg.observe(o,key);err=new.error(actual,ref);checks=reg.checks(fid,p,o)
        else:
            fn=reg.D[fid][0];o=clean(fn(**p));ok=bool(reg.certify(fid,p,o))
            if version==38 and fid in ('D18-F04','D18-F05','D18-F06','D18-F15'):ok=ok and reg.g.mesh_checks(o,o['metrics']['volume_m3'])
            ref=[True];actual=[ok];err=0. if ok else 1.;checks={'exact_independent_verification':ok}
    grade=100*max(0.,1-err);result=dict(grade=grade,error=err,physical_checks=clean(checks),actual_sha256=hash_value(clean(actual)),reference_sha256=hash_value(clean(ref)),solver_output_sha256=hash_value(o),status='passed' if grade>=95 and checks and all(checks.values()) else 'failed_grade_or_physics')
    if include_output:result.update(output=o,observed=clean(actual),reference=clean(ref))
    return result

def _numeric_paths(x: '_EDAAny',prefix: 'tuple[_EDAAny, ...]'=()) -> '_EDAIterator[_EDAAny]':
    if type(x) in (int,float):yield prefix,x
    if isinstance(x,dict):
        for k,v in x.items():yield from _numeric_paths(v,prefix+(k,))
    elif isinstance(x,list):
        for i,v in enumerate(x):yield from _numeric_paths(v,prefix+(i,))
def _set(x: '_EDAAny',path: '_EDAAny',v: '_EDAAny') -> None:
    for k in path[:-1]:x=x[k]
    x[path[-1]]=v

def proposals(fid: '_EDAAny',slot: '_EDAAny',accepted_seed_slots: '_EDAAny') -> '_EDAIterator[_EDAAny]':
    """Deterministic out-of-grid axes then local perturbation of accepted inputs.
    No identifier renaming. Every proposed configuration must be independently
    graded and checked; no precomputed metric from the original recipe is reused.
    """
    rng=random.Random(int(fid[1:3])*10000000+int(fid[-2:])*10000+slot)
    recipe=recipe_index().get(fid);engine=strategy(fid,201)
    if recipe:
        for _ in range(24):
            i,j=(rng.randrange(100,220),rng.randrange(100)) if rng.random()<.5 else (rng.randrange(100),rng.randrange(100,220))
            try:
                p,_=recipe.factory(i,j);p=engine.parameters(p);yield p,dict(method='extended_recipe_axes',i=i,j=j)
            except Exception as _eda_exc:_eda_handled_error(_eda_exc);continue
        for _ in range(20):
            i,j=rng.randrange(0,100),rng.randrange(0,100)
            # Fractional axis values are used only if the recipe itself and
            # model schema accept them; discrete contracts reject this.
            if rng.random()<.5:i+=rng.uniform(.001,.999)
            else:j+=rng.uniform(.001,.999)
            try:
                p,_=recipe.factory(i,j);p=engine.parameters(p);yield p,dict(method='interstitial_recipe_axes',i=i,j=j)
            except Exception as _eda_exc:_eda_handled_error(_eda_exc);continue
    # Local numerical changes, from a previously accepted operating point.
    # Preserve input type; no synthetic string or ID variations.
    for _ in range(28):
        source=rng.choice(accepted_seed_slots) if accepted_seed_slots else 1
        try:
            cfg=configuration(fid,source);p=copy.deepcopy(cfg['parameters'] or MODELS[fid].defaults);engine=strategy(fid,source)
            paths=list(_numeric_paths(p))
            if not paths:continue
            path,v=rng.choice(paths)
            if type(v) is int:
                dv=rng.choice([-3,-2,-1,1,2,3]);z=v+dv
            else:
                factor=rng.uniform(.91,1.09);z=v*factor if v else rng.uniform(-.01,.01)
            if z==v or not math.isfinite(z):continue
            _set(p,path,z);p=engine.parameters(p)
            yield p,dict(method='local_numeric_perturbation',source_slot=source,path=list(path),previous=v,value=z)
        except Exception as _eda_exc:_eda_handled_error(_eda_exc);continue
