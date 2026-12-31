"""Common local 3D parameter editor, API and desktop execution adapter."""
from typing import Any as _EDAAny
import copy,tempfile
from pathlib import Path
from .spec import require
from .workflow031 import run,finite
from .engineering_project import compile_geometry
def edit(spec: '_EDAAny',changes: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(isinstance(spec,dict) and spec.get('kind')=='engineering' and isinstance(spec.get('project'),dict),'Engineering project required')
    p=copy.deepcopy(spec);g=p['project']['geometry']
    allowed={'cylinder':{'radius_m','height_m','angular','radial'},'annulus':{'radius_m','inner_radius_m','height_m','angular','radial'},'frustum':{'bottom_radius_m','top_radius_m','height_m','inner_ratio','angular','radial'},'rounded_rectangle':{'width_m','depth_m','height_m','fillet_radius_m','corner_segments','radial'}}
    require(isinstance(changes,dict) and 1<=len(changes)<=8 and set(changes)<=allowed.get(g.get('kind'),set()) and all(finite(x) for x in changes.values()),'Unsupported parameter edit')
    g.update(changes);_,verification=compile_geometry(p['project']);return p,verification
def desktop_submit(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':return run(spec,dest)
def api_submit(spec: '_EDAAny',changes: '_EDAAny'=None,include_view: 'bool'=False) -> '_EDAAny':
    verification=None
    if changes is not None:spec,verification=edit(spec,changes)
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)/'run';r=desktop_submit(spec,d);r['geometry_verification']=verification
        if include_view and (d/'viewer.html').exists():
            require((d/'viewer.html').stat().st_size<=20000000,'Viewer transfer budget');r['viewer_html']=(d/'viewer.html').read_text()
        return r
