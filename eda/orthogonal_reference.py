"""Independent slab/interval union volume oracle for axis-aligned solids.
No tetrahedral coordinates or connectivity used by the analytic union calculation.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from .spec import require
def union_volume(boxes: '_EDAAny') -> '_EDAAny':
    xs=sorted({b[k][0] for b in boxes for k in ("min_m","max_m")});total=0.
    for a,b in zip(xs,xs[1:]):
        active=[box for box in boxes if box["min_m"][0]<=a and b<=box["max_m"][0]]
        ys=sorted({box[k][1] for box in active for k in ("min_m","max_m")})
        for c,d in zip(ys,ys[1:]):
            spans=sorted((box["min_m"][2],box["max_m"][2]) for box in active if box["min_m"][1]<=c and d<=box["max_m"][1])
            zlen=0.;lo=hi=None
            for m,n in spans:
                if hi is None:lo,hi=m,n
                elif m<=hi:hi=max(hi,n)
                else:zlen+=hi-lo;lo,hi=m,n
            if hi is not None:zlen+=hi-lo
            total+=(b-a)*(d-c)*zlen
    return total
def verification(spec: '_EDAAny',mesh: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    v=np.array(mesh["vertices_m"]);t=np.array(mesh["tetrahedra"]);vol=np.linalg.det(v[t[:,1:]]-v[t[:,:1]])/6
    labels=np.array(mesh["cell_materials"]);exact=union_volume(spec["boxes"]);refs={}
    for name in sorted(set(labels)):
        target=union_volume([b for b in spec["boxes"] if b["material"]==name]);computed=float(vol[labels==name].sum());require(math.isclose(computed,target,rel_tol=1e-10),"Material volume mismatch")
        refs[name]={"exact_volume_m3":target,"mesh_volume_m3":computed}
    require(math.isclose(sum(r["exact_volume_m3"] for r in refs.values()),exact,rel_tol=1e-10),"Overlapping material volumes")
    computed=float(vol.sum());grade=100*max(0.,1-abs(computed/exact-1))
    return dict(mesh_volume_m3=computed,exact_cad_volume_m3=exact,volume_grade=grade,materials=refs)
