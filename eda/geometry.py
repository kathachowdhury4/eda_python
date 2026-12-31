"""3D meshing and genuine piecewise-linear tetrahedral heat FEM, SI dimensions."""
from typing import Any as _EDAAny
from itertools import permutations
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from .spec import model,result,require,positive,nonnegative,ValidationError
STACK=dict(width=.01,depth=.01,layers=[{"name":"Silicon","thickness":.001,"conductivity":10.},{"name":"Interposer","thickness":.001,"conductivity":20.}],nx=4,ny=4,nz_per_layer=2)
def mesh(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',*,max_nx: 'int'=20) -> 'tuple[_EDAAny, ...]':
    positive(width=width,depth=depth);require(20<=max_nx<=160 and 1<=nx<=max_nx and 1<=ny<=20 and 1<=nz_per_layer<=12 and 1<=len(layers)<=8,"Mesh bound exceeded")
    require(nx*ny*nz_per_layer*len(layers)<=8000,"Cell budget exceeded")
    z=[0.];layer_index=[]
    for i,l in enumerate(layers):
        require(isinstance(l,dict) and set(l)=={"name","thickness","conductivity"} and isinstance(l["name"],str),"Layer name/thickness/conductivity required")
        positive(thickness=l["thickness"],conductivity=l["conductivity"])
        base=z[-1];z.extend(np.linspace(base,base+l["thickness"],nz_per_layer+1)[1:]);layer_index.extend([i]*nz_per_layer)
    x=np.linspace(0,width,nx+1);y=np.linspace(0,depth,ny+1);nz=len(z)-1
    v=np.array([(a,b,c) for c in z for b in y for a in x])
    def idx(i: '_EDAAny',j: '_EDAAny',k: '_EDAAny') -> '_EDAAny':return (k*(ny+1)+j)*(nx+1)+i
    tet=[];mat=[];hexs=[]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                hexs.append([idx(i+dx,j+dy,k+dz) for dx,dy,dz in [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]])
                for perm in permutations(range(3)):
                    p=[i,j,k];ids=[idx(*p)]
                    for axis in perm:p[axis]+=1;ids.append(idx(*p))
                    # positively oriented tetrahedra
                    q=v[ids];det=np.linalg.det((q[1:]-q[0]).T)
                    require(abs(det)>1e-30,"Degenerate tetrahedron")
                    if det<0:ids[2],ids[3]=ids[3],ids[2]
                    tet.append(ids);mat.append(layer_index[k])
    t=np.array(tet,dtype=int);vol=np.linalg.det(v[t[:,1:]]-v[t[:,0:1]])/6
    require(np.all(vol>0),"Inverted tetrahedron")
    expected=width*depth*z[-1]
    require(math.isclose(float(vol.sum()),expected,rel_tol=1e-9),"Mesh volume mismatch")
    return v,t,np.array(mat),vol,np.array(hexs),np.array(z)

def boundaries(tets: '_EDAAny') -> 'list[_EDAAny]':
    counts={}
    for t in tets:
        for idx in ((0,2,1),(0,1,3),(0,3,2),(1,2,3)):
            f=tuple(int(t[i]) for i in idx);k=tuple(sorted(f))
            counts[k]=(counts.get(k,(0,f))[0]+1,f)
    return [f for n,f in counts.values() if n==1]

def geo(v: '_EDAAny',t: '_EDAAny',**kwargs: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    return {"vertices_m":v,"tetrahedra":t,"surface_triangles":boundaries(t),**kwargs}
@model("D18-F07","Conforming tetrahedral mesh","Layer-aligned rectilinear domain triangulated into conforming tetrahedra; no curved surfaces","SI",STACK,dict(tetrahedra=384,volume_m3=2e-7),atol=1e-13)
def tetra(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny') -> 'dict[str, _EDAAny]':
    v,t,mat,vol,h,z=mesh(width,depth,layers,nx,ny,nz_per_layer)
    return result({"tetrahedra":len(t),"nodes":len(v),"volume_m3":vol.sum(),"min_tet_m3":vol.min()},geometry=geo(v,t,material_ids=mat))
@model("D18-F08","Hexahedral thermal mesh","Conforming structured rectangular hexahedra","SI",STACK,dict(cells=64,volume_m3=2e-7),atol=1e-13)
def hexa(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny') -> 'dict[str, _EDAAny]':
    v,t,mat,vol,h,z=mesh(width,depth,layers,nx,ny,nz_per_layer)
    return result({"cells":len(h),"volume_m3":vol.sum(),"nodes":len(v)},geometry=geo(v,t,hexahedra=h))
@model("D18-F11","Box signed distance","Analytic signed distance to axis-aligned box centered at origin","SI",dict(point=[0.,0.,0.],half_extent=[1.,2.,3.]),dict(distance_m=-1.))
def sdf(point: 'list[_EDAAny]',half_extent: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(point)==len(half_extent)==3 and min(half_extent)>0,"Invalid point/half extent");q=np.abs(point)-np.array(half_extent)
    return result({"distance_m":np.linalg.norm(np.maximum(q,0))+min(max(q),0)})
@model("D18-F19","Chiplet coordinate transform","Rigid planar rotation plus XYZ translation; angle in degrees","SI",dict(point=[1.,0.,0.],translation=[1.,2.,3.],angle=90.),dict(x=1.,y=3.,z=3.))
def transform(point: 'list[_EDAAny]',translation: 'list[_EDAAny]',angle: 'float') -> 'dict[str, _EDAAny]':
    require(len(point)==len(translation)==3,"3-component transform required");a=math.radians(angle);R=np.array([[math.cos(a),-math.sin(a),0],[math.sin(a),math.cos(a),0],[0,0,1]])
    p=R@point+translation;return result(dict(zip(("x","y","z"),p)))
def cad_solid(layers: '_EDAAny',width: '_EDAAny',depth: '_EDAAny') -> '_EDAAny':
    try:import cadquery as cq
    except ImportError as e:raise ValidationError("Optional CadQuery dependency required for exact BRep") from e
    positive(width=width,depth=depth);require(1<=len(layers)<=8,"Layer limit")
    solids=[];z=0.
    # CadQuery model uses millimetres; input/output domain remains SI.
    for l in layers:
        require(set(l)=={"name","thickness","conductivity"},"Layer fields invalid");positive(thickness=l["thickness"],conductivity=l["conductivity"])
        solids.append(cq.Workplane("XY").box(width*1000,depth*1000,l["thickness"]*1000,centered=(False,False,False)).translate((0,0,z*1000)).val());z+=l["thickness"]
    return cq.Compound.makeCompound(solids)
@model("D18-F03","Layer-stack BRep","Exact rectangular stack solids via optional CadQuery/Open CASCADE native dependency; not a general CAD kernel","SI",dict(width=.01,depth=.01,layers=STACK["layers"]),dict(volume_m3=2e-7,solid_count=2),atol=1e-12)
def brep(width: 'float',depth: 'float',layers: '_EDAAny') -> 'dict[str, _EDAAny]':
    s=cad_solid(layers,width,depth);verts,tri=s.tessellate(.02)
    return result({"volume_m3":s.Volume()*1e-9,"solid_count":len(s.Solids())},geometry={"vertices_m":[[v.x/1000,v.y/1000,v.z/1000] for v in verts],"surface_triangles":tri})
@model("D18-F05","Parametric rectangular extrusion","Exact rectangular extrusion with CadQuery, tessellated render; no arbitrary feature history","SI",dict(width=.01,depth=.01,height=.002),dict(volume_m3=2e-7,solid_count=1),atol=1e-12)
def extrude(width: 'float',depth: 'float',height: 'float') -> 'dict[str, _EDAAny]':
    return brep(width,depth,[{"name":"Extrusion","thickness":height,"conductivity":1.}])

@model("D15-F01","3D steady Fourier conduction","P1 conforming tetrahedral FEM; isotropic layered solids; z-face Dirichlet, insulated sides, uniform volumetric source","SI",dict(**STACK,cold=300.,hot=340.,heat=0.),dict(interface_temperature_k=326.6666666667,hot_face_input_w=26.6666666667),rtol=1e-7,atol=1e-8)
def thermal(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',cold: 'float',hot: 'float',heat: 'float') -> 'dict[str, _EDAAny]':
    positive(cold=cold,hot=hot);nonnegative(heat=heat)
    v,t,mat,vol,h,z=mesh(width,depth,layers,nx,ny,nz_per_layer)
    # gradients of nodal linear shape functions: coefficients of inverse interpolation matrix.
    X=np.concatenate([np.ones((len(t),4,1)),v[t]],axis=2)
    grad=np.linalg.inv(X)[:,1:,:]
    conductivity=np.array([l["conductivity"] for l in layers])[mat]
    local=np.einsum("tki,tkj->tij",grad,grad)*(conductivity*vol)[:,None,None]
    ii=np.repeat(t,4,axis=1).ravel();jj=np.tile(t,(1,4)).ravel()
    K=coo_matrix((local.ravel(),(ii,jj)),shape=(len(v),len(v))).tocsr()
    f=np.zeros(len(v));np.add.at(f,t.ravel(),np.repeat(heat*vol/4,4))
    bottom=np.flatnonzero(v[:,2]==z[0]);top=np.flatnonzero(v[:,2]==z[-1]);fixed=np.r_[bottom,top];free=np.setdiff1d(np.arange(len(v)),fixed)
    T=np.zeros(len(v));T[bottom]=cold;T[top]=hot
    if len(free):T[free]=spsolve(K[free][:,free],f[free]-K[free][:,fixed]@T[fixed])
    require(np.all(np.isfinite(T)),"Nonfinite thermal solution")
    residual=K@T-f
    free_error=float(np.max(np.abs(residual[free]))) if len(free) else 0.
    scale=max(1.,abs(float(residual[top].sum())),abs(float(residual[bottom].sum())),abs(float(f.sum())))
    balance=abs(float(residual[fixed].sum()+f.sum()))
    require(free_error<1e-8*scale and balance<1e-8*scale,"Thermal residual or energy balance failure")
    Tmid=float(T[np.isclose(v[:,2],z[nz_per_layer],rtol=1e-10,atol=1e-15)].mean())
    q=-conductivity[:,None]*np.einsum("tki,ti->tk",grad,T[t])
    return result({"nodes":len(v),"tetrahedra":len(t),"max_temperature_k":float(T.max()),"min_temperature_k":float(T.min()),"interface_temperature_k":Tmid,"hot_face_input_w":residual[top].sum(),"cold_face_input_w":residual[bottom].sum(),"generated_w":f.sum(),"balance_error_w":balance,"free_residual_w":free_error},geometry=geo(v,t,material_ids=mat),field={"name":"Temperature","unit":"K","nodal_values":T,"cell_heat_flux_w_m2":q})
@model("D15-F04","Thermal RC network","Lumped single thermal node, step power, constant resistance and capacitance","SI",dict(r=2.,c=5.,power=10.,ambient=300.,time=10.),dict(temperature_k=300+20*(1-math.exp(-1))))
def thermal_rc(r: 'float',c: 'float',power: 'float',ambient: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,ambient=ambient);nonnegative(power=power,time=time);return result({"temperature_k":ambient+power*r*(1-math.exp(-time/(r*c)))})
@model("D15-F05","Thermal contact resistance","Uniform interface contact conductance","SI",dict(h=1000.,area=.01),dict(resistance_k_w=.1))
def contact(h: 'float',area: 'float') -> 'dict[str, _EDAAny]':
    positive(h=h,area=area);return result({"resistance_k_w":1/(h*area)})
@model("D15-F06","Convection boundary","Newton cooling, uniform prescribed h and surface temperature","SI",dict(h=10.,area=.1,surface=330.,ambient=300.),dict(heat_w=30.))
def convection(h: 'float',area: 'float',surface: 'float',ambient: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(h=h,area=area);positive(surface=surface,ambient=ambient);return result({"heat_w":h*area*(surface-ambient)})
@model("D15-F07","Radiation boundary","Diffuse gray small surface facing large isothermal enclosure","SI",dict(emissivity=1.,area=1.,surface=400.,ambient=300.),dict(heat_w=5.670374419e-8*(400**4-300**4)))
def radiation(emissivity: 'float',area: 'float',surface: 'float',ambient: 'float') -> 'dict[str, _EDAAny]':
    require(0<=emissivity<=1,"Invalid emissivity");positive(surface=surface,ambient=ambient);nonnegative(area=area);return result({"heat_w":emissivity*area*5.670374419e-8*(surface**4-ambient**4)})
@model("D15-F13","Junction temperature compact","Single steady junction-to-ambient thermal resistance","SI",dict(power=10.,theta=2.,ambient=300.),dict(junction_k=320.))
def junction(power: 'float',theta: 'float',ambient: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(power=power,theta=theta);positive(ambient=ambient);return result({"junction_k":ambient+power*theta})
@model("D15-F19","Electrothermal fixed point","Single resistor, linear TCR, constant current and lumped thermal R; stable feedback only","SI",dict(r0=10.,alpha=.01,i=1.,theta=2.,ambient=300.,tol=1e-8,max_iter=500),dict(temperature_k=325.,power_w=12.5))
def coupling(r0: 'float',alpha: 'float',i: 'float',theta: 'float',ambient: 'float',tol: 'float',max_iter: 'int') -> 'dict[str, _EDAAny]':
    positive(r0=r0,theta=theta,ambient=ambient,tol=tol);require(1<=max_iter<=5000,"Iteration range");gain=i*i*r0*alpha*theta
    require(abs(gain)<1,"Unstable thermal feedback")
    T=ambient
    for k in range(max_iter):
        r=r0*(1+alpha*(T-ambient));positive(resistance=r);new=ambient+theta*i*i*r
        if abs(new-T)<tol:
            T=new;break
        T=new
    else:raise ValidationError("Electrothermal convergence failure")
    return result({"temperature_k":T,"power_w":i*i*r0*(1+alpha*(T-ambient)),"iterations":k+1})
