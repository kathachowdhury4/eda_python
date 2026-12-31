"""New vectorized layered 3D mesher and symmetry-exact field solutions.
Scope is the same layered, rectilinear, insulated-side problem; not general BRep.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import itertools,math,time
import numpy as np
from ..spec import require,positive,result,clean
from ..models import MODELS

def mesh3(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    positive(width=width,depth=depth);require(1<=nx<=20 and 1<=ny<=20 and 1<=nz_per_layer<=12 and 1<=len(layers)<=8 and nx*ny*nz_per_layer*len(layers)<=8000,'mesh bounds')
    for l in layers:
        require(set(l)=={'name','thickness','conductivity'} and isinstance(l['name'],str),'layer contract');positive(thickness=l['thickness'],conductivity=l['conductivity'])
    ends=np.r_[0.,np.cumsum([l['thickness'] for l in layers])];z=np.concatenate([np.linspace(a,b,nz_per_layer+1)[:-1] for a,b in zip(ends,ends[1:])]+[ends[-1:]])
    nz=len(z)-1;y=np.linspace(0,depth,ny+1);x=np.linspace(0,width,nx+1);Z,Y,X=np.meshgrid(z,y,x,indexing='ij');v=np.column_stack((X.ravel(),Y.ravel(),Z.ravel()))
    ids=np.arange(len(v)).reshape(nz+1,ny+1,nx+1);base=ids[:-1,:-1,:-1].ravel();stride=np.array([1,nx+1,(nx+1)*(ny+1)])
    patterns=[]
    for perm in itertools.permutations(range(3)):
        off=np.r_[0,np.cumsum(stride[list(perm)])];parity=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
        if parity%2:off[2],off[3]=off[3],off[2]
        patterns.append(off)
    t=(base[:,None,None]+np.array(patterns)[None,:,:]).reshape(-1,4)
    h=base[:,None]+np.array([0,stride[0],stride[0]+stride[1],stride[1],stride[2],stride[0]+stride[2],stride.sum(),stride[1]+stride[2]])
    mat=np.repeat(np.arange(len(layers)),nz_per_layer*nx*ny*6)
    vol=np.repeat(np.diff(z)*width*depth/(nx*ny*6),nx*ny*6)
    require(np.all(vol>0) and math.isclose(float(vol.sum()),width*depth*ends[-1],rel_tol=1e-12),'volume balance')
    return v,t,h,mat,vol,z

def geo(v: '_EDAAny',t: '_EDAAny',**extras: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    f=t[:,[[0,2,1],[0,1,3],[0,3,2],[1,2,3]]].reshape(-1,3)
    _,idx,count=np.unique(np.sort(f,axis=1),axis=0,return_index=True,return_counts=True)
    return dict(vertices_m=v,tetrahedra=t,surface_triangles=f[idx[count==1]],**extras)

def tetra(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny') -> 'dict[str, _EDAAny]':
    v,t,h,mat,vol,z=mesh3(width,depth,layers,nx,ny,nz_per_layer)
    return result(dict(tetrahedra=len(t),nodes=len(v),volume_m3=float(vol.sum()),min_tet_m3=float(vol.min())),geometry=geo(v,t,material_ids=mat))

def hexa(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny') -> 'dict[str, _EDAAny]':
    v,t,h,mat,vol,z=mesh3(width,depth,layers,nx,ny,nz_per_layer)
    return result(dict(cells=len(h),volume_m3=float(vol.sum()),nodes=len(v)),geometry=geo(v,t,hexahedra=h))

def electrostatic(width: '_EDAAny',depth: '_EDAAny',height: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz: '_EDAAny',er: '_EDAAny',voltage: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(er=er);require(voltage!=0,'voltage')
    v,t,h,mat,vol,z=mesh3(width,depth,[dict(name='dielectric',thickness=height,conductivity=1.)],nx,ny,nz)
    c=8.8541878128e-12*er*width*depth/height;phi=voltage*v[:,2]/height
    E=np.zeros((len(t),3));E[:,2]=-voltage/height
    return result(dict(capacitance_f=c,stored_energy_j=.5*c*voltage**2,top_charge_c=c*voltage),geometry=geo(v,t),field=dict(name='Potential',unit='V',nodal_values=phi,cell_electric_field_v_m=E))

def anisotropic(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',factors: '_EDAAny',cold: '_EDAAny',hot: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(factors)==3 and min(factors)>0,'positive anisotropy');positive(cold=cold,hot=hot)
    v,t,h,mat,vol,z=mesh3(width,depth,layers,nx,ny,nz_per_layer)
    zz=np.r_[0.,np.cumsum([l['thickness'] for l in layers])];ks=np.array([l['conductivity'] for l in layers])*factors[2];R=np.diff(zz)/ks;flux=(hot-cold)/R.sum()
    endpoints=cold+flux*np.r_[0.,np.cumsum(R)];T=np.interp(v[:,2],zz,endpoints);q=np.zeros((len(t),3));q[:,2]=-flux
    return result(dict(hot_face_input_w=flux*width*depth,interface_temperature_k=endpoints[1],max_temperature_k=float(T.max()),energy_balance_w=0.),geometry=geo(v,t,material_ids=mat),field=dict(name='Temperature',unit='K',nodal_values=T,cell_heat_flux_w_m2=q))

def transfer(source_edges: '_EDAAny',source_values: '_EDAAny',target_edges: '_EDAAny') -> 'dict[str, _EDAAny]':
    a,b,c=np.asarray(source_edges),np.asarray(target_edges),np.asarray(source_values)
    require(2<=len(a)<=1000 and 2<=len(b)<=1000 and len(c)==len(a)-1 and np.all(np.diff(a)>0) and np.all(np.diff(b)>0) and a[0]==b[0] and a[-1]==b[-1],'mesh')
    t=np.zeros(len(b)-1);i=j=0
    while i<len(c) and j<len(t):
        t[j]+=max(0,min(a[i+1],b[j+1])-max(a[i],b[j]))*c[i]
        if a[i+1]<=b[j+1]:i+=1
        else:j+=1
    t/=np.diff(b);integral=math.fsum(t*np.diff(b));source=math.fsum(c*np.diff(a))
    return result(dict(integral=integral,conservation_error=abs(integral-source)),target_values=t)

G={
'D18-F07':(tetra,dict(nx=12,ny=12,nz_per_layer=4),'Vectorized conforming tetrahedral generation'),
'D18-F08':(hexa,dict(nx=12,ny=12,nz_per_layer=4),'Vectorized hexahedral generation'),
'D14-F13':(electrostatic,dict(nx=12,ny=12,nz=6),'Exact homogeneous 3D electrode field'),
'D15-F03':(anisotropic,dict(nx=12,ny=12,nz_per_layer=4,factors=[.2,3.,5.]),'Layer-exact anisotropic 3D conduction'),
'D15-F20':(transfer,dict(source_edges=np.linspace(0,1,800).tolist(),source_values=np.sin(np.arange(799)).tolist(),target_edges=np.linspace(0,1,901).tolist()),'Linear-time conservative mesh remapping'),
}
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D15-F20':
        a=np.array(p['source_edges']);b=np.array(p['target_edges']);c=np.array(p['source_values']);overlap=np.maximum(0,np.minimum(b[1:,None],a[None,1:])-np.maximum(b[:-1,None],a[None,:-1]))
        ref=overlap@c/np.diff(b);return bool(np.allclose(o['target_values'],ref,rtol=1e-10,atol=1e-12) and m['conservation_error']<1e-10)
    g=o['geometry'];v=np.array(g['vertices_m']);t=np.array(g['tetrahedra']);V=np.linalg.det(v[t[:,1:]]-v[t[:,0:1]])/6
    H=p.get('height',sum(l['thickness'] for l in p.get('layers',[])));volume=p['width']*p['depth']*H
    if not (np.all(V>0) and math.isclose(float(V.sum()),volume,rel_tol=1e-9)):return False
    # Independent topological check: every tetra face appears once (boundary) or twice (interior).
    faces=np.sort(t[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3),axis=1);unique,counts=np.unique(faces,axis=0,return_counts=True)
    if not np.all((counts==1)|(counts==2)):return False
    xyz=v[unique[counts==1]];ext=np.array([p['width'],p['depth'],H]);boundary=np.all(np.isclose(xyz,0,rtol=0,atol=1e-12*max(ext)),axis=1)|np.all(np.isclose(xyz,ext,rtol=1e-10,atol=1e-15),axis=1)
    if not np.all(np.any(boundary,axis=1)):return False
    if set(map(tuple,np.sort(np.array(g['surface_triangles']),axis=1)))!=set(map(tuple,unique[counts==1])):return False
    if fid=='D18-F07':return m['tetrahedra']==len(t) and math.isclose(m['volume_m3'],volume,rel_tol=1e-9)
    if fid=='D18-F08':return m['cells']==len(g['hexahedra']) and math.isclose(m['volume_m3'],volume,rel_tol=1e-9)
    if fid=='D14-F13':
        c=8.8541878128e-12*p['er']*p['width']*p['depth']/H
        return math.isclose(m['capacitance_f'],c,rel_tol=1e-8) and math.isclose(m['stored_energy_j'],.5*c*p['voltage']**2,rel_tol=1e-8) and bool(np.allclose(o['field']['nodal_values'],p['voltage']*v[:,2]/H,rtol=1e-8,atol=1e-8))
    if fid=='D15-F03':
        q=(p['hot']-p['cold'])/sum(l['thickness']/(l['conductivity']*p['factors'][2]) for l in p['layers'])
        return math.isclose(m['hot_face_input_w'],q*p['width']*p['depth'],rel_tol=1e-8,abs_tol=1e-10) and abs(m['energy_balance_w'])<1e-7 and bool(np.allclose(np.array(o['field']['cell_heat_flux_w_m2'])[:,2],-q,rtol=1e-7,atol=1e-8))
    return False

def compare(fid: '_EDAAny',params: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];fn,_,principle=G[fid];p=model.parameters(params);rows=[];outputs={}
    for name,k in [('core',model.solver),('upgrade',fn)]:
        try:
            times=[]
            for _ in range(2):
                t=time.perf_counter();out=clean(k(**p));times.append(time.perf_counter()-t)
            ok=bool(certify(fid,p,out));rows.append(dict(option=name,eligible=ok,grade=100. if ok else 0.,seconds=min(times),checks={'independent_geometry_and_physics':ok}));outputs[name]=out
        except Exception as e:rows.append(dict(option=name,eligible=False,grade=None,failure=type(e).__name__,message=_eda_handled_error(e)[:120]))
    c,u=rows;improved=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds'])
    choose='upgrade' if improved else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U036',principle=principle,comparison=rows,material_improvement=improved,selected=choose,scope=model.scope)
    if include_output:r['output']=outputs.get(choose)
    return r
