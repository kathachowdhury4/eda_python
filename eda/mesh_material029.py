"""Bounded 3D graded wedge FEM, piecewise-linear thermal cards and deterministic mesh decomposition."""
from typing import Any as _EDAAny
import math,numpy as np
from collections import defaultdict
from .spec import require,clean,result
from .simulation_project import prepare_project
from .mesh_solver import assemble,constraints,scalar_fem,tetra_data
from .geometry import geo

def wedge_shape(r: '_EDAAny',s: '_EDAAny',z: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    b=np.array([1-r-s,r,s]);db=np.array([[-1,-1],[1,0],[0,1]])
    N=np.r_[b*(1-z),b*z]
    D=np.vstack((np.column_stack((db*(1-z),-b)),np.column_stack((db*z,b))))
    return N,D

def prism(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True)
    require(not c['is_import'] and not c['conv'] and not c['flux'] and set(p['temperature_k'])=={'z_min','z_max'},'Structured graded prism stack with axial Dirichlet BC')
    require(set(d)=={'growth_ratio','analytic_reference'} and type(d['analytic_reference']) is bool,'Prism controls')
    growth=d['growth_ratio'];require(type(growth) in (int,float) and 1<=growth<=3,'Layer growth ratio [1,3]')
    nx,ny,nz=p['mesh'];z=[0.];m=[]
    for i,l in enumerate(c['ls']):
        w=growth**np.arange(nz,dtype=float);z.extend((z[-1]+np.cumsum(w)/w.sum()*l['thickness_m']).tolist());m.extend([i]*nz)
    v=np.array([(x,y,t) for t in z for y in np.linspace(0,p['depth_m'],ny+1) for x in np.linspace(0,p['width_m'],nx+1)])
    def idx(i: '_EDAAny',j: '_EDAAny',k: '_EDAAny') -> '_EDAAny':return (k*(ny+1)+j)*(nx+1)+i
    wedges=[];tt=[];mat=[];tm=[]
    for k in range(len(z)-1):
      for j in range(ny):
       for i in range(nx):
        b=[idx(i,j,k),idx(i+1,j,k),idx(i+1,j+1,k),idx(i,j+1,k)];top=[idx(i,j,k+1),idx(i+1,j,k+1),idx(i+1,j+1,k+1),idx(i,j+1,k+1)]
        for tri in ((0,1,2),(0,2,3)):
            w=[b[x] for x in tri]+[top[x] for x in tri];wedges.append(w);mat.append(m[k])
            # Viewer tetrahedra preserve the same shared vertical-face diagonals.
            order=np.argsort(w[:3]);a,b1,c1=[w[x] for x in order];A,B,C=[w[x+3] for x in order]
            for t in ([a,b1,c1,C],[a,b1,B,C],[a,A,B,C]):
                if np.linalg.det(v[t[1:]]-v[t[0]])<0:t[2],t[3]=t[3],t[2]
                tt.append(t);tm.append(m[k])
    w=np.array(wedges);t=np.array(tt);mat=np.array(mat);verts=v[w];local=np.zeros((len(w),6,6));load=np.zeros((len(w),6));vol=np.zeros(len(w));mindet=math.inf
    k=np.array([l['k_w_mk'] for l in c['ls']])[mat];q=np.array([l['heat_w_m3'] for l in c['ls']])[mat]
    for r,s in ((1/6,1/6),(2/3,1/6),(1/6,2/3)):
      for zz in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
        N,D=wedge_shape(r,s,zz);J=np.einsum('eia,ib->eab',verts,D);det=np.linalg.det(J);require(np.all(det>0),'Positive wedge Jacobian');mindet=min(mindet,float(det.min()))
        G=np.einsum('ib,eba->eia',D,np.linalg.inv(J));weight=det/12;local+=np.einsum('eia,eja,e->eij',G,G,k*weight);load+=N[None,:]*(q*weight)[:,None];vol+=weight
    K=assemble(w,local,len(v));F=np.zeros(len(v));np.add.at(F,w.ravel(),load.ravel())
    lo,hi=p['temperature_k']['z_min'],p['temperature_k']['z_max'];fixed={int(i):lo for i in np.flatnonzero(v[:,2]==0)};upper=np.flatnonzero(v[:,2]==z[-1]);fixed.update({int(i):hi for i in upper})
    U,R,err=constraints(K,F,fixed);balance=abs(float(R.sum()+q@vol));require(min(U)>0 and balance<1e-8+1e-7*max(abs(q@vol),np.max(abs(R))),'Thermal balance')
    expected_vol=p['width_m']*p['depth_m']*z[-1];require(math.isclose(float(vol.sum()),expected_vol,rel_tol=1e-10),'Wedge volume')
    refs={}
    if d['analytic_reference']:
        require(np.all(q==0),'Zero-source layered heat reference')
        ex=p['width_m']*p['depth_m']*(hi-lo)/sum(l['thickness_m']/l['k_w_mk'] for l in c['ls']);actual=float(R[upper].sum());grade=None if ex==0 else 100*max(0,1-abs(actual/ex-1));require(abs(actual)<1e-9 if grade is None else grade>=95,'Prism reference');refs=dict(grade=grade,expected_heat_w=ex,actual_heat_w=actual)
    metrics=dict(nodes=len(v),prism_cells=len(w),volume_m3=float(vol.sum()),minimum_jacobian=mindet,energy_balance_error_w=balance,free_residual_w=err,layer_min_m=float(min(np.diff(z))),layer_max_m=float(max(np.diff(z))))
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t,prisms=w,material_ids=tm),field={'name':'Prism thermal field','unit':'K','nodal_values':U}),qualification='not_industry_qualified'))

class ThermalCard:
    """Positive, piecewise-linear conductivity with exact integral/inverse."""
    def __init__(self: 'ThermalCard',rows: '_EDAAny') -> None:
        require(isinstance(rows,list) and 2<=len(rows)<=1000 and all(isinstance(r,list) and len(r)==2 and all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in r) for r in rows),'Thermal card [temperature K, conductivity W/mK]')
        T,k=np.asarray(rows,float).T;require(np.all(np.diff(T)>0),'Strictly increasing temperature knots');self.T=T;self.k=k;self.cum=np.r_[0.,np.cumsum(np.diff(T)*(k[:-1]+k[1:])/2)];require(np.isfinite(self.cum).all() and np.all(np.diff(self.cum)>0),'Card integral range')
    def integral(self: 'ThermalCard',T: '_EDAAny') -> '_EDAAny':
        T=np.asarray(T,float);require(np.isfinite(T).all() and np.all((T>=self.T[0])&(T<=self.T[-1])),'Temperature outside qualified card range')
        i=np.clip(np.searchsorted(self.T,T,side='right')-1,0,len(self.T)-2);x=T-self.T[i];a=(self.k[i+1]-self.k[i])/(self.T[i+1]-self.T[i]);return self.cum[i]+self.k[i]*x+a*x*x/2
    def inverse(self: 'ThermalCard',u: '_EDAAny') -> '_EDAAny':
        u=np.asarray(u,float);tol=1e-10*max(self.cum[-1],1);require(np.isfinite(u).all() and np.all((u>=-tol)&(u<=self.cum[-1]+tol)),'Computed temperature outside card range')
        u=np.clip(u,0,self.cum[-1]);i=np.clip(np.searchsorted(self.cum,u,side='right')-1,0,len(self.T)-2);du=u-self.cum[i];a=(self.k[i+1]-self.k[i])/(self.T[i+1]-self.T[i]);return self.T[i]+2*du/(self.k[i]+np.sqrt(self.k[i]**2+2*a*du))

def card_thermal(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);require(set(d)=={'material_card','analytic_reference'} and type(d['analytic_reference']) is bool,'Material-card controls')
    require(len(c['ls'])==1 and not c['conv'] and not c['flux'] and c['thermal'],'Homogeneous card and Dirichlet/insulated boundaries only')
    card=ThermalCard(d['material_card']);bc=[[i,float(card.integral(T))] for i,T in c['thermal']]
    v,t,vol,u,R,err,grad,_=scalar_fem(c['v'],c['t'],1.,c['props']['heat_w_m3'],bc);T=card.inverse(u);balance=abs(float(R.sum()+c['props']['heat_w_m3']@vol));require(balance<1e-8+1e-7*max(np.max(abs(R)),abs(c['props']['heat_w_m3']@vol)),'Material heat balance')
    refs={}
    if d['analytic_reference']:
        require(not c['is_import'] and set(p['temperature_k'])=={'z_min','z_max'} and np.all(c['props']['heat_w_m3']==0),'Axial source-free reference')
        # independent test computes analytical card integral separately
        lo,hi=p['temperature_k']['z_min'],p['temperature_k']['z_max'];ex=p['width_m']*p['depth_m']*(card.integral(hi)-card.integral(lo))/c['extent'][2];actual=float(R[np.flatnonzero(v[:,2]==v[:,2].max())].sum());grade=None if ex==0 else 100*max(0,1-abs(actual/ex-1));require(abs(actual)<1e-9 if grade is None else grade>=95,'Kirchhoff flux reference');refs=dict(grade=grade,expected_heat_w=float(ex),actual_heat_w=actual)
    metrics=dict(nodes=len(v),cells=len(t),energy_balance_error_w=balance,free_residual_w=err,minimum_temperature_k=float(T.min()),maximum_temperature_k=float(T.max()))
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t),field={'name':'Temperature-dependent conductivity','unit':'K','nodal_values':T,'cell_heat_flux_w_m2':-grad}),qualification='not_industry_qualified'))

def partition(vertices: '_EDAAny',tets: '_EDAAny',parts: 'int') -> '_EDAAny':
    v,t,vol,_,_=tetra_data(vertices,tets)
    require(type(parts) is int and 1<=parts<=min(len(t),64),'Partition count')
    # Recursive median geometry bisection with deterministic cell-ID tie breaking.
    cent=v[t].mean(axis=1);groups=[]
    def split(ids: '_EDAAny',n: '_EDAAny') -> None:
        if n==1:groups.append(np.sort(ids));return
        axis=int(np.argmax(np.ptp(cent[ids],axis=0)));order=ids[np.lexsort((ids,cent[ids,axis]))];n1=n//2;cut=len(ids)*n1//n;split(order[:cut],n1);split(order[cut:],n-n1)
    split(np.arange(len(t)),parts);owner=np.empty(len(t),int)
    for i,g in enumerate(groups):owner[g]=i
    faces=defaultdict(list)
    for i,cell in enumerate(t):
        for j in range(4):faces[tuple(sorted(np.delete(cell,j)))].append(i)
    halos=[set() for _ in groups];cut=0
    for ids in faces.values():
        if len(ids)==2:
            a,b=ids;pa,pb=owner[a],owner[b]
            if pa!=pb:halos[pa].add(b);halos[pb].add(a);cut+=1
    # Halo payloads use global cell IDs and explicit owner; in-process, not MPI.
    records=[dict(part=i,owned_cells=g.tolist(),ghost_cells=sorted(halos[i]),ghost_owners=[int(owner[x]) for x in sorted(halos[i])],owned_volume_m3=float(vol[g].sum())) for i,g in enumerate(groups)]
    require(sum(len(x['owned_cells']) for x in records)==len(t) and max(map(len,groups))-min(map(len,groups))<=1,'Partition balance')
    return clean(dict(partition_count=parts,owner=owner,partitions=records,interface_faces=cut,total_volume_m3=float(vol.sum()),scope='deterministic geometric bisection with explicit face-neighbor halo plan; no MPI'))
def partition_project(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);require(set(d)=={'parts'},'Partition controls');r=partition(c['v'],c['t'],d['parts'])
    metrics=dict(cells=len(c['t']),nodes=len(c['v']),parts=d['parts'],interface_faces=r['interface_faces'],volume_m3=r['total_volume_m3'])
    # Cell ownership is displayed as nodal mean for visualization only; exact IDs retained separately.
    value=np.zeros(len(c['v']));count=np.zeros(len(value));np.add.at(value,c['t'].ravel(),np.repeat(r['owner'],4));np.add.at(count,c['t'].ravel(),1)
    return clean(dict(metrics=metrics,partition=r,field=result(metrics,geometry=geo(c['v'],c['t'],cell_partition=r['owner']),field={'name':'Mean incident partition ID (display)','unit':'ID','nodal_values':value/count}),qualification='not_industry_qualified'))
