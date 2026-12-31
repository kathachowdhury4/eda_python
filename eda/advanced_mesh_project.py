"""Project adapters for qualified anisotropic, adaptive and Q1-brick conduction.
All are bounded steady thermal workflows with explicit analytic reference gates.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from .simulation_project import prepare_project,number
from .mesh_solver import assemble,constraints
from .geometry import geo,mesh
from .tensor_thermal import tensor_thermal
from .enterprise_fem import adaptive_heat
from .spec import require,clean,result

def anisotropic(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,mat,props=c['v'],c['t'],c['mat'],c['props']
    require(set(d)=={'conductivity_tensors_w_mk','affine_boundary','analytic_reference'} and type(d['analytic_reference']) is bool,'Tensor project controls')
    require(not c['conv'] and not c['flux'],'Tensor adapter does not accept isotropic Robin/flux conditions')
    tensors=d['conductivity_tensors_w_mk'];names=[l['name'] for l in c['ls']];require(isinstance(tensors,dict) and set(tensors)==set(names),'Material tensor coverage')
    K=np.array([tensors[name] for name in names],float);require(K.shape==(len(names),3,3) and np.isfinite(K).all(),'Three by three tensors')
    affine=d['affine_boundary'];refs={}
    if affine is None:bc=c['thermal']
    else:
        require(isinstance(affine,dict) and set(affine)=={'origin_k','gradient_k_m'} and not p['temperature_k'],'Affine boundary must be exclusive')
        origin=number(affine['origin_k']);grad=np.array(affine['gradient_k_m'],float);require(grad.shape==(3,) and np.isfinite(grad).all(),'Affine gradient')
        nodes=sorted({int(i) for fs in c['face_sets'].values() for face in fs for i in face});bc=[[i,float(origin+v[i]@grad)] for i in nodes]
    r=tensor_thermal(v,t,K[mat],props['heat_w_m3'],bc)
    if d['analytic_reference']:
        require(affine is not None and len(names)==1 and np.all(props['heat_w_m3']==0),'Homogeneous zero-source affine patch reference')
        exact=origin+v@grad;flux=-(K[0]@grad);actual=np.array(r['field']['nodal_values']);err=float(max(abs(actual-exact)));errflux=float(np.max(np.linalg.norm(np.array(r['field']['cell_heat_flux_w_m2'])-flux,axis=1)))
        span=float(np.ptp(exact));fn=float(np.linalg.norm(flux));grade=None if span==0 else 100*max(0.,1-err/span)
        require((err<1e-8 if grade is None else grade>=95) and errflux<=1e-7*max(fn,1.) ,'Independent affine tensor flux reference')
        refs=dict(grade=grade,temperature_error_k=err,flux_error_w_m2=errflux,expected_flux_w_m2=flux)
    return clean(dict(metrics=r['metrics'],analytic_references=refs,field=r,qualification='not_industry_qualified'))

def adaptive(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);require(set(d)=={'refinement_steps','analytic_reference'} and type(d['analytic_reference']) is bool,'Adaptive controls')
    require(not c['conv'] and not c['flux'],'Adaptive project accepts Dirichlet/insulated boundaries only')
    r=adaptive_heat(c['v'],c['t'],c['props']['k_w_mk'],c['props']['heat_w_m3'],c['thermal'],d['refinement_steps'])
    refs={}
    if d['analytic_reference']:
        require(not c['is_import'] and len(c['ls'])==1 and set(p['temperature_k'])=={'x_min','x_max'} and np.all(c['props']['heat_w_m3']==0),'Homogeneous, zero-source axial patch reference')
        vv=np.asarray(r['geometry']['vertices_m']);lo=p['temperature_k']['x_min'];hi=p['temperature_k']['x_max'];L=c['extent'][0];exact=lo+(hi-lo)*vv[:,0]/L
        err=float(max(abs(np.asarray(r['field']['nodal_values'])-exact)));grade=None if lo==hi else 100*max(0.,1-err/abs(hi-lo));require(err<1e-8 if grade is None else grade>=95,'Adaptive patch reference')
        refs=dict(grade=grade,maximum_error_k=err)
    return clean(dict(metrics=r['metrics'],analytic_references=refs,field=r,qualification='not_industry_qualified'))

SIGNS=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],float)
def shape(xi: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    f=1+SIGNS*xi;N=np.prod(f,axis=1)/8
    D=np.column_stack([SIGNS[:,i]*f[:,(i+1)%3]*f[:,(i+2)%3]/8 for i in range(3)])
    return N,D
def hexa(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);require(not c['is_import'] and not c['conv'] and not c['flux'] and bool(c['thermal']),'Rectangular brick stack with Dirichlet/insulated boundaries')
    require(set(d)=={'analytic_reference'} and type(d['analytic_reference']) is bool,'Brick solver controls')
    v,t,mat,_,h,_=mesh(p['width_m'],p['depth_m'],c['layers'],*p['mesh'])
    require(len(h)*6==len(t) and np.array_equal(v,c['v']),'Structured mesh topology')
    m=mat[::6];k=np.array([l['k_w_mk'] for l in c['ls']])[m];q=np.array([l['heat_w_m3'] for l in c['ls']])[m];verts=v[h]
    local=np.zeros((len(h),8,8));load=np.zeros((len(h),8));volume=np.zeros(len(h));mindet=math.inf
    a=1/math.sqrt(3)
    for i in (-a,a):
      for j in (-a,a):
       for l in (-a,a):
        N,D=shape(np.array([i,j,l]));J=np.einsum('eia,ib->eab',verts,D);det=np.linalg.det(J);require(np.all(det>0),'Brick invalid Jacobian')
        mindet=min(mindet,float(det.min()));G=np.einsum('ib,eba->eia',D,np.linalg.inv(J));local+=np.einsum('eia,eja,e->eij',G,G,k*det);load+=N[None,:]*(q*det)[:,None];volume+=det
    M=assemble(h,local,len(v));F=np.zeros(len(v));np.add.at(F,h.ravel(),load.ravel())
    fixed={i:temp for i,temp in c['thermal']};U,R,err=constraints(M,F,fixed);total=float(q@volume);balance=abs(float(R.sum())+total)
    require(min(U)>0 and balance<=1e-7*max(abs(total),max(abs(R)),1e-12)+1e-10,'Brick temperature/energy gate')
    refs={}
    if d['analytic_reference']:
        require(set(p['temperature_k'])=={'z_min','z_max'} and np.all(q==0),'Layered zero-source series flux reference')
        lo=p['temperature_k']['z_min'];hi=p['temperature_k']['z_max'];Rth=sum(l['thickness_m']/l['k_w_mk'] for l in c['ls']);A=p['width_m']*p['depth_m'];flux=A*(hi-lo)/Rth
        reaction=float(sum(R[i] for i in c['nodes']['z_max'])) if 'nodes' in c else float(sum(R[i] for i in np.flatnonzero(v[:,2]==v[:,2].max())))
        grade=None if flux==0 else 100*max(0.,1-abs(reaction/flux-1));require(abs(reaction)<1e-9 if grade is None else grade>=95,'Independent brick series conduction reference')
        refs=dict(grade=grade,expected_heat_w=flux,computed_heat_w=reaction)
    _,D=shape(np.zeros(3));J=np.einsum('eia,ib->eab',verts,D);grad=np.einsum('eia,ei->ea',np.einsum('ib,eba->eia',D,np.linalg.inv(J)),U[h]);metrics=dict(nodes=len(v),brick_cells=len(h),minimum_jacobian=mindet,volume_m3=float(volume.sum()),maximum_temperature_k=float(max(U)),heat_generation_w=total,energy_balance_error_w=balance,free_residual_w=err)
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t,hexahedra=h,material_ids=mat),field={'name':'Q1 brick temperature','unit':'K','nodal_values':U,'brick_center_heat_flux_w_m2':-k[:,None]*grad}),qualification='not_industry_qualified'))
