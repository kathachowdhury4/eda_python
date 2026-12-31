"""3D layer interface thermal resistance with independent interface temperature DOFs.
Matching planar layers, steady conduction, insulated sides, no volumetric sources.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import numpy as np
from collections import defaultdict
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble,constraints
from .geometry import geo
from .spec import require,clean,result
@_eda_instrument("thermal_contact_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p);v,t,mat,ls=c["v"],c["t"],c["mat"],c["ls"]
    require(not c["is_import"] and len(ls)>=2 and not c["conv"] and not c["flux"] and set(p["temperature_k"])=={"z_min","z_max"} and all(l["heat_w_m3"]==0 for l in ls),"Thermal contact requires source-free stacked rectangular layers and axial temperatures")
    require(set(d)=={"interface_conductance_w_m2k"} and isinstance(d["interface_conductance_w_m2k"],list) and len(d["interface_conductance_w_m2k"])==len(ls)-1,"One interface conductance per layer join")
    h=np.array([number(x) for x in d["interface_conductance_w_m2k"]]);require(np.all(h>0),"Positive interface conductance")
    # Split shared nodes by material, retaining paired matching face triangles.
    ids={};vv=[];tt=[]
    for tet,m in zip(t,mat):
        row=[]
        for i in tet:
            key=(int(i),int(m))
            if key not in ids:ids[key]=len(vv);vv.append(v[i])
            row.append(ids[key])
        tt.append(row)
    vv=np.array(vv);tt=np.array(tt);_,_,vol,g,_=tetra_data(vv,tt)
    k=c["props"]["k_w_mk"];K=assemble(tt,np.einsum("eij,ekj,e->eik",g,g,k*vol),len(vv))
    faces=defaultdict(list)
    for tet,m in zip(t,mat):
        for j in range(4):faces[tuple(sorted(np.delete(tet,j)))].append(int(m))
    contact=[];areas=np.zeros(len(h));joins=[];blocks=[]
    for face,ms in faces.items():
        if len(ms)!=2 or ms[0]==ms[1]:continue
        a,b=sorted(ms);require(b==a+1,"Nonadjacent thermal layers")
        x,y,z=v[list(face)];A=np.linalg.norm(np.cross(y-x,z-x))/2
        u=[ids[(i,a)] for i in face];w=[ids[(i,b)] for i in face];M=h[a]*A/12*(np.ones((3,3))+np.eye(3))
        joins.append(u+w);blocks.append(np.block([[M,-M],[-M,M]]));areas[a]+=A;contact.append((a,u,w,A))
    A=p["width_m"]*p["depth_m"];require(np.allclose(areas,A,rtol=1e-10,atol=1e-20),"Interface area mismatch")
    K+=assemble(np.array(joins),np.array(blocks),len(vv));lo=p["temperature_k"]["z_min"];hi=p["temperature_k"]["z_max"]
    fixed={ix:lo if v[i,2]==0 else hi for (i,m),ix in ids.items() if v[i,2] in (0,v[:,2].max())}
    T,r,err=constraints(K,np.zeros(len(vv)),fixed);require(T.min()>0,"Nonphysical Kelvin")
    q=np.zeros(len(h))
    for a,u,w,area in contact:q[a]+=h[a]*area*float(np.mean(T[w]-T[u]))
    exact=(hi-lo)*A/(sum(l["thickness_m"]/l["k_w_mk"] for l in ls)+sum(1/h))
    hot=sum(r[i] for i in fixed if vv[i,2]>0);cold=sum(r[i] for i in fixed if vv[i,2]==0)
    noise=1e-9*max(abs(exact),1e-9)+1e-10
    require(max(abs(hot+cold),max(abs(q-hot)))<=noise,"Contact heat conservation")
    diff=max(abs(q-exact));grade=None if exact==0 else max(0.,100*(1-diff/abs(exact)))
    require(diff<=noise if grade is None else grade>=95,"Contact independent series-resistance grade")
    metrics=dict(nodes=len(vv),tetrahedra=len(tt),interface_count=len(h),interface_areas_m2=areas,interface_heat_w=q,interface_jump_k=q/(h*areas),hot_reaction_w=hot,cold_reaction_w=cold,free_residual_w=err)
    return clean(dict(metrics=metrics,analytic_references={"series_resistance_heat_w":{"expected":exact,"max_abs_error":diff,"grade":grade}},field=result(metrics,geometry=geo(vv,tt,material_ids=mat),field={"name":"Temperature with interface jumps","unit":"K","nodal_values":T}),qualification="not_industry_qualified"))
