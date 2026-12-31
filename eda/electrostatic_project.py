"""Multi-electrode 3D electrostatic extraction with conforming P1 tetrahedra.
Maxwell capacitance matrix, energy/charge conservation, reciprocity, passivity.
Insulating unspecified exterior; electrostatic only, not RF full-wave.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,json,hashlib
from pathlib import Path
import numpy as np
from scipy.constants import epsilon_0
from scipy.sparse.linalg import factorized
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .geometry import geo
from .spec import require,clean,result
from .viewer import scene,html_viewer

@_eda_instrument("electrostatic_project.solve")
def solve(p: '_EDAAny',permittivity: '_EDAAny',ports: '_EDAAny',voltages: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,mat,vol,ls=(c[k] for k in ("v","t","mat","vol","ls"))
    require(isinstance(permittivity,dict) and set(permittivity)=={l["name"] for l in ls},"Relative permittivity by material")
    eps=np.array([number(permittivity[l["name"]]) for l in ls])[mat]*epsilon_0
    require(np.min(eps)>0,"Positive permittivity")
    require(isinstance(ports,dict) and 2<=len(ports)<=16 and all(isinstance(k,str) and k for k in ports),"Two to sixteen named electrodes")
    names=list(ports);groups=[];used=set()
    for k in names:
        faces=ports[k];require(isinstance(faces,list) and faces and set(faces)<=set(c["face_sets"]),"Valid electrode boundary groups")
        nodes={i for face in faces for f in c["face_sets"][face] for i in f}
        require(not used&nodes,"Electrodes must not share nodes");used|=nodes;groups.append(np.array(sorted(nodes),int))
    require(isinstance(voltages,dict) and set(voltages)==set(names),"Voltage for each electrode")
    U=np.array([number(voltages[k]) for k in names])
    _,_,_,g,_=tetra_data(v,t)
    K=assemble(t,np.einsum("tij,tkj->tik",g,g)*(eps*vol)[:,None,None],len(v))
    fixed=np.array(sorted(used));free=np.setdiff1d(np.arange(len(v)),fixed)
    from scipy.sparse.csgraph import connected_components
    count,labels=connected_components(K,directed=False);require(set(labels[fixed])==set(range(count)),"Every component must touch an electrode")
    B=np.zeros((len(v),len(names)))
    for j,ns in enumerate(groups):B[ns,j]=1
    if len(free):
        solver=factorized(K[free][:,free].tocsc());B[free]=solver(-(K[free][:,fixed]@B[fixed]))
    R=K@B;C=np.vstack([R[ns].sum(axis=0) for ns in groups]);scale=max(float(np.max(np.abs(C))),1e-30)
    require(np.isfinite(C).all() and np.allclose(C,C.T,rtol=1e-7,atol=1e-9*scale),"Reciprocity failure")
    require(np.max(np.abs(C.sum(axis=0)))<=1e-7*scale,"Charge conservation failure")
    require(np.linalg.eigvalsh((C+C.T)/2).min()>=-1e-8*scale,"Passivity failure")
    require(not len(free) or np.max(np.abs(R[free]))<=1e-7*scale,"Interior residual failure")
    V=B@U;grad=np.einsum("tij,ti->tj",g,V[t]);cell_energy=.5*eps*np.sum(grad**2,axis=1);energy=float(vol@cell_energy)
    charges=C@U;expected=float(.5*U@charges)
    require(abs(energy-expected)<=1e-7*max(abs(energy),abs(expected),scale*max(1.,float(U@U)))+1e-30,"Energy balance failure")
    field=result(dict(energy_j=energy,voltage_range_v=float(np.ptp(V))),geometry=geo(v,t,material_ids=mat),field={"name":"Electrostatic potential","unit":"V","nodal_values":V,"cell_electric_field_v_m":-grad,"cell_displacement_c_m2":-eps[:,None]*grad})
    return clean(dict(ports=names,maxwell_capacitance_f=C,charge_c=charges,energy_j=energy,energy_matrix_j=expected,reciprocity_error_f=float(np.max(np.abs(C-C.T))),charge_balance_c=float(abs(charges.sum())),field=field,qualification="not_industry_qualified"))
def export(p: '_EDAAny',permittivity: '_EDAAny',ports: '_EDAAny',voltages: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    s=solve(p,permittivity,ports,voltages);d=Path(dest);d.mkdir(parents=True,exist_ok=False)
    (d/"project.json").write_text(json.dumps(dict(project=p,permittivity=permittivity,ports=ports,voltages=voltages),indent=2))
    (d/"results.json").write_text(json.dumps(s,indent=2,allow_nan=False))
    sc=scene("Electrostatic field","ELECTROSTATIC-3D",s["field"],"Static field extraction; no full-wave signoff");sc["status"]="computed_project_result"
    (d/"viewer.html").write_text(html_viewer([sc]))
    with (d/"capacitance.csv").open("w") as f:
        import csv
        w=csv.writer(f);w.writerow(["port",*s["ports"]]);w.writerows([[name,*row] for name,row in zip(s["ports"],s["maxwell_capacitance_f"])])
    (d/"manifest.json").write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(d.iterdir())},indent=2))
    return s
