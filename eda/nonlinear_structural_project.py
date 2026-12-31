"""Bounded finite-strain compressible neo-Hookean tetrahedral solid analysis.
Total Lagrangian, consistent material/geometric tangent, dead reference traction,
incremental load control and damped Newton. No contact, plasticity or dynamics.
"""
from dataclasses import dataclass as _phase_dataclass
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,hashlib,json,math
from pathlib import Path
from xml.etree.ElementTree import Element,SubElement,ElementTree
import numpy as np
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .geometry import geo
from .spec import require,result,clean,ValidationError
from .viewer import scene,html_viewer

def constitutive(F: '_EDAAny',mu: '_EDAAny',lam: '_EDAAny',tangent: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    J=np.linalg.det(F)
    require(np.isfinite(J).all() and np.min(J)>1e-6,"Inverted or collapsed deformed element")
    H=np.linalg.inv(F).transpose(0,2,1);lnJ=np.log(J);q=lam*lnJ-mu
    W=mu/2*(np.sum(F*F,axis=(1,2))-3)-mu*lnJ+lam/2*lnJ**2
    P=mu[:,None,None]*F+q[:,None,None]*H
    if tangent:
        I=np.eye(3);A=mu[:,None,None,None,None]*np.einsum("ik,JL->iJkL",I,I)[None,:,:,:,:]
        A=A+lam[:,None,None,None,None]*np.einsum("eiJ,ekL->eiJkL",H,H)-q[:,None,None,None,None]*np.einsum("eiL,ekJ->eiJkL",H,H)
    else:A=None
    return J,W,P,A

@_eda_instrument("nonlinear_structural_project.solve_nonlinear")
def solve_nonlinear(p: '_EDAAny',controls: '_EDAAny',temperature_k: '_EDAAny'=None) -> '_EDAAny':
    require(p.get("analytic_reference") is False,"Set steady analytic_reference false; this is structural-only")
    require(isinstance(controls,dict) and set(controls)=={"load_steps","max_iterations","relative_force_tolerance","prescribed_displacement_m","analytic_uniaxial_reference"},"Nonlinear structural controls")
    nsteps=controls["load_steps"];maxit=controls["max_iterations"];tol=number(controls["relative_force_tolerance"])
    require(type(nsteps)is int and 1<=nsteps<=40 and type(maxit)is int and 2<=maxit<=60 and 1e-10<=tol<=1e-5,"Newton/load budget")
    C=prepare_project(p,True);v,t,mat,vol,props=(C[k] for k in ("v","t","mat","vol","props"));n=len(v)
    require(len(t)<=6000 and len(t)*nsteps*maxit<=4_000_000,"Nonlinear structural work budget")
    _,_,_,g,_=tetra_data(v,t);nu=props["poisson"];E=props["young_pa"];require(np.all((nu>=0)&(nu<.495)),"Nonlinear compressible material Poisson ratio must be 0 to 0.495 exclusive")
    mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
    thermal=temperature_k is not None
    if thermal:
        temperature_k=np.asarray(temperature_k,dtype=float)
        require(temperature_k.shape==(n,) and np.isfinite(temperature_k).all() and np.min(temperature_k)>0,"Finite positive nodal temperature field required")
        require(not controls["analytic_uniaxial_reference"],"Mechanical-only reference cannot be used for thermally coupled states")
        delta=props["alpha_per_k"]*(temperature_k[t].mean(axis=1)-C["tref"])
        require(np.all(1+delta>0),"Nonpositive thermal stretch")
    else:delta=np.zeros(len(t))
    thermal_stretch=np.ones(len(t))
    dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(len(t),12)
    adjacent=assemble(t,np.ones((len(t),4,4)),n);require(connected_components(adjacent,directed=False,return_labels=False)==1,"Connected solid required")
    fixed={3*i+j:0. for i in C["fixed_nodes"] for j in range(3)}
    bc=controls["prescribed_displacement_m"];require(isinstance(bc,dict) and set(bc)<=set(C["face_sets"]),"Unknown displacement face")
    require(not set(bc)&set(p["traction_pa"]),"Overlapping traction and displacement face")
    for name,val in bc.items():
        require(isinstance(val,list) and len(val)==3,"Prescribed three-axis vector (null = free)")
        nodes={i for f in C["face_sets"][name] for i in f}
        for a,x in enumerate(val):
            if x is None:continue
            x=number(x)
            for i in nodes:
                k=3*i+a;require(k not in fixed or fixed[k]==x,"Conflicting prescribed displacement");fixed[k]=x
    ix=np.array(sorted(fixed),int);free=np.setdiff1d(np.arange(3*n),ix);target=np.array([fixed[i] for i in ix])
    R=np.zeros((3*n,6));center=v.mean(axis=0);L=np.ptp(v,axis=0).max()
    for i,(x,y,z) in enumerate((v-center)/L):
        R[3*i:3*i+3,:3]=np.eye(3);R[3*i:3*i+3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]]
    require(np.linalg.matrix_rank(R[ix])==6,"Rigid body constraints inadequate")
    ext=np.zeros((n,3))
    for row in C["traction"]:
        f=row["face"];a,b,c=v[f];area=np.linalg.norm(np.cross(b-a,c-a))/2
        for i in f:ext[i]+=area*np.array(row["traction"])/3
    ext=ext.ravel()
    return _solve_load_steps_and_report(p, C, _SolidGeometry(v, t, mat, vol, n, g, dofs), _SolidMaterialState(mu, lam, thermal, thermal_stretch, delta), _SolidLoadControl(controls, ix, free, target, ext, bc, nsteps, maxit, tol))

def write_vtu(path: '_EDAAny',s: '_EDAAny',which: '_EDAAny') -> None:
    geo=s[which]["geometry"];u=s[which]["field"]["displacements_m"];v=geo["vertices_m"];t=geo["tetrahedra"]
    e=Element("VTKFile",type="UnstructuredGrid",version="0.1",byte_order="LittleEndian")
    piece=SubElement(SubElement(e,"UnstructuredGrid"),"Piece",NumberOfPoints=str(len(v)),NumberOfCells=str(len(t)))
    def data(parent: '_EDAAny',name: '_EDAAny',values: '_EDAAny',typ: 'str'="Float64",components: 'int'=1) -> None:
        a=SubElement(parent,"DataArray",type=typ,Name=name,NumberOfComponents=str(components),format="ascii");a.text=" ".join(map(str,np.asarray(values).ravel()))
    data(SubElement(piece,"Points"),"coordinates_m",v,components=3)
    cells=SubElement(piece,"Cells");data(cells,"connectivity",t,"Int32");data(cells,"offsets",4*np.arange(1,len(t)+1),"Int32");data(cells,"types",np.full(len(t),10),"UInt8")
    data(SubElement(piece,"PointData"),"displacement_m",u,components=3)
    cell=SubElement(piece,"CellData");data(cell,"material_id",s["material_ids"],"Int32");data(cell,"deformation_jacobian",s["cell_jacobian"]);data(cell,"cauchy_stress_pa",s["cell_cauchy_stress_pa"],components=9);data(cell,"von_mises_pa",s["cell_von_mises_pa"])
    ElementTree(e).write(path,encoding="utf-8",xml_declaration=True)

@_eda_instrument("nonlinear_structural_project.write_project")
def write_project(p: '_EDAAny',controls: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    s=solve_nonlinear(p,controls);dest=Path(dest);dest.mkdir(parents=True,exist_ok=False)
    def dump(n: '_EDAAny',o: '_EDAAny') -> None:(dest/n).write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    dump("project.json",p);dump("controls.json",controls);dump("results.json",s)
    scenes=[]
    for k in ("undeformed","deformed"):
        write_vtu(dest/(k+".vtu"),s,k);sc=scene(k.capitalize(),"NONLINEAR-STRUCTURAL",s[k],"Finite-strain neo-Hookean; not industry-qualified");sc["status"]="computed_project_result";scenes.append(sc)
    (dest/"viewer.html").write_text(html_viewer(scenes));dump("manifest.json",{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dest.iterdir())});return s


@_phase_dataclass(frozen=True)
class _SolidGeometry:
    """Explicit data contract for a numerical execution phase."""
    v: np.ndarray
    t: np.ndarray
    mat: np.ndarray
    vol: np.ndarray
    n: int
    g: np.ndarray
    dofs: np.ndarray


@_phase_dataclass(frozen=True)
class _SolidMaterialState:
    """Explicit data contract for a numerical execution phase."""
    mu: np.ndarray
    lam: np.ndarray
    thermal: bool
    thermal_stretch: np.ndarray
    delta: np.ndarray


@_phase_dataclass(frozen=True)
class _SolidLoadControl:
    """Explicit data contract for a numerical execution phase."""
    controls: dict[str, _EDAAny]
    ix: np.ndarray
    free: np.ndarray
    target: np.ndarray
    ext: np.ndarray
    bc: dict[str, _EDAAny]
    nsteps: int
    maxit: int
    tol: float


def _solve_load_steps_and_report(p: dict[str, _EDAAny], C: dict[str, _EDAAny], geometry: _SolidGeometry, material: _SolidMaterialState, load: _SolidLoadControl) -> dict[str, _EDAAny]:
    v, t, mat, vol, n, g, dofs = geometry.v, geometry.t, geometry.mat, geometry.vol, geometry.n, geometry.g, geometry.dofs
    mu, lam, thermal, thermal_stretch, delta = material.mu, material.lam, material.thermal, material.thermal_stretch, material.delta
    controls, ix, free, target, ext, bc, nsteps, maxit, tol = load.controls, load.ix, load.free, load.target, load.ext, load.bc, load.nsteps, load.maxit, load.tol
    def state(u: '_EDAAny',force: '_EDAAny',tangent: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        F=np.eye(3)[None,:,:]+np.einsum("eai,eaJ->eiJ",u.reshape(n,3)[t],g)
        J=np.linalg.det(F);require(np.all(J>1e-6),"Inverted total deformation")
        _,W,P,A=constitutive(F/thermal_stretch[:,None,None],mu,lam,tangent)
        P=P/thermal_stretch[:,None,None]
        if tangent:A=A/thermal_stretch[:,None,None,None,None]**2
        internal=np.zeros(3*n);local=np.einsum("eiJ,eaJ,e->eai",P,g,vol)
        np.add.at(internal,dofs.ravel(),local.ravel())
        K=None
        if tangent:
            kl=np.einsum("eiJkL,eaJ,ebL,e->eaibk",A,g,g,vol,optimize=True).reshape(-1,12,12)
            K=assemble(dofs,kl,3*n)
        return F,J,W,P,internal-force,K,float(vol@W-force@u)
    u=np.zeros(3*n);history=[]
    for step in range(1,nsteps+1):
        fraction=step/nsteps;force=ext*fraction;u[ix]=target*fraction
        thermal_stretch=1+fraction*delta
        for iteration in range(1,maxit+1):
            F,J,W,P,r,K,energy=state(u,force,True)
            err=float(np.max(np.abs(r[free]))) if len(free) else 0.
            scale=max(float(np.max(np.abs(force))),float(np.max(np.abs(r+force))),1e-8)
            if err<=tol*scale+1e-10:break
            increment=spsolve(K[free][:,free],-r[free]);require(np.isfinite(increment).all(),"Singular tangent")
            descent=float(r[free]@increment);accepted=False
            for nback in range(16):
                alpha=.5**nback;trial=u.copy();trial[free]+=alpha*increment
                try:Ft,Jt,Wt,Pt,rt,_,et=state(trial,force)
                except ValidationError:continue
                trial_error=float(np.max(np.abs(rt[free])))
                if (descent<0 and et<=energy+1e-4*alpha*descent) or trial_error<err*(1-1e-4*alpha):
                    u=trial;accepted=True;break
            require(accepted,"Newton line search failed")
        else:raise ValidationError(f"Nonlinear load step {step} failed to converge")
        reaction=np.bincount(ix%3,weights=r[ix],minlength=3);force_sum=force.reshape(n,3).sum(axis=0)
        imbalance=float(np.linalg.norm(reaction+force_sum))
        require(imbalance<=max(1e-9,1e-6*float(np.sum(np.abs(force))),1e-9*float(np.sum(np.abs(r)))),"Global force equilibrium failure")
        history.append(dict(load_fraction=fraction,iterations=iteration,free_residual_n=err,min_jacobian=float(J.min()),strain_energy_j=float(vol@W),force_imbalance_n=imbalance,max_displacement_m=float(np.linalg.norm(u.reshape(n,3),axis=1).max())))
    uv=u.reshape(n,3);sigma=np.einsum("eiJ,ekJ->eik",P,F)/J[:,None,None]
    dev=sigma-np.trace(sigma,axis1=1,axis2=2)[:,None,None]*np.eye(3)[None,:,:]/3
    vm=np.sqrt(1.5*np.sum(dev**2,axis=(1,2)))
    require(np.isfinite(sigma).all(),"Nonfinite Cauchy stress")
    g0=geo(v,t,material_ids=mat);g1=geo(v+uv,t,material_ids=mat)
    metrics=dict(nodes=n,tetrahedra=len(t),undeformed_volume_m3=float(vol.sum()),deformed_volume_m3=float(vol@J),max_displacement_m=float(np.linalg.norm(uv,axis=1).max()),max_von_mises_pa=float(vm.max()),minimum_deformation_jacobian=float(J.min()),strain_energy_j=float(vol@W),free_residual_n=err,force_imbalance_n=imbalance,reaction_n=reaction)
    fields={"name":"Displacement magnitude","unit":"m","nodal_values":np.linalg.norm(uv,axis=1),"displacements_m":uv}
    refs={}
    require(type(controls["analytic_uniaxial_reference"]) is bool,"Boolean reference")
    if controls["analytic_uniaxial_reference"]:
        require(not C["is_import"] and len(C["ls"])==1 and C["ls"][0]["poisson"]==0 and p["clamp_faces"]==["z_min"] and not bc and set(p["traction_pa"])=={"z_max"} and p["traction_pa"]["z_max"][:2]==[0.,0.],"Analytic reference outside supported uniaxial domain")
        pressure=p["traction_pa"]["z_max"][2];mu0=float(mu[0]);q=pressure/mu0
        stretch=(q+math.sqrt(q*q+4))/2;H=p["layers"][0]["thickness_m"]
        expected_u=np.zeros_like(v);expected_u[:,2]=(stretch-1)*v[:,2]
        expected_sigma=abs(pressure);expected_vol=p["width_m"]*p["depth_m"]*H*stretch
        expected_energy=p["width_m"]*p["depth_m"]*H*(mu0/2*(stretch**2-1)-mu0*math.log(stretch))
        def check(name: '_EDAAny',actual: '_EDAAny',expected: '_EDAAny',scale: '_EDAAny',zero_tol: '_EDAAny') -> None:
            diff=float(np.max(np.abs(np.asarray(actual)-expected)))
            if scale==0:require(diff<=zero_tol,f"Zero reference {name} failed");refs[name]={"zero_gate_pass":True,"max_absolute_error":diff}
            else:
                grade=max(0.,100*(1-diff/scale));require(grade>=95,f"95-grade reference failed: {name}");refs[name]={"grade":grade,"max_absolute_error":diff,"reference_scale":scale}
        check("displacement",uv,expected_u,abs(stretch-1)*H,1e-10)
        check("cauchy_von_mises",vm,expected_sigma,expected_sigma,1e-5)
        check("deformed_volume",metrics["deformed_volume_m3"],expected_vol,expected_vol,1e-15)
        check("strain_energy",metrics["strain_energy_j"],expected_energy,abs(expected_energy),1e-10)
    return clean(dict(metrics=metrics,history=history,analytic_references=refs,qualification="not_industry_qualified",undeformed=result(metrics,geometry=g0,field=fields),deformed=result(metrics,geometry=g1,field=fields),material_ids=mat,cell_jacobian=J,cell_cauchy_stress_pa=sigma,cell_von_mises_pa=vm,cell_thermal_stretch=thermal_stretch,thermal_coupling="prescribed_nodal_temperature" if thermal else "none"))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("project",type=Path);ap.add_argument("controls",type=Path);ap.add_argument("destination",type=Path);a=ap.parse_args()
    s=write_project(json.loads(a.project.read_text()),json.loads(a.controls.read_text()),a.destination);print(json.dumps({"metrics":s["metrics"],"analytic_references":s["analytic_references"],"history":s["history"]},indent=2))
