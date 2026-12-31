"""Typed integration boundaries for the user's CFD and Bio solver sources.
CFD cell-centre data are NOT relabelled as original FEM nodes: the display mesh
is a separate interpolation mesh whose vertices are actual cell centres.
"""
from typing import Any as _EDAAny
from itertools import permutations
import math
import logging
import numpy as np
from .geometry import geo
from .spec import require, result, positive
from .errors import NumericalError, ValidationError
from .reuse_cfd.flow3d import FlowCase, Flow3DError, shapes, simulate
from .reuse_bio.cfd_builtin.mesh import box3d
from .reuse_bio.cfd_builtin.bcs_materials import Neumann
from .reuse_bio.cfd_builtin.fvm import solve_scalar
from .solver_depth import DepthBudget, refine_until_verified

LOG = logging.getLogger(__name__)

def centre_mesh(axes: '_EDAAny', wet: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    """Triangulate wet blocks of actual sample locations, never dry CFD cells."""
    shape = tuple(len(a) for a in axes)
    require(wet.shape == shape and all(n >= 2 for n in shape), "Insufficient fluid sample grid")
    points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    labels = np.arange(len(points)).reshape(shape)
    tet = []
    for i, j, k in np.argwhere(wet[:-1,:-1,:-1] & wet[1:,:-1,:-1] & wet[:-1,1:,:-1] & wet[1:,1:,:-1] & wet[:-1,:-1,1:] & wet[1:,:-1,1:] & wet[:-1,1:,1:] & wet[1:,1:,1:]):
        for perm in permutations(range(3)):
            p = [i,j,k]; ids = [labels[tuple(p)]]
            for a in perm:
                p[a] += 1; ids.append(labels[tuple(p)])
            if np.linalg.det(points[ids[1:]]-points[ids[0]]) < 0:
                ids[2],ids[3] = ids[3],ids[2]
            tet.append(ids)
    require(bool(tet) and len(tet)<=200000, "CFD display tetrahedra budget")
    t = np.asarray(tet, int)
    keep, inverse = np.unique(t, return_inverse=True)
    return points[keep], inverse.reshape(-1,4), keep

def microchannel(cells: 'int'=1000, duration: 'float'=.12, speed: 'float'=.01, heat: 'bool'=True, scheme: 'str'="second", walls: 'str'="cut", turbulence: 'str'="none", shape: 'str'="duct") -> 'dict[str, _EDAAny]':
    """Original CFD solver: finite volumes, cut walls, pressure correction,
    multigrid, optional turbulence and thermal transport. Bounded SI example."""
    require(type(cells) is int and 1000 <= cells <= 12000, "CFD cell budget")
    positive(duration=duration, speed=speed)
    require(duration <= 2 and speed <= .5 and type(heat) is bool, "CFD time/velocity budget")
    require(shape in ("duct","pipe","venturi"), "Unknown cooling geometry")
    require(scheme in ("first","second") and walls in ("stepped","cut") and turbulence in ("none","mixing","one_equation"), "Unknown CFD formulation")
    part = (shapes.duct(length=.006,width=.002,height=.002) if shape=="duct" else
            shapes.pipe(diameter=.002,length=.006) if shape=="pipe" else
            shapes.venturi(diameter=.002,throat=.001,length=.006))
    faces = {"inlet":{"type":"inlet","speed":speed,"temperature":20.},"outlet":{"type":"outlet"}}
    if heat:
        for name in part.names:
            if name not in faces:
                faces[name]={"type":"wall","temperature":35.}
    try:
        case=FlowCase.from_dict(dict(fluid="water",faces=faces,cells=cells,heat=heat,steady=False,end_time=duration,frames=6,max_steps=2000,tolerance=.005))
        r=simulate(part,case,dict(walls=walls,scheme=scheme,turbulence=turbulence))
    except Flow3DError as exc:
        LOG.exception("CFD backend failure")
        raise NumericalError("CFD numerical solver rejected the configuration") from exc
    require(abs(r.report["time"]-duration)<max(1e-9,duration*1e-6),"CFD did not complete requested time")
    require(r.report["volume_balance"]<.01,"CFD continuity check failed")
    axes=[r.grid.centres(a) for a in range(3)]
    wet=(r.grid.centre_phi()>0)&(r.grid.zone[1::2,1::2,1::2]==0)&np.isfinite(r.pressure)
    v,t,keep=centre_mesh(axes,wet)
    def vector(a: '_EDAAny') -> '_EDAAny':return np.moveaxis(a,0,-1).reshape(-1,3)[keep].astype(float)
    def scalar(a: '_EDAAny') -> '_EDAAny':return np.asarray(a).reshape(-1)[keep].astype(float)
    velocity=vector(r.speed)
    f={"name":"Velocity magnitude","unit":"m/s","nodal_values":np.linalg.norm(velocity,axis=1),
       "velocity":velocity,"pressure":scalar(r.pressure),"pressure_unit":"Pa","velocity_unit":"m/s",
       "sampling":"original finite-volume cell centres; display tetrahedra interpolate between centres"}
    if heat:f["temperature_c"]=scalar(r.temperature)
    frames=[]
    for ts,u,p,temp in r.frames:
        frames.append({"time_s":ts,"values":np.linalg.norm(vector(u),axis=1)})
    # A transient heat balance without accumulation is not a valid energy gate.
    metrics={k:r.report[k] for k in ("volume_balance","top_speed","steps","time","cells","pressure_drop") if k in r.report}
    metrics.update(dict(complete_time=True,display_centres=len(v),display_tetrahedra=len(t)))
    LOG.info("CFD microchannel completed cells=%s continuity=%g",r.report["cells"],r.report["volume_balance"])
    return result(metrics,geometry=geo(v,t),field=f,frames=frames,backend="CFD 2.1 Flow3D",
                  scope="CFD source reused. Finite-volume cell-centre display. Transient continuity checked; no independent full thermal-energy or foundry qualification.")

def dopant_diffusion(n: 'int'=8, steps: 'int'=16, diffusivity: 'float'=1e-13, decay: 'float'=.1, duration: 'float'=1.0) -> 'dict[str, _EDAAny]':
    """Bio finite-volume spatial reaction/diffusion adapted to semiconductor
    transport. Exact first-order reaction, implicit diffusion, closed box.
    Manufactured eigenmode c=exp(-kt)*(1+0.5*cos(pi*x/L)*exp(-D*pi²*t/L²)).
    Concentration normalized to a reference concentration.
    """
    require(type(n) is int and 4<=n<=32 and type(steps) is int and 2<=steps<=160,"Bio FVM grid/time budget")
    positive(diffusivity=diffusivity,decay=decay,duration=duration)
    require(duration<=60,"Diffusion time budget")
    L=1e-6; ny=max(2,n//2); nz=ny
    m=box3d((L,L,L),(n,ny,nz)); pts=m.centroids(); volumes=m.volumes()
    c=1+.5*np.cos(np.pi*pts[:,0]/L)
    bcs={k:Neumann(0.) for k in m.boundary_tags}
    dt=duration/steps; frames=[c.copy()]; mass0=float(volumes@c)
    for i in range(steps):
        c=solve_scalar(m,diffusivity,bcs,dt=dt,phi_old=c*np.exp(-decay*dt))
        require(np.isfinite(c).all() and np.min(c)>=0,"Reaction-diffusion positivity failure")
        if (i+1)%max(1,steps//8)==0 or i+1==steps:frames.append(c.copy())
    exact=np.exp(-decay*duration)*(1+.5*np.cos(np.pi*pts[:,0]/L)*np.exp(-diffusivity*(np.pi/L)**2*duration))
    error=float(np.max(np.abs(c-exact))); masserror=abs(float(volumes@c)-mass0*np.exp(-decay*duration))/mass0
    require(masserror<1e-7,"Bio FVM closed-domain mass balance")
    axes=[np.unique(pts[:,a]) for a in range(3)]
    # Centroids may have roundoff variation; structured cell ordering known.
    axes=[(np.arange(q)+.5)*L/q for q in (n,ny,nz)]
    v,t,keep=centre_mesh(axes,np.ones((n,ny,nz),bool))
    indices=np.ravel_multi_index(tuple(np.minimum(np.array([n,ny,nz])[a]-1,np.floor(pts[:,a]/L*np.array([n,ny,nz])[a]).astype(int)) for a in range(3)),(n,ny,nz))
    require(len(set(indices))==len(pts),"Bio mesh ordering mismatch")
    order=np.argsort(indices)
    times=[0.]+[(i+1)*dt for i in range(steps) if (i+1)%max(1,steps//8)==0 or i+1==steps]
    return result(dict(cells=len(c),max_absolute_error=error,relative_mass_error=masserror,steps=steps),
        geometry=geo(v,t),field={"name":"Normalized dopant concentration","unit":"c/c_ref","nodal_values":c[order][keep],"sampling":"finite-volume cell centres"},
        frames=[{"time_s":ts,"values":a[order][keep]} for ts,a in zip(times,frames)],
        scope="Bio finite-volume diffusion reused; analytic closed-domain reaction-diffusion reference, not process-calibrated.",
        backend="Bio spatial finite volumes")

def diffusion_depth(tolerance: 'float'=.004, levels: 'tuple[_EDAAny, ...]'=(4,8,16)) -> '_EDAAny':
    return refine_until_verified(lambda n:dopant_diffusion(n=n,steps=max(8,2*n)),lambda out:out["metrics"]["max_absolute_error"],DepthBudget(levels,tolerance,120.))

def bio_cad_scene() -> 'dict[str, _EDAAny]':
    """Reuse exact Bio mass-property kernel for a dimensioned semiconductor die."""
    from .reuse_bio.engineering_geometry.cad import box_mesh,mass_properties
    part=box_mesh((0.,0.,0.),(.012,.008,.0007))
    props=mass_properties(part,density=2330.)
    verts,indices=np.unique(part.triangles.reshape(-1,3),axis=0,return_inverse=True)
    return result(props,geometry={"vertices_m":verts,"surface_triangles":indices.reshape(-1,3)},scope="Bio CAD mass properties reused on a silicon die; no PDE field.")

def pipe_formulation_comparison(levels: 'tuple[_EDAAny, ...]'=(1000,3000,6000)) -> 'dict[str, _EDAAny]':
    """Independent analytic pressure-drop comparison for a steady developed pipe.
    Both methods use the same second-order transport; only wall treatment changes.
    Local evidence does not authorize upgrades for unrelated turbulent/thermal cases.
    """
    require(1<=len(levels)<=6 and all(type(n) is int and 1000<=n<=12000 for n in levels),"Pipe test budget")
    diameter=.002;length=.012;speed=.01;mu=.001002
    exact=32*mu*speed*length/diameter**2
    part=shapes.pipe(diameter,length);rows=[]
    for cells in levels:
        case=FlowCase.from_dict(dict(fluid="water",faces={"inlet":{"type":"inlet","speed":speed,"profile":"developed"},"outlet":{"type":"outlet"}},cells=cells,steady=True,max_steps=650,tolerance=.002))
        row={"requested_cells":cells,"reference_pressure_drop_pa":exact}
        for walls in ("stepped","cut"):
            r=simulate(part,case,dict(walls=walls,scheme="second",turbulence="none"))
            d=r.report
            valid=d["converged"] and d["volume_balance"]<.01
            error=abs(d["pressure_drop"]/exact-1)
            row[walls]=dict(pressure_drop_pa=d["pressure_drop"],relative_error=error,volume_balance=d["volume_balance"],cells=d["cells"],steps=d["steps"],valid=valid)
        row["upgrade_accepted"]=bool(row["cut"]["valid"] and row["stepped"]["valid"] and row["cut"]["relative_error"]<=.03 and row["cut"]["relative_error"]<=.8*row["stepped"]["relative_error"])
        rows.append(row)
    return result(dict(case_count=len(rows)*2,accepted_pairs=sum(r["upgrade_accepted"] for r in rows)),comparisons=rows,
        scope="Steady laminar developed circular pipe analytic pressure drop; this local method comparison is not generic turbulent or heat qualification. Mesh errors need not decrease monotonically.")

def adaptive_diffusion_depth(tolerance: 'float'=.004,min_grade: 'float'=95.,max_resolution: 'int'=32,max_unknowns: 'int'=100000,max_seconds: 'float'=120.,growth: 'float'=1.5,max_stages: 'int'=95) -> '_EDAAny':
    """Adaptive real Bio FVM diffusion with analytic relative-scale error,
    positivity (backend) and independent normalized mass conservation.
    """
    from .solver_depth import AdaptiveDepthBudget,adaptive_refine
    require(4<=max_resolution<=32,"Current Bio FVM backend resolution budget")
    budget=AdaptiveDepthBudget(4,max_resolution,max_unknowns,tolerance,min_grade,max_seconds,growth,max_stages)
    return adaptive_refine(lambda n:dopant_diffusion(n=n,steps=max(8,2*n)),
        lambda out:out["metrics"]["max_absolute_error"],
        lambda n:n*max(2,n//2)**2,budget,
        lambda out:bool(out["metrics"]["relative_mass_error"]<1e-7))

def adaptive_pipe_depth(tolerance: 'float'=.03,min_grade: 'float'=95.,max_cells: 'int'=12000,max_seconds: 'float'=120.,growth: 'float'=1.5,max_stages: 'int'=95) -> '_EDAAny':
    """Reuse CFD cut-wall, second-order, multigrid incompressible flow
    on the analytic developed-pipe pressure-drop benchmark.
    """
    from .solver_depth import AdaptiveDepthBudget,adaptive_refine
    require(1000<=max_cells<=12000,"Current CFD backend cell budget")
    diameter=.002;length=.012;speed=.01;mu=.001002
    exact=32*mu*speed*length/diameter**2
    part=shapes.pipe(diameter,length)
    def execute(cells: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        case=FlowCase.from_dict(dict(fluid="water",faces={"inlet":{"type":"inlet","speed":speed,"profile":"developed"},"outlet":{"type":"outlet"}},cells=cells,steady=True,max_steps=650,tolerance=.002))
        try:r=simulate(part,case,dict(walls="cut",scheme="second",turbulence="none"))
        except Flow3DError as exc:raise NumericalError("CFD adaptive solver rejected the candidate") from exc
        d=r.report
        return dict(pressure_drop_pa=d["pressure_drop"],reference_pressure_drop_pa=exact,volume_balance=d["volume_balance"],
            converged=bool(d["converged"]),actual_cells=d["cells"],steps=d["steps"],backend="CFD 2.1 Flow3D")
    budget=AdaptiveDepthBudget(1000,max_cells,max_cells,tolerance,min_grade,max_seconds,growth,max_stages)
    return adaptive_refine(execute,lambda out:abs(out["pressure_drop_pa"]/exact-1.),lambda n:n,budget,
        lambda out:bool(out["converged"] and out["volume_balance"]<.01))

def adaptive_slab_depth(tolerance: '_EDAAny'=(1/95**2+1/96**2)/2, min_grade: 'float'=95.,
                        max_resolution: 'int'=256, max_seconds: 'float'=120., growth: 'float'=1.,
                        max_stages: 'int'=95) -> '_EDAAny':
    """Real 95-stage manufactured slab benchmark using the reused Bio
    cell-centred FVM on hexahedral 3D meshes, with 1D variation.

    Solve -d²u/dx²=2 on unit slab, u(0)=u(1)=0, zero transverse
    Neumann flux. Independent analytical u=x(1-x), exact source
    integral=2. Normalize maximum error by analytical peak 1/4.
    The default tolerance lies between the independently derived n=95
    and n=96 mesh errors (h²); the controller should accept at stage
    95 for growth=1, not by forcing a fixed iteration count.
    """
    from .solver_depth import AdaptiveDepthBudget,adaptive_refine
    from .reuse_bio.cfd_builtin.bcs_materials import Dirichlet
    require(type(max_resolution) is int and 2<=max_resolution<=4096,
            "Manufactured slab resolution budget")
    def execute(n: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        mesh=box3d((1.,1.,1.),(n,1,1))
        x=mesh.centroids()[:,0]
        bcs={tag:Dirichlet(0.) if tag in ("xmin","xmax") else Neumann(0.)
             for tag in mesh.boundary_tags}
        u=solve_scalar(mesh,1.,bcs,source=2.,n_correctors=0)
        exact=x*(1-x)
        # Outward Dirichlet-boundary diffusive fluxes by boundary
        # area/distance, compared to independently integrated source.
        face=mesh.topology()
        terminal=np.concatenate([mesh.boundary_tags["xmin"],
                                 mesh.boundary_tags["xmax"]])
        owners=face["owner"][terminal]
        delta=np.abs(np.einsum("ij,ij->i",
               face["centre"][terminal]-mesh.centroids()[owners],
               face["normal"][terminal]))
        flux=float(np.sum(face["area"][terminal]*u[owners]/delta))
        integral=float(2.*mesh.volumes().sum())
        require(np.isfinite(u).all(), "Nonfinite slab solution")
        error=float(np.max(np.abs(u-exact))/.25)
        diagnostic=dict(cells=n,reference_error=error,
            integrated_source=integral,net_outward_flux=flux,
            relative_conservation_error=abs(flux-integral)/integral,
            minimum=float(u.min()),maximum=float(u.max()),
            independent_reference="u(x)=x(1-x); analytic peak 0.25",
            backend="Bio spatial FVM, hexahedral mesh",
            scope="Manufactured slab with 1D variation; not a full 3D chip qualification")
        return diagnostic
    budget=AdaptiveDepthBudget(2,max_resolution,max_resolution,tolerance,
                               min_grade,max_seconds,growth,max_stages)
    return adaptive_refine(execute,lambda o:o["reference_error"],lambda n:n,
        budget,lambda o:bool(o["relative_conservation_error"]<1e-8 and
                             o["minimum"]>=0 and abs(o["integrated_source"]-2.)<1e-10))
