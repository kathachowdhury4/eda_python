"""3D current-free linear magnetostatics with prescribed magnetic scalar potential.
Magnetic-circuit equivalent permeance/inductance; applied MMF at two disjoint ports.
No coil-current density, leakage into omitted exterior, hysteresis or saturation.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.constants import mu_0
from .simulation_project import prepare_project,number
from .mesh_solver import scalar_fem
from .spec import require,clean,result
from .geometry import geo
@_eda_instrument("magnetostatic_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,mat,ls=c["v"],c["t"],c["mat"],c["ls"]
    require(set(d)=={"relative_permeability","low_face","high_face","current_a","turns","analytic_series_reference"} and type(d["analytic_series_reference"]) is bool,"Magnetic scalar project controls")
    require(isinstance(d["relative_permeability"],dict) and set(d["relative_permeability"])=={l["name"] for l in ls},"Relative permeability by material")
    mur=np.array([number(d["relative_permeability"][l["name"]]) for l in ls]);require(np.min(mur)>0,"Positive relative permeability")
    mu=mu_0*mur[mat];lo=d["low_face"];hi=d["high_face"];require(lo!=hi and lo in c["face_sets"] and hi in c["face_sets"],"Distinct MMF faces")
    ports=[sorted({i for f in c["face_sets"][name] for i in f}) for name in (lo,hi)]
    require(not set(ports[0])&set(ports[1]) and min(map(len,ports))>0,"Nonoverlapping magnetic ports")
    turn=d["turns"];I=number(d["current_a"]);require(type(turn) is int and 1<=turn<=100000,"Positive integer winding turns")
    # Unit MMF even for zero operating current: material/geometry permeance is well-defined.
    _,_,vol,U,r,res,grad,_=scalar_fem(v,t,mu,0.,[[i,float(j)] for j,ns in enumerate(ports) for i in ns])
    permeance=float(sum(r[ports[1]]));balance=float(abs(r.sum()));unit_energy=.5*float(vol@(mu*np.sum(grad**2,axis=1)))
    require(permeance>0 and abs(permeance-2*unit_energy)<=1e-7*permeance and balance<=1e-7*permeance,"Magnetic energy/flux balance")
    mmf=turn*I;flux=permeance*mmf;L=turn**2*permeance;energy=unit_energy*mmf**2
    refs={}
    if d["analytic_series_reference"]:
        require(not c["is_import"] and lo=="z_min" and hi=="z_max","Series slab benchmark only")
        A=p["width_m"]*p["depth_m"];exact=A/sum(l["thickness_m"]/(mu_0*mur[j]) for j,l in enumerate(ls));grade=100*max(0.,1-abs(permeance/exact-1))
        require(grade>=95,"Independent series permeance benchmark")
        refs=dict(expected_permeance_h=exact,expected_flux_wb=exact*mmf,expected_inductance_h=turn**2*exact,grade=grade)
    metrics=dict(permeance_h=permeance,reluctance_per_h=1/permeance,flux_wb=flux,inductance_h=L,magnetic_energy_j=energy,unit_flux_balance_wb=balance,unit_free_residual_wb=res)
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Magnetic scalar potential","unit":"A-turn","nodal_values":U*mmf,"cell_magnetic_field_a_m":-grad*mmf,"cell_flux_density_t":-mu[:,None]*grad*mmf}),qualification="not_industry_qualified"))
