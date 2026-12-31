"""Frequency-domain lossy PEC cavity, lowest-order tetrahedral Nedelec elements.
Impressed volume current, sparse complex solve, conductivity loss and power balance.
Not a port scattering, open radiation, or PML solution.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.constants import mu_0,epsilon_0
from scipy.sparse.linalg import spsolve
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data
from .maxwell_cavity_project import LOCAL,matrices
from .geometry import geo
from .spec import require,clean,result
@_eda_instrument("maxwell_driven_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,g,surface=tetra_data(c["v"],c["t"]);mat=c["mat"];ls=c["ls"]
    require(set(d)=={"epsilon_r","mu_r","conductivity_s_m","frequency_hz","current_source"},"Driven Maxwell controls")
    values=[]
    for name in ("epsilon_r","mu_r","conductivity_s_m"):
        require(isinstance(d[name],dict) and set(d[name])=={l["name"] for l in ls},"EM material table")
        a=np.array([number(d[name][l["name"]]) for l in ls])[mat];require(min(a)>0,"Positive relative coefficients and conductivity (loss-stabilized scope)");values.append(a)
    er,mur,sigma=values;freq=number(d["frequency_hz"]);require(freq>0,"Positive frequency");w=2*math.pi*freq
    source=d["current_source"];require(isinstance(source,dict) and set(source)=={"kind","amplitude_a_m2"} and source["kind"] in ("uniform_z","rectangular_sine_z"),"Current source contract")
    J0=number(source["amplitude_a_m2"]);sine=source["kind"]=="rectangular_sine_z"
    if sine:require(not c["is_import"] and len(ls)==1,"Manufactured rectangular source only for homogeneous rectangular cavity")
    index,ed,sign,K,M=matrices(v,t,vol,g,er,mur)
    _,_,_,_,S=matrices(v,t,vol,g,sigma,mur)
    bedges={tuple(sorted((f[i],f[j]))) for f in surface for i,j in ((0,1),(0,2),(1,2))}
    free=np.array(sorted(set(range(len(index)))-{index[x] for x in bedges}));require(0<len(free)<=14000,"Driven Maxwell edge budget")
    # Symmetric degree-2 four-point tetrahedral quadrature.
    a=.5854101966249685;b=.1381966011250105;bary=np.full((4,4),b);np.fill_diagonal(bary,a)
    xyz=np.einsum("qi,eij->eqj",bary,v[t]);shape=np.sin(math.pi*xyz[:,:,0]/p["width_m"])*np.sin(math.pi*xyz[:,:,1]/p["depth_m"]) if sine else np.ones(xyz.shape[:2])
    basis=np.stack([bary[None,:,i,None]*g[:,None,j,:]-bary[None,:,j,None]*g[:,None,i,:] for i,j in LOCAL],axis=2)*sign[:,None,:,None]
    load=np.zeros(len(index));local=J0*np.einsum("eqi,eq,e->ei",basis[:,:,:,2],shape,vol)/4;np.add.at(load,ed.ravel(),local.ravel())
    k=K[free][:,free];m=M[free][:,free];s=S[free][:,free];rhs=-1j*w*mu_0*load[free]
    A=k-w*w*mu_0*epsilon_0*m+1j*w*mu_0*s;u=spsolve(A.tocsc(),rhs)
    require(np.isfinite(u).all(),"Driven Maxwell singular solve")
    residual=float(np.linalg.norm(A@u-rhs)/max(np.linalg.norm(rhs),1e-30));require(residual<=1e-6,"Driven EM residual failure")
    loss=.5*float(np.real(np.vdot(u,s@u)));input_power=-.5*float(np.real(np.vdot(u,load[free])))
    require(abs(loss-input_power)<=1e-7*max(loss,abs(input_power),1e-25) and loss>=-1e-25,"EM dissipative power balance")
    full=np.zeros(len(index),complex);full[free]=u;cellq=np.einsum("eqij,ei->eqj",basis,full[ed]);E=cellq.mean(axis=1)
    mag=np.linalg.norm(E,axis=1);weights=np.zeros(len(v));nodal=np.zeros(len(v))
    np.add.at(weights,t.ravel(),np.repeat(vol/4,4));np.add.at(nodal,t.ravel(),np.repeat(mag*vol/4,4));nodal/=weights
    refs={}
    if sine:
        denom=(math.pi/p["width_m"])**2/mur[0]+(math.pi/p["depth_m"])**2/mur[0]-w*w*mu_0*epsilon_0*er[0]+1j*w*mu_0*sigma[0]
        exact=-1j*w*mu_0*J0/denom
        den=float(np.sum(vol[:,None]*shape**2)/4);computed=np.sum(vol[:,None]*shape*cellq[:,:,2])/4/den
        grade=None if J0==0 else 100*max(0.,1-abs(computed/exact-1));require(abs(computed)<=1e-14 if grade is None else grade>=95,"Independent driven cavity modal amplitude benchmark")
        # Independent absolute energy in the ideal sinusoidal field.
        expected_loss=.5*sigma[0]*abs(exact)**2*p["width_m"]*p["depth_m"]*p["layers"][0]["thickness_m"]/4
        loss_grade=None if J0==0 else 100*max(0.,1-abs(loss/expected_loss-1))
        # Report full vector L2 discretization error separately; modal grade is not pointwise field accuracy.
        exactq=np.zeros_like(cellq);exactq[:,:,2]=exact*shape
        l2=float(np.sqrt(np.sum(vol[:,None,None]*abs(cellq-exactq)**2)/max(np.sum(vol[:,None,None]*abs(exactq)**2),1e-30)))
        refs=dict(exact_amplitude_real_v_m=float(exact.real),exact_amplitude_imag_v_m=float(exact.imag),computed_amplitude_real_v_m=float(computed.real),computed_amplitude_imag_v_m=float(computed.imag),modal_amplitude_grade=grade,expected_loss_w=float(expected_loss),loss_grade=loss_grade,relative_vector_l2_error=l2)
    metrics=dict(nodes=len(v),tetrahedra=len(t),free_edge_dofs=len(free),frequency_hz=freq,dissipated_power_w=loss,source_input_power_w=input_power,relative_residual=residual,peak_cell_electric_field_v_m=float(mag.max()))
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Driven electric field amplitude","unit":"V/m","nodal_values":nodal,"cell_electric_field_real_v_m":E.real,"cell_electric_field_imag_v_m":E.imag}),qualification="not_industry_qualified"))
