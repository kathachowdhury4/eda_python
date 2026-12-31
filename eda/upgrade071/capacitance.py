"""Cell-centered finite-volume Maxwell capacitance extraction in 3D.

Conductors are equipotential voxel unions with metal surfaces at cell faces.
Dielectric interfaces use normal harmonic permittivity, electrode faces use
half-cell spacing. Insulating or grounded exterior faces are configurable.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu,cg,LinearOperator
from ..errors import ValidationError,NumericalError

EPS0=8.8541878128e-12
FACES=('x_min','x_max','y_min','y_max','z_min','z_max')
def require(cond: '_EDAAny',msg: '_EDAAny') -> None:
    if not cond:raise ValidationError(msg)
def number(x: '_EDAAny') -> '_EDAAny':return type(x) in (float,int) and math.isfinite(x)

def extract(labels: '_EDAAny',relative_permittivity: '_EDAAny',spacing_m: '_EDAAny',ground_label: 'int',*,boundary: '_EDAAny'=None,voltages_v: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    labels=np.asarray(labels);eps=np.asarray(relative_permittivity,dtype=float)
    require(labels.ndim==3 and all(3<=v<=160 for v in labels.shape) and labels.size<=150000,'Grid budget')
    require(labels.dtype.kind in 'iu' and np.min(labels)>=0 and np.max(labels)<=32,'Integer conductor labels in [0,32]')
    require(eps.shape==labels.shape and np.isfinite(eps).all() and np.all((eps>=.1)&(eps<=1e5)),'Relative permittivity grid')
    require(type(spacing_m) in (list,tuple) and len(spacing_m)==3 and all(number(h) and h>0 for h in spacing_m),'Positive spacing')
    spacing=np.array(spacing_m,dtype=float);volume=float(np.prod(spacing));require(math.isfinite(volume) and volume>0,'Invalid cell volume')
    conductors=sorted(int(x) for x in np.unique(labels) if x);require(2<=len(conductors)<=12 and type(ground_label) is int and ground_label in conductors,'Explicit reference conductor and signal electrodes required')
    boundary={k:'insulated' for k in FACES} if boundary is None else boundary
    require(type(boundary) is dict and set(boundary)==set(FACES) and all(x in ('insulated','ground') for x in boundary.values()),'Exterior boundary schema')
    idx={k:i for i,k in enumerate(conductors)};active=[k for k in conductors if k!=ground_label]
    flat=labels.ravel();er=eps.ravel();ids=np.arange(labels.size).reshape(labels.shape)
    diel=np.flatnonzero(flat==0);require(diel.size>0,'Nonempty dielectric domain')
    node=np.full(flat.shape,-1,dtype=int);node[diel]=np.arange(diel.size);n=len(diel);m=len(conductors)
    diag=np.zeros(n);br=np.zeros((n,m));D=np.zeros(m);rows=[];cols=[];values=[]
    # Every fluid/metal face contributes a positive two-point flux.
    def contact(d: '_EDAAny',metal: '_EDAAny',g: '_EDAAny') -> None:
        ni=node[d];ci=np.array([idx[int(k)] for k in metal],dtype=int)
        np.add.at(diag,ni,g);np.add.at(br,(ni,ci),g);np.add.at(D,ci,g)
    for axis,h in enumerate(spacing):
        a=[slice(None)]*3;b=a.copy();a[axis]=slice(None,-1);b[axis]=slice(1,None)
        fa=ids[tuple(a)].ravel();fb=ids[tuple(b)].ravel();la=flat[fa];lb=flat[fb]
        require(not np.any((la>0)&(lb>0)&(la!=lb)),'Different electrodes share a face (short)')
        base=EPS0*volume/(h*h)
        mask=(la==0)&(lb==0);aa=fa[mask];bb=fb[mask]
        g=base*2*er[aa]*er[bb]/(er[aa]+er[bb]);ia=node[aa];ib=node[bb]
        np.add.at(diag,ia,g);np.add.at(diag,ib,g);rows.extend((ia,ib));cols.extend((ib,ia));values.extend((-g,-g))
        for x,y,lx,ly in ((fa,fb,la,lb),(fb,fa,lb,la)):
            mask=(lx==0)&(ly>0);d=x[mask];contact(d,ly[mask],2*base*er[d])
        for side,k in enumerate(FACES[2*axis:2*axis+2]):
            if boundary[k]=='insulated':continue
            face=[slice(None)]*3;face[axis]=0 if side==0 else -1;f=ids[tuple(face)].ravel()
            require(not np.any((flat[f]>0)&(flat[f]!=ground_label)),'Non-ground electrode touches grounded exterior')
            d=f[flat[f]==0];contact(d,np.full(d.shape,ground_label),2*base*er[d])
    require(np.all(D>0) and np.all(diag>0),'Every electrode must expose dielectric surface')
    A=(coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsc()+diags(diag,format='csc')).tocsc()
    # Unit-electrode basis includes reference; partition-of-unity verifies all
    # dielectric components see at least one conductor or grounded exterior.
    scale=float(np.max(diag));require(math.isfinite(scale) and scale>0,'Invalid conductance scale')
    try:
        As=A/scale
        if n<=25000:
            lu=splu(As);potential=lu.solve(br/scale);method='sparse_LU'
        else:
            pre=LinearOperator((n,n),matvec=lambda x:x/(diag/scale))
            solutions=[]
            for j in range(m):
                x,info=cg(As,br[:,j]/scale,M=pre,rtol=1e-12,atol=0.,maxiter=3000)
                if info!=0:raise NumericalError('Dielectric CG convergence limit')
                solutions.append(x)
            potential=np.column_stack(solutions);method='Jacobi_preconditioned_CG'
    except RuntimeError as exc:raise NumericalError('Singular dielectric domain or iterative convergence failure') from exc
    require(np.isfinite(potential).all(),'Nonfinite electrostatic field')
    residual=float(np.max(abs(A@potential-br))/max(scale,1e-300))
    partition=float(np.max(abs(potential.sum(axis=1)-1)))
    require(residual<1e-8 and partition<1e-7 and potential.min()>=-1e-8 and potential.max()<=1+1e-8,'Electrostatic finite-volume acceptance')
    # Dirichlet-to-Neumann map; no post-hoc symmetrization of candidate result.
    full=np.diag(D)-br.T@potential
    norm=float(np.max(abs(full)));require(norm>0 and np.isfinite(full).all(),'Degenerate capacitance')
    symmetry=float(np.max(abs(full-full.T))/norm);kcl=float(np.max(abs(full.sum(axis=0)))/norm)
    ai=[idx[k] for k in active];C=full[np.ix_(ai,ai)]
    eig=np.linalg.eigvalsh((C+C.T)/2)
    off=full-np.diag(np.diag(full))
    require(symmetry<1e-7 and kcl<1e-7 and np.max(off)<=norm*1e-8 and eig.min()>0,'Maxwell capacitance reciprocity, passivity and conservation')
    if voltages_v is None:voltages_v={str(k):float(k==active[0]) for k in conductors}
    require(type(voltages_v) is dict and set(voltages_v)=={str(k) for k in conductors} and all(number(v) for v in voltages_v.values()) and voltages_v[str(ground_label)]==0,'Voltage vector with grounded reference')
    V=np.array([voltages_v[str(k)] for k in conductors]);p=potential@V;field=np.empty(flat.shape);field[diel]=p
    for k in conductors:field[flat==k]=V[idx[k]]
    charge=full@V;energy=float(.5*V@charge)
    # Field-energy identity evaluated by original volume flux operator.
    energy_field=float(.5*(p@(A@p)-2*p@(br@V)+np.dot(D,V*V)))
    mismatch=abs(energy-energy_field)/max(abs(energy),norm*1e-12)
    require(mismatch<1e-7 and energy>=0,'Electrostatic energy balance')
    field=field.reshape(labels.shape);E=np.stack([-g for g in np.gradient(field,*spacing,edge_order=1)])
    E[:,labels>0]=0.
    return {'status':'PASS','shape':list(labels.shape),'spacing_m':list(spacing_m),'electrode_order':conductors,'active_electrodes':active,'ground_label':ground_label,'maxwell_matrix_f':full.tolist(),'ground_reduced_capacitance_f':C.tolist(),'voltages_v':voltages_v,'electrode_charge_c':charge.tolist(),'energy_j':energy,'field_energy_j':energy_field,'stored_energy_relative_error':mismatch,'relative_flux_residual':residual,'reciprocity_error':symmetry,'charge_conservation_error':kcl,'partition_error':partition,'smallest_reduced_eigenvalue_f':float(eig.min()),'potential_v':field.tolist(),'electric_v_m':E.tolist(),'dielectric_unknowns':n,'linear_solver':method,'scope':'3D quasi-static voxel finite-volume conductor coupling, ideal equipotential metals, isotropic dielectric, no skin/proximity or foundry process qualification'}
