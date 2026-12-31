"""3D geometry validation, tetrahedral diagnostics and field reconstruction."""
from typing import Any as _EDAAny
import numpy as np
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
def tetra_quality(vertices: '_EDAAny') -> 'list[_EDAAny]':
    v=matrix(vertices,(4,3));e=np.array([v[i]-v[j] for i in range(4) for j in range(i)]);V=abs(np.linalg.det(v[1:]-v[0]))/6;require(V>0,"Degenerate tetra");q=12*(3*V)**(2/3)/np.sum(e*e);return [float(V),float(q)]
def barycentric(vertices: '_EDAAny',point: '_EDAAny') -> '_EDAAny':
    v=matrix(vertices,(4,3));p=vector(point,3);l=np.linalg.solve((v[1:]-v[0]).T,p-v[0]);return finite(np.r_[1-l.sum(),l])
def affine_gradient(vertices: '_EDAAny',values: '_EDAAny') -> '_EDAAny':
    v=matrix(vertices,(4,3));u=vector(values,4);return finite(np.linalg.solve(v[1:]-v[0],u[1:]-u[0]))
def tetra_flux(vertices: '_EDAAny',vector_field: '_EDAAny') -> 'list[_EDAAny]':
    v=matrix(vertices,(4,3));q=matrix(vector_field,(4,3));V=abs(np.linalg.det(v[1:]-v[0]))/6;require(V>0,"Degenerate tetra")
    flux=[]
    for i in range(4):
        ids=[j for j in range(4) if j!=i];a,b,c=v[ids];n=np.cross(b-a,c-a)/2
        if np.dot(n,v[i]-a)>0:n=-n
        flux.append(float(np.dot(n,q[ids].mean(0))))
    return [sum(flux),float(V)]
def stress_transform(stress: '_EDAAny',rotation: '_EDAAny') -> '_EDAAny':
    S=matrix(stress,(3,3));R=matrix(rotation,(3,3));require(np.allclose(S,S.T) and np.allclose(R@R.T,np.eye(3),atol=1e-9) and np.linalg.det(R)>0,"Symmetric stress/proper rotation");return finite(R@S@R.T)
def periodic_cell_tensor(tensor: '_EDAAny',rotation: '_EDAAny') -> '_EDAAny':
    A=matrix(tensor,(3,3));R=matrix(rotation,(3,3));require(np.allclose(A,A.T) and np.min(np.linalg.eigvalsh(A))>0 and np.allclose(R@R.T,np.eye(3),atol=1e-9) and np.linalg.det(R)>0,"SPD tensor/proper rotation");return finite(R@A@R.T)
def von_mises(stress: '_EDAAny') -> 'float':
    S=matrix(stress,(3,3));require(np.allclose(S,S.T),"Symmetry");D=S-np.trace(S)/3*np.eye(3);return float(np.sqrt(1.5*np.sum(D*D)))
def principal_stresses(stress: '_EDAAny') -> '_EDAAny':
    S=matrix(stress,(3,3));require(np.allclose(S,S.T),"Symmetry");return finite(np.linalg.eigvalsh(S))
def mesh_boundary(nodes: '_EDAAny',tets: '_EDAAny') -> 'list[_EDAAny]':
    v=matrix(nodes,maxn=20000);require(v.shape[1]==3,"3D vertices");t=np.asarray(tets);require(t.ndim==2 and t.shape[1]==4 and 1<=len(t)<=30000 and t.dtype.kind in 'iu' and t.min()>=0 and t.max()<len(v),"Tetra connectivity");require(len(np.unique(np.sort(t,axis=1),axis=0))==len(t),"Duplicate elements")
    p=v[t];V=np.abs(np.linalg.det(p[:,1:]-p[:,:1]))/6;require(np.all(V>0),"Degenerate tetra")
    faces,counts=np.unique(np.sort(np.vstack([t[:,[j for j in range(4) if j!=i]] for i in range(4)]),axis=1),axis=0,return_counts=True);require(np.max(counts)<=2,"Nonmanifold faces");b=v[faces[counts==1]];area=np.linalg.norm(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]),axis=1).sum()/2
    return [float(V.sum()),float(area),int(np.sum(counts==1))]
def plane_section(vertices: '_EDAAny',tets: '_EDAAny',normal: '_EDAAny',offset: '_EDAAny') -> 'float':
    v=matrix(vertices,maxn=20000);require(v.shape[1]==3,"3D vertices");t=np.asarray(tets);require(t.ndim==2 and t.shape[1]==4 and 1<=len(t)<=30000 and t.dtype.kind in 'iu' and t.min()>=0 and t.max()<len(v),"Tetra connectivity")
    n=vector(normal,3);require(np.linalg.norm(n)>0,"Plane normal");n=n/np.linalg.norm(n);o=scalar(offset);area=0.;tol=1e-12*max(np.ptp(v,axis=0).max(),1.)
    # Exclude coplanar faces, which need ownership semantics to avoid double count.
    for tet in t:
        p=v[tet];d=p@n-o;require(np.sum(abs(d)<=tol)<3,"Plane coincides with tetra face")
        if min(d)>tol or max(d)<-tol:continue
        pts=[p[i] for i in range(4) if abs(d[i])<=tol]
        for i in range(4):
            for j in range(i):
                if d[i]*d[j]<-tol*tol:pts.append((d[i]*p[j]-d[j]*p[i])/(d[i]-d[j]))
        if len(pts)<3:continue
        q=np.array(pts);q-=q.mean(0);a=q[0]/np.linalg.norm(q[0]);b=np.cross(n,a);q=q[np.argsort(np.arctan2(q@b,q@a))];area+=abs(np.sum(np.cross(q,np.roll(q,-1,axis=0))@n))/2
    return float(area)
