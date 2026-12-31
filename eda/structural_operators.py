"""Shared consistent-mass small-strain tetrahedral structural operators."""
from typing import Any as _EDAAny
import numpy as np
from .mesh_solver import tetra_data,assemble
from .spec import require
def operators(c: '_EDAAny',rho: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    v,t,vol,props=(c[k] for k in ("v","t","vol","props"))
    _,_,_,g,_=tetra_data(v,t);E=props["young_pa"];nu=props["poisson"];lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu))
    n=len(v);nt=len(t);D=np.zeros((nt,6,6));D[:,:3,:3]=lam[:,None,None];D[:,range(3),range(3)]+=2*mu[:,None];D[:,range(3,6),range(3,6)]=mu[:,None]
    B=np.zeros((nt,6,12))
    for i in range(4):
        x,y,z=g[:,i,:].T;j=3*i
        B[:,0,j]=x;B[:,1,j+1]=y;B[:,2,j+2]=z;B[:,3,j]=y;B[:,3,j+1]=x;B[:,4,j+1]=z;B[:,4,j+2]=y;B[:,5,j]=z;B[:,5,j+2]=x
    dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(nt,12)
    K=assemble(dofs,np.einsum("tji,tjk,tkl->til",B,D,B)*vol[:,None,None],3*n)
    M=assemble(dofs,(rho*vol)[:,None,None]*np.kron((np.ones((4,4))+np.eye(4))/20,np.eye(3)),3*n)
    ix=np.array([3*i+j for i in c["fixed_nodes"] for j in range(3)]);free=np.setdiff1d(np.arange(3*n),ix);require(len(free)>0,"Free DOF")
    rigid=np.zeros((3*n,6));L=np.ptp(v,axis=0).max()
    for i,(x,y,z) in enumerate((v-v.mean(axis=0))/L):rigid[3*i:3*i+3,:3]=np.eye(3);rigid[3*i:3*i+3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]]
    require(np.linalg.matrix_rank(rigid[ix])==6,"Rigid body constraints")
    return K,M,free
