"""True 3D volumetric electrostatic Poisson solve, uniform isotropic dielectric.
Cell-center x/y (insulated faces), interior z nodes (two fixed-voltage electrodes).
The source is an arbitrary 3D rectangular array, not a projected 1D source.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy.fft import dctn,idctn,dst,idst
from ..spec import require, positive, result, finite_tree

def solve(width: '_EDAAny',depth: '_EDAAny',height: '_EDAAny',er: '_EDAAny',voltage: '_EDAAny',charge_density: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth,height=height,er=er);finite_tree(charge_density)
    rho=np.asarray(charge_density,float);require(rho.ndim==3 and all(2<=x<=80 for x in rho.shape) and rho.size<=150000,'3D grid bounds')
    nx,ny,nz=rho.shape;dx=width/nx;dy=depth/ny;dz=height/(nz+1);eps=8.8541878128e-12*er
    # Apply orthonormal Neumann cosine and Dirichlet sine eigenvectors.
    rhs=dctn(rho/eps,axes=(0,1),type=2,norm='ortho');rhs=dst(rhs,axis=2,type=1,norm='ortho')
    lamx=4*np.sin(np.pi*np.arange(nx)/(2*nx))**2/dx**2
    lamy=4*np.sin(np.pi*np.arange(ny)/(2*ny))**2/dy**2
    lamz=4*np.sin(np.pi*np.arange(1,nz+1)/(2*(nz+1)))**2/dz**2
    uhat=rhs/(lamx[:,None,None]+lamy[None,:,None]+lamz[None,None,:])
    u=idctn(idst(uhat,axis=2,type=1,norm='ortho'),axes=(0,1),type=2,norm='ortho')
    z=np.linspace(0,height,nz+2);pot=np.pad(u,((0,0),(0,0),(1,1)))+voltage*z[None,None,:]/height
    # Independent real-space discrete divergence check, not spectral residual reuse.
    px=np.pad(u,((1,1),(0,0),(0,0)),mode='edge');py=np.pad(u,((0,0),(1,1),(0,0)),mode='edge');pz=np.pad(u,((0,0),(0,0),(1,1)))
    lap=(px[2:]-2*u+px[:-2])/dx**2+(py[:,2:]-2*u+py[:,:-2])/dy**2+(pz[:,:,2:]-2*u+pz[:,:,:-2])/dz**2
    residual=np.max(np.abs(-eps*lap-rho));scale=max(1e-30,np.max(abs(rho)));require(residual<=1e-8*scale,'Poisson residual')
    x=(np.arange(nx)+.5)*dx;y=(np.arange(ny)+.5)*dy
    E=[-q for q in np.gradient(pot,dx,dy,dz,edge_order=2)]
    return result(dict(max_potential_v=float(pot.max()),min_potential_v=float(pot.min()),relative_poisson_residual=float(residual/scale),nodes=int(pot.size)),geometry=dict(x_m=x,y_m=y,z_m=z),field=dict(name='Potential',unit='V',nodal_values=pot,electric_field_v_m=np.stack(E,axis=-1)),scope='rectangular uniform dielectric, arbitrary 3D volume charge, insulated sides, fixed z electrodes')
