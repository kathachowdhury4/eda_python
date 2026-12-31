"""Separable reference inverse for conservative cell-centered FV PCG.
Exact for uniform material and matched paired Dirichlet/Neumann boundaries;
SPD approximate inverse for variable positive coefficients and transient mass.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy import fft
from ..spec import require

def inverse(shape: '_EDAAny',h: '_EDAAny',areas: '_EDAAny',k: '_EDAAny',mass: '_EDAAny',boundary: '_EDAAny') -> '_EDAAny':
    from ..upgrade091.fv3d import FACES
    kinds=[tuple(boundary[f]['kind'] for f in FACES[2*i:2*i+2]) for i in range(3)]
    require(all(a==b and a in ('dirichlet','neumann') for a,b in kinds),"Spectral preconditioner requires paired D/D or N/N faces")
    lam=np.zeros(shape)
    for ax,(kind,_) in enumerate(kinds):
        n=shape[ax];m=np.arange(1,n+1) if kind=='dirichlet' else np.arange(n)
        # harmonic mean in log scale preserves positivity and tensor anisotropy.
        ref=float(np.exp(np.mean(np.log(k[ax]))))
        v=4*areas[ax]*ref/h[ax]*np.sin(np.pi*m/(2*n))**2
        dims=[1]*3;dims[ax]=n;lam+=v.reshape(dims)
    lam+=float(np.mean(mass))
    require(np.isfinite(lam).all() and (lam>0).all(),"Spectral reference must be positive definite")
    def apply(r: '_EDAAny') -> '_EDAAny':
        v=r
        for ax,(kind,_) in enumerate(kinds):
            v=(fft.dst if kind=='dirichlet' else fft.dct)(v,type=2,axis=ax,norm='ortho',workers=1)
        v/=lam
        for ax,(kind,_) in enumerate(kinds):
            v=(fft.idst if kind=='dirichlet' else fft.idct)(v,type=2,axis=ax,norm='ortho',workers=1)
        return v
    return apply
