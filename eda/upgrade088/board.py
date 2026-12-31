"""Bounded PCB constraints and manufacturing geometry kernels."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
def stackup(layers: 'list[_EDAAny]') -> 'dict[_EDAAny, _EDAAny]':
    require(type(layers) is list and 2<=len(layers)<=100,"Stackup")
    names=set();z=0.;out=[]
    for r in layers:
        require(r['name'] not in names and r['kind'] in ('copper','dielectric') and r['thickness_m']>0 and (r['kind']=='copper' or r['epsilon_r']>1),"Stackup layer")
        names.add(r['name']);h=r['thickness_m'];out.append(dict(name=r['name'],kind=r['kind'],bottom_m=z,top_m=z+h));z+=h
    return dict(layers=out,total_thickness_m=z)
def coax_via(radius: '_EDAAny',antipad_radius: '_EDAAny',epsilon_r: '_EDAAny',height: '_EDAAny',frequency_hz: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(radius>0 and antipad_radius>radius and epsilon_r>=1 and height>0 and frequency_hz>0,"Coaxial via approximation")
    Z=60/math.sqrt(epsilon_r)*math.log(antipad_radius/radius);delay=height*math.sqrt(epsilon_r)/299792458.
    return dict(impedance_ohm=Z,delay_s=delay,electrical_angle_rad=2*math.pi*frequency_hz*delay,scope="coaxial approximation, not 3D via field extraction")
def differential_pair(path_a: '_EDAAny',path_b: '_EDAAny',spacing_min: '_EDAAny',spacing_max: '_EDAAny',skew_limit: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    a=np.asarray(path_a,float);b=np.asarray(path_b,float);require(a.ndim==2 and a.shape==b.shape and a.shape[1] in (2,3) and len(a)>=2 and 0<spacing_min<=spacing_max and skew_limit>=0,"Matched pair samples")
    # Caller supplies aligned sample points; not closest-point geometric clearance.
    d=np.linalg.norm(a-b,axis=1);la=np.linalg.norm(np.diff(a,axis=0),axis=1).sum();lb=np.linalg.norm(np.diff(b,axis=0),axis=1).sum()
    return dict(lengths=[float(la),float(lb)],skew=float(abs(la-lb)),spacing_violations=np.flatnonzero((d<spacing_min)|(d>spacing_max)).tolist(),skew_pass=bool(abs(la-lb)<=skew_limit))
def bend_strain(thickness: '_EDAAny',radius: '_EDAAny',neutral_offset: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    require(thickness>0 and radius>0 and abs(neutral_offset)<=thickness/2,"Flex bend geometry")
    return dict(outer_strain=(thickness/2-neutral_offset)/radius,inner_strain=(-thickness/2-neutral_offset)/radius,scope="pure bending strain estimate")
def drill_alignment(pad_centers: '_EDAAny',drill_centers: '_EDAAny',pad_radius: '_EDAAny',drill_radius: '_EDAAny',min_ring: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    p=np.asarray(pad_centers,float);d=np.asarray(drill_centers,float);require(p.ndim==2 and p.shape==d.shape and p.shape[1]==2 and pad_radius>drill_radius>0 and min_ring>=0,"Aligned drill/pad list")
    rings=pad_radius-drill_radius-np.linalg.norm(p-d,axis=1)
    return dict(minimum_rings=rings.tolist(),violations=np.flatnonzero(rings<min_ring).tolist())
def density_fill(mask: '_EDAAny',window: '_EDAAny',min_fraction: '_EDAAny',max_fraction: '_EDAAny',keepout: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Greedy raster metal fill with all overlapping-window maximum checks."""
    a=np.asarray(mask,int).copy();k=np.asarray(keepout,bool);require(a.ndim==2 and k.shape==a.shape and a.size<=50000 and np.all((a==0)|(a==1)) and 1<=window<=min(a.shape) and 0<=min_fraction<=max_fraction<=1,"Raster fill grid")
    n,m=a.shape;w=window;minimum=math.ceil(min_fraction*w*w);maximum=math.floor(max_fraction*w*w)
    p=np.pad(a,((1,0),(1,0))).cumsum(0).cumsum(1);D=p[w:,w:]-p[:-w,w:]-p[w:,:-w]+p[:-w,:-w];added=[]
    for i in range(n):
        for j in range(m):
            if a[i,j] or k[i,j]:continue
            x=slice(max(0,i-w+1),min(i+1,n-w+1));y=slice(max(0,j-w+1),min(j+1,m-w+1));win=D[x,y]
            if win.size and win.min()<minimum and win.max()<maximum:a[i,j]=1;win+=1;added.append([i,j])
    return dict(mask=a.tolist(),added=added,low_windows=np.argwhere(D<minimum).tolist(),high_windows=np.argwhere(D>maximum).tolist())
