"""Conservative semiconductor transport and process-kinetics reference models."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import lil_matrix,diags
from scipy.sparse.linalg import spsolve,factorized
from scipy.special import expit
from .spec import model,result,require,positive,nonnegative,ValidationError
Q=1.602176634e-19;KB_EV=8.617333262145e-5
@model("D01-F02","Carrier continuity finite volumes","Periodic 1D cell averages for prescribed face flux, uniform generation and linear recombination; positivity and particle balance","SI",dict(initial=[1e16,1e16,1e16],face_flux=[0.,0.,0.],dx=1e-6,generation=1e18,lifetime=1e-3,dt=1e-5,steps=1),dict(total_per_m2=3*1e-6*(1e16+1e-5*1e18)/(1+1e-5/1e-3)),rtol=1e-9)
def continuity(initial: 'list[_EDAAny]',face_flux: 'list[_EDAAny]',dx: 'float',generation: 'float',lifetime: 'float',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(dx=dx,lifetime=lifetime,dt=dt);nonnegative(generation=generation);require(2<=len(initial)<=1000 and len(face_flux)==len(initial) and 1<=steps<=10000 and min(initial)>=0,"Continuity mesh/initial bounds")
    n=np.array(initial,float);j=np.array(face_flux,float);div=(j-np.roll(j,1))/dx
    for _ in range(steps):
        n=(n+dt*(generation-div))/(1+dt/lifetime);require(np.all(n>=0),"Negative density, reduce step or revise flux")
    return result({"total_per_m2":sum(n)*dx,"min_density_m3":min(n)},{"cell":list(range(len(n))),"density_m3":n})
def bernoulli(x: '_EDAAny') -> '_EDAAny':
    if abs(x)<1e-5:return 1-x/2+x*x/12-x**4/720
    if x>100:return x*math.exp(-x)
    if x< -100:return -x
    return x/math.expm1(x)
@model("D01-F03","Scharfetter–Gummel steady drift-diffusion","1D homogeneous electron particle transport with constant drift velocity, diffusion, Dirichlet carrier densities","SI",dict(length=1e-6,velocity=100.,diffusivity=.001,left=1e16,right=1e16,cells=30),dict(current_density_a_m2=Q*1e18),atol=1e-8)
def drift_diffusion(length: 'float',velocity: 'float',diffusivity: 'float',left: 'float',right: 'float',cells: 'int') -> 'dict[str, _EDAAny]':
    positive(length=length,diffusivity=diffusivity);nonnegative(left=left,right=right);require(2<=cells<=1000,"Mesh bound")
    dx=length/cells;pe=velocity*dx/diffusivity;require(abs(pe)<=100,"Drift regime outside bound")
    a=diffusivity/dx*bernoulli(-pe);b=diffusivity/dx*bernoulli(pe)
    # Flux J_i=a*n_i-b*n_(i+1); enforce continuity.
    A=diags([-a*np.ones(cells-2),(a+b)*np.ones(cells-1),-b*np.ones(cells-2)],[-1,0,1],format="csr")
    rhs=np.zeros(cells-1);rhs[0]+=a*left;rhs[-1]+=b*right;n=np.r_[left,spsolve(A,rhs),right]
    flux=a*n[:-1]-b*n[1:]
    require(np.all(n>=-1e-9*max(1,left,right)) and np.ptp(flux)<=1e-6*max(1,np.max(abs(flux)),a*max(left,right)),"Flux conservation failure")
    return result({"current_density_a_m2":Q*np.mean(flux),"flux_span":float(np.ptp(flux))},{"depth_m":np.linspace(0,length,cells+1),"density_m3":n})
@model("D01-F15","Impact ionization generation","Chynoweth field law alpha=A exp(-B/|E|), local carrier flux magnitude","SI",dict(a=1e6,b=1e5,field=1e5,particle_flux=1e20),dict(generation_m3_s=1e26/math.e))
def impact(a: 'float',b: 'float',field: 'float',particle_flux: 'float') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b);nonnegative(particle_flux=particle_flux);E=abs(field);coeff=a*math.exp(-b/E) if E else 0.
    return result({"ionization_coefficient_m":coeff,"generation_m3_s":coeff*particle_flux})
@model("D01-F18","Fermi–Dirac state occupation","Exact equilibrium single-particle occupation for a sampled energy grid, not DOS-integrated carrier concentration","eV,K",dict(energies=[-.1,0.,.1],fermi=0.,temperature=300.),dict(mid_occupation=.5))
def fermi(energies: 'list[_EDAAny]',fermi: 'float',temperature: 'float') -> 'dict[str, _EDAAny]':
    positive(temperature=temperature);require(1<=len(energies)<=10000,"Energy sample limit");occ=expit((fermi-np.array(energies))/(KB_EV*temperature))
    return result({"mid_occupation":occ[len(occ)//2]},{"energy_ev":energies,"occupation":occ})
@model("D01-F22","Incomplete donor ionization","Single donor level equilibrium occupancy with specified degeneracy; no self-consistent charge neutrality","SI",dict(nd=1e22,donor_energy=0.,fermi=0.,temperature=300.,degeneracy=2.),dict(ionized_m3=1e22/3))
def ionized(nd: 'float',donor_energy: 'float',fermi: 'float',temperature: 'float',degeneracy: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(nd=nd);positive(temperature=temperature,degeneracy=degeneracy)
    fraction=expit(-(math.log(degeneracy)+(fermi-donor_energy)/(KB_EV*temperature)))
    return result({"ionized_m3":nd*fraction,"ionized_fraction":fraction})
@model("D01-F24","Carrier lifetime degradation","Additive independent recombination-rate defect increment from prescribed damage dose","SI",dict(tau0=1e-6,damage_rate=1e6,dose=1.),dict(lifetime_s=5e-7),atol=1e-12)
def lifetime(tau0: 'float',damage_rate: 'float',dose: 'float') -> 'dict[str, _EDAAny]':
    positive(tau0=tau0);nonnegative(damage_rate=damage_rate,dose=dose);return result({"lifetime_s":1/(1/tau0+damage_rate*dose)})
@model("D02-F02","Concentration-dependent diffusion","Nonlinear 1D cell-centered finite volumes, harmonic face diffusivity, no-flux boundaries, conservative explicit updates with dynamically enforced stability","SI",dict(initial=[1.,3.,2.],dx=1.,d0=.01,beta=.1,dt=.1,steps=20),dict(total_dose=6.))
def nonlinear_diffusion(initial: 'list[_EDAAny]',dx: 'float',d0: 'float',beta: 'float',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(dx=dx,d0=d0,dt=dt);nonnegative(beta=beta);require(2<=len(initial)<=2000 and min(initial)>=0 and 1<=steps<=10000,"Diffusion scope")
    n=np.array(initial,float)
    for _ in range(steps):
        D=d0*(1+beta*n);face=2*D[:-1]*D[1:]/(D[:-1]+D[1:]);require(dt*max(D)/dx**2<=.49,"Explicit diffusion stability limit")
        J=-face*np.diff(n)/dx;n-=dt*np.diff(np.r_[0.,J,0.])/dx;require(min(n)>=-1e-12,"Negative concentration")
    return result({"total_dose":sum(n)*dx,"min_concentration":min(n),"max_concentration":max(n)},{"cell":list(range(len(n))),"concentration":n})
@model("D02-F11","Dopant activation kinetics","First-order approach to active equilibrium fraction at fixed temperature with provided constant rate","SI",dict(total=1e20,initial_active=0.,equilibrium_fraction=.8,rate=2.,time=.5),dict(active_m3=8e19*(1-math.exp(-1))))
def activation(total: 'float',initial_active: 'float',equilibrium_fraction: 'float',rate: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(total=total,initial_active=initial_active,rate=rate,time=time);require(0<=equilibrium_fraction<=1 and initial_active<=total,"Activation bounds")
    eq=total*equilibrium_fraction;active=eq+(initial_active-eq)*math.exp(-rate*time)
    return result({"active_m3":active,"inactive_m3":total-active})
@model("D02-F12","Dopant clustering reaction","Analytic irreversible second-order pair capture A+A→cluster, conserved total atoms","SI",dict(initial=1e20,rate=5e-21,time=1.),dict(active_m3=5e19,cluster_m3=2.5e19))
def cluster(initial: 'float',rate: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(initial=initial,rate=rate,time=time);active=initial/(1+2*rate*initial*time)
    return result({"active_m3":active,"cluster_m3":(initial-active)/2,"conserved_atoms_m3":initial})
@model("D02-F13","Equilibrium interface segregation","Two finite well-mixed phases; partition ratio C2/C1 with exact mass conservation","SI",dict(volume1=1.,volume2=2.,total_atoms=10.,partition=2.),dict(c1=2.,c2=4.))
def segreg(volume1: 'float',volume2: 'float',total_atoms: 'float',partition: 'float') -> 'dict[str, _EDAAny]':
    positive(volume1=volume1,volume2=volume2,partition=partition);nonnegative(total_atoms=total_atoms);c=total_atoms/(volume1+partition*volume2)
    return result({"c1":c,"c2":partition*c,"mass_error":abs(c*volume1+partition*c*volume2-total_atoms)})
@model("D02-F17","CVD surface reaction kinetics","Reaction and mass-transfer resistances in series, first-order reactant uptake","SI",dict(k_surface=2.,k_mass=2.,bulk_concentration=3.,time=1.,volume_per_molecule=1.),dict(thickness_m=3.))
def cvd(k_surface: 'float',k_mass: 'float',bulk_concentration: 'float',time: 'float',volume_per_molecule: 'float') -> 'dict[str, _EDAAny]':
    positive(k_surface=k_surface,k_mass=k_mass,volume_per_molecule=volume_per_molecule);nonnegative(bulk_concentration=bulk_concentration,time=time)
    flux=bulk_concentration/(1/k_surface+1/k_mass);return result({"flux_m2_s":flux,"thickness_m":flux*time*volume_per_molecule})
@model("D02-F19","Isotropic wet etch","Normal recession of planar interface and equal lateral undercut, constant etch rate","SI",dict(rate=1e-8,time=10.,initial=2e-7),dict(remaining_m=1e-7,undercut_m=1e-7),atol=1e-14)
def wet_etch(rate: 'float',time: 'float',initial: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(rate=rate,time=time,initial=initial);d=rate*time;return result({"remaining_m":max(initial-d,0.),"undercut_m":d})
@model("D02-F20","Anisotropic plasma etching","Prescribed vertical and lateral constant etch rates, ideal planar feature","SI",dict(vertical_rate=1e-8,lateral_rate=1e-9,time=10.,initial=2e-7),dict(remaining_m=1e-7,undercut_m=1e-8),atol=1e-14)
def plasma_etch(vertical_rate: 'float',lateral_rate: 'float',time: 'float',initial: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(vertical_rate=vertical_rate,lateral_rate=lateral_rate,time=time,initial=initial)
    return result({"remaining_m":max(initial-vertical_rate*time,0.),"undercut_m":lateral_rate*time})
@model("D02-F24","Epitaxial planar interface growth","Prescribed constant normal growth velocity, no crystallographic stress or faceting","SI",dict(initial=0.,velocity=1e-9,time=20.),dict(thickness_m=2e-8),atol=1e-14)
def epitaxy(initial: 'float',velocity: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(initial=initial,velocity=velocity,time=time);return result({"thickness_m":initial+velocity*time})
@model("D02-F25","Lithographic CD variation","Normal CD process model, deterministic CDF yield inside supplied bounds","SI",dict(mean=1e-7,sigma=1e-8,lower=9e-8,upper=1.1e-7),dict(yield_fraction=math.erf(1/math.sqrt(2))))
def cd_yield(mean: 'float',sigma: 'float',lower: 'float',upper: 'float') -> 'dict[str, _EDAAny]':
    positive(mean=mean,sigma=sigma);require(0<lower<upper,"Specification bounds")
    return result({"yield_fraction":.5*(math.erf((upper-mean)/(sigma*math.sqrt(2)))-math.erf((lower-mean)/(sigma*math.sqrt(2))))})
@model("D03-F02","Ideal thermionic Schottky diode","Richardson saturation current and ideal thermionic emission diode; barrier lowering and series resistance excluded","SI",dict(area=1e-8,richardson=1e6,barrier_ev=.5,temperature=300.,ideality=1.,voltage=0.),dict(current_a=0.))
def schottky(area: 'float',richardson: 'float',barrier_ev: 'float',temperature: 'float',ideality: 'float',voltage: 'float') -> 'dict[str, _EDAAny]':
    positive(area=area,richardson=richardson,barrier_ev=barrier_ev,temperature=temperature,ideality=ideality);Vt=KB_EV*temperature;require(voltage/(ideality*Vt)<100,"Bias outside bounded thermionic model")
    sat=area*richardson*temperature**2*math.exp(-barrier_ev/Vt);return result({"current_a":sat*math.expm1(voltage/(ideality*Vt)),"saturation_a":sat})
