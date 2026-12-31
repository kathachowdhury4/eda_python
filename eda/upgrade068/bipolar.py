"""3D steady, self-consistent Poisson/electron/hole drift-diffusion.
Gummel iteration with nonlinear Poisson fixed quasi-Fermi factors and SG
continuity. Ohmic contacts, fully ionized signed dopants, isothermal
nondegenerate statistics, optional SRH/radiative/Auger recombination; no quantum, avalanche or foundry model.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,cg,LinearOperator
from ..upgrade063.poisson_boltzmann import _array,FACES,EPS0,Q,KB
from ..upgrade064.transport import solve as carrier_solve
from ..errors import ValidationError
from ..spec import require

def _positive(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x) and x>0

def neutrality(dop: '_EDAAny',ni: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    """Stable major/minority density calculation; n-p=dop, np=ni²."""
    dop=np.asarray(dop,float);major=(np.abs(dop)+np.hypot(dop,2*ni))/2;minor=ni*ni/major
    return np.where(dop>=0,major,minor),np.where(dop>=0,minor,major)

def ohmic_contacts(shape: '_EDAAny',doping_m3: '_EDAAny',ni: '_EDAAny',temperature_k: '_EDAAny',bias_v: 'dict[_EDAAny, _EDAAny]') -> 'dict[_EDAAny, _EDAAny]':
    dop=_array(doping_m3,shape);vt=KB*temperature_k/Q
    require(type(bias_v) is dict and set(bias_v)<=set(FACES) and len(bias_v)>=2,'At least two ohmic contacts')
    output={}
    for key,bias in bias_v.items():
        require(type(bias) in (int,float) and math.isfinite(bias),'Invalid contact bias')
        index=FACES.index(key);sl=[slice(None)]*3;sl[index//2]=0 if index%2==0 else -1;sl=tuple(sl)
        d=dop[sl];n,p=neutrality(d,ni);phi=vt*np.arcsinh(d/(2*ni))+bias
        output[key]={'potential_v':phi.tolist(),'electron_density_m3':n.tolist(),'hole_density_m3':p.tolist()}
    return output

def poisson_matrix(shape: '_EDAAny',h: '_EDAAny',eps: '_EDAAny',contacts: '_EDAAny',vt: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    N=math.prod(shape);scale=float(np.median(eps))/max(h)**2;idx=np.arange(N).reshape(shape);diag=np.zeros(N);rhs=np.zeros(N);rows=[];cols=[];vals=[];boundary=[]
    for a in range(3):
        l=[slice(None)]*3;r=l.copy();l[a]=slice(0,-1);r[a]=slice(1,None);l,r=tuple(l),tuple(r)
        k=2*eps[l]*eps[r]/(eps[l]+eps[r])/h[a]**2/scale;I,J=idx[l].ravel(),idx[r].ravel();z=k.ravel()
        rows.extend([I,J]);cols.extend([J,I]);vals.extend([-z,-z]);np.add.at(diag,I,z);np.add.at(diag,J,z)
        for side in (0,1):
            name=FACES[2*a+side];c=contacts.get(name)
            if c is None:continue
            sl=[slice(None)]*3;sl[a]=0 if side==0 else -1;sl=tuple(sl)
            bc=_array(c['potential_v'],eps[sl].shape)/vt;require(np.max(abs(bc))<=55,'Contact potential outside bounded Boltzmann range')
            k=2*eps[sl]/h[a]**2/scale;ids=idx[sl].ravel()
            np.add.at(diag,ids,k.ravel());rhs[ids]+=k.ravel()*bc.ravel();boundary.append((a,side,sl,bc))
    rows.append(np.arange(N));cols.append(np.arange(N));vals.append(diag)
    A=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(N,N)).tocsr()
    return A,rhs,scale,boundary

def _linear(A: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
    if len(b)<=30000:return spsolve(A,b)
    diag=A.diagonal();pre=LinearOperator(A.shape,matvec=lambda x:x/diag);x,info=cg(A,b,M=pre,rtol=1e-10,maxiter=2500)
    require(info==0,'Coupled Poisson CG convergence');return x

def _gummel_poisson(A: '_EDAAny',rhs: '_EDAAny',u: '_EDAAny',fn: '_EDAAny',fp: '_EDAAny',lam: '_EDAAny',D: '_EDAAny',tol: '_EDAAny',scale: '_EDAAny',limit: 'int'=35) -> 'tuple[_EDAAny, ...]':
    def residual(x: '_EDAAny') -> '_EDAAny':return A@x-rhs+lam*(fn*np.exp(x)-fp*np.exp(-x))-D
    x=u.copy()
    for it in range(limit):
        f=residual(x);norm=float(np.linalg.norm(f,np.inf)/scale)
        if norm<=tol:return x,it+1
        J=A+diags(lam*(fn*np.exp(x)+fp*np.exp(-x)))
        change=_linear(J,-f);require(np.isfinite(change).all(),'Nonfinite Gummel potential Newton step')
        weight=1.
        for trial in range(30):
            y=x+weight*change
            if np.max(abs(y))<=55 and np.linalg.norm(residual(y),np.inf)<np.linalg.norm(f,np.inf):break
            weight*=.5
        else:raise ValidationError('Gummel potential Newton line search failed')
        x=y
    raise ValidationError('Gummel nonlinear potential iteration limit')

def solve(shape: '_EDAAny',lengths_m: '_EDAAny',epsilon_r: '_EDAAny',intrinsic_density_m3: '_EDAAny',doping_m3: '_EDAAny',temperature_k: 'float | int',electron_mobility_m2_vs: '_EDAAny',hole_mobility_m2_vs: '_EDAAny',contacts: 'dict[_EDAAny, _EDAAny]',initial_potential_v: '_EDAAny'=None,tol: 'float | int'=1e-7,max_iterations: 'int'=100,relaxation: 'float | int'=.8,generation_m3_s: 'float'=0.,recombination: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    require(type(shape) in (tuple,list) and type(lengths_m) in (tuple,list) and len(shape)==len(lengths_m)==3 and all(type(n) is int and 3<=n<=96 for n in shape) and math.prod(shape)<=64000 and all(_positive(x) for x in lengths_m),'Coupled TCAD grid budget')
    require(_positive(intrinsic_density_m3) and type(temperature_k) in (int,float) and 150<=temperature_k<=600 and type(tol) in (int,float) and 1e-10<=tol<=1e-5 and type(max_iterations) is int and 1<=max_iterations<=200 and type(relaxation) in (int,float) and .05<=relaxation<=1,'TCAD solver controls')
    require(type(contacts) is dict and set(contacts)<=set(FACES) and len(contacts)>=2,'At least two carrier contacts')
    N=tuple(shape);count=math.prod(N);h=np.asarray(lengths_m,dtype=float)/N;vol=float(np.prod(h));vt=KB*temperature_k/Q;ni=float(intrinsic_density_m3)
    eps=EPS0*_array(epsilon_r,N,True);dop=_array(doping_m3,N);gen=_array(generation_m3_s,N);require((gen>=0).all(),'Negative pair generation')
    electron_contacts={};hole_contacts={}
    for key,c in contacts.items():
        require(type(c) is dict and set(c)=={'potential_v','electron_density_m3','hole_density_m3'},'Invalid bipolar contact')
        electron_contacts[key]={'potential_v':c['potential_v'],'density_m3':c['electron_density_m3']}
        hole_contacts[key]={'potential_v':c['potential_v'],'density_m3':c['hole_density_m3']}
        require(np.min(np.asarray(c['electron_density_m3'],float))>0 and np.min(np.asarray(c['hole_density_m3'],float))>0,'Positive contact densities required')
    A,rhs,scale,boundary=poisson_matrix(N,h,eps,contacts,vt)
    lam=Q*ni/(vt*scale);D=Q*dop.ravel()/(vt*scale);base=max(float(np.linalg.norm(rhs,np.inf)),float(np.linalg.norm(D,np.inf)),lam,1.)
    if initial_potential_v is None:
        u=np.arcsinh(dop.ravel()/(2*ni))
        # Linear potential with fixed boundary data, blended with local neutrality when highly doped.
        linear=_linear(A,rhs);mix=min(1.,lam/max(float(np.max(np.abs(D))),lam))
        u=(1-mix)*u+mix*linear
    else:u=_array(initial_potential_v,N).ravel()/vt
    require(np.isfinite(u).all() and np.max(abs(u))<=55,'Initial potential outside Boltzmann range')
    history=[];prev_n=prev_p=None
    rec_model=None
    if recombination is not None:
        from ..upgrade075.recombination import material,coefficient,rate
        rec_model=material(recombination,N,ni)
        prior_n,prior_p=neutrality(dop,ni)
    for it in range(1,max_iterations+1):
        phi=(u*vt).reshape(N)
        if rec_model is None:
            en=carrier_solve(N,lengths_m,phi,temperature_k,electron_mobility_m2_vs,'electron',electron_contacts,gen)
            hp=carrier_solve(N,lengths_m,phi,temperature_k,hole_mobility_m2_vs,'hole',hole_contacts,gen)
            n=np.asarray(en['density_m3']).ravel();p=np.asarray(hp['density_m3']).ravel();recomb_residual=0.
        else:
            K=coefficient(prior_n,prior_p,rec_model)
            en=carrier_solve(N,lengths_m,phi,temperature_k,electron_mobility_m2_vs,'electron',electron_contacts,gen,lifetime_s=1/(K*prior_p),equilibrium_density_m3=ni*ni/prior_p)
            n3=np.asarray(en['density_m3']);require(np.all(n3>0),'Electron positivity with recombination')
            hp=carrier_solve(N,lengths_m,phi,temperature_k,hole_mobility_m2_vs,'hole',hole_contacts,gen,lifetime_s=1/(K*n3),equilibrium_density_m3=ni*ni/n3)
            p3=np.asarray(hp['density_m3']);require(np.all(p3>0),'Hole positivity with recombination')
            actual=rate(n3,p3,ni,rec_model);lin_n=K*(n3*prior_p-ni*ni);lin_p=K*(n3*p3-ni*ni)
            denom=np.maximum(np.maximum(abs(actual),gen),np.maximum(coefficient(n3,p3,rec_model)*n3*p3,1.))
            recomb_residual=float(max(np.max(abs(actual-lin_n)/denom),np.max(abs(actual-lin_p)/denom)))
            n=n3.ravel();p=p3.ravel()
            prior_n=.7*n3+.3*prior_n;prior_p=.7*p3+.3*prior_p
        require(np.min(n)>0 and np.min(p)>0,'Nonpositive carrier density')
        # Actual self-consistent Poisson residual, not fixed-factor inner residual.
        f=A@u-rhs+Q*(n-p)/(vt*scale)-D
        residual=float(np.linalg.norm(f,np.inf)/base)
        change=0. if prev_n is None else max(float(np.linalg.norm(n-prev_n,np.inf)/max(np.linalg.norm(n,np.inf),1.)),float(np.linalg.norm(p-prev_p,np.inf)/max(np.linalg.norm(p,np.inf),1.)))
        history.append({'iteration':it,'poisson_residual':residual,'carrier_relative_change':change,'recombination_residual':recomb_residual})
        if residual<=tol and recomb_residual<=tol and (prev_n is None or change<=max(10*tol,1e-7)):break
        fn=n/ni*np.exp(-u);fp=p/ni*np.exp(u);require(np.isfinite(fn).all() and np.isfinite(fp).all(),'Invalid quasi-Fermi factors')
        proposed,inner=_gummel_poisson(A,rhs,u,fn,fp,lam,D,min(tol*.05,1e-8),base)
        delta=proposed-u;weight=relaxation
        if len(history)>1 and residual>history[-2]['poisson_residual']*1.2:weight=max(.05,relaxation*.25)
        u+=weight*delta;history[-1]['inner_newton_iterations']=inner;history[-1]['potential_step_v']=float(np.linalg.norm(weight*delta,np.inf)*vt)
        prev_n=n;prev_p=p
    else:raise ValidationError('Self-consistent bipolar Gummel convergence limit')
    phi=(u*vt).reshape(N);n=n.reshape(N);p=p.reshape(N);rho=Q*(p-n+dop)
    gauss_flux={x:0. for x in FACES};E=[]
    bcmap={(a,side):bc for a,side,sl,bc in boundary}
    for a in range(3):
        left=np.roll(phi,1,axis=a);right=np.roll(phi,-1,axis=a)
        for side in (0,1):
            sl=[slice(None)]*3;sl[a]=0 if side==0 else -1;sl=tuple(sl)
            bc=bcmap.get((a,side));ghost=phi[sl] if bc is None else 2*vt*bc-phi[sl]
            if side==0:left[sl]=ghost
            else:right[sl]=ghost
            if bc is not None:gauss_flux[FACES[2*a+side]]=float(np.sum(2*eps[sl]*(phi[sl]-vt*bc)/h[a])*(vol/h[a]))
        E.append(-(right-left)/(2*h[a]))
    charge=float(rho.sum()*vol);flux=sum(gauss_flux.values());gauss_error=abs(charge-flux)
    require(gauss_error<=max(1e-24,10*tol*base*scale*vt*vol*count),'Self-consistent Gauss conservation failure')
    current={k:en['contact_current_a'][k]+hp['contact_current_a'][k] for k in FACES}
    R=np.zeros(N) if rec_model is None else rate(n,p,ni,rec_model)
    integrated_R=float(R.sum()*vol);integrated_G=float(gen.sum()*vol)
    balances={};flux_scales={}
    for name,result in [('electron',en),('hole',hp)]:
        net=sum(result['contact_outward_particles_s'].values());balances[name]=net+integrated_R-integrated_G
        magnitude=max(sum(abs(v) for v in result['contact_outward_particles_s'].values()),abs(integrated_R),abs(integrated_G),1e-30)
        flux_scales[name]=magnitude
        # Retain solver roundoff scale for near equilibrium; don't treat
        # negligible net generation as a denominator of zero.
        gross=0. if rec_model is None else float(np.sum(coefficient(n,p,rec_model)*(n*p+ni*ni))*vol)
        # Existing SG balance gate already handles no-recombination roundoff.
        if rec_model is not None:require(abs(balances[name])<=max(20*tol*magnitude,20*tol*gross,1e-4),'Actual nonlinear pair recombination global balance')
    return {'status':'PASS','shape':list(N),'spacing_m':h.tolist(),'temperature_k':temperature_k,'potential_v':phi.tolist(),'electron_density_m3':n.tolist(),'hole_density_m3':p.tolist(),'charge_density_c_m3':rho.tolist(),'electric_field_v_m':np.moveaxis(np.asarray(E),0,-1).tolist(),'electron_contact_current_a':en['contact_current_a'],'hole_contact_current_a':hp['contact_current_a'],'total_contact_current_a':current,'contact_current_sum_a':sum(current.values()),'electron_linear_residual':en['linear_relative_residual'],'hole_linear_residual':hp['linear_relative_residual'],'electron_balance_particles_s':balances['electron'],'hole_balance_particles_s':balances['hole'],'recombination_rate_m3_s':R.tolist(),'integrated_recombination_particles_s':integrated_R,'integrated_generation_particles_s':integrated_G,'gummel_iterations':it,'residual_history':history,'total_charge_c':charge,'outward_displacement_flux_c':flux,'gauss_absolute_error_c':gauss_error,'dofs':3*count,'scope':'3D self-consistent steady isothermal nondegenerate Poisson + two SG drift-diffusion continuity equations, fixed ionized dopants, pair generation, optional SRH/radiative/Auger recombination, ohmic or specified carrier contacts; no quantum, calibrated mobility or foundry signoff'}

def uniform_case(shape: '_EDAAny',lengths_m: '_EDAAny',doping: 'float'=1e20,ni: 'float'=1e16,bias: 'float'=.025,temperature_k: 'float'=300.,mu_n: 'float'=.14,mu_p: 'float'=.045) -> 'tuple[_EDAAny, ...]':
    contacts=ohmic_contacts(shape,doping,ni,temperature_k,{'x_min':0.,'x_max':bias})
    n,p=neutrality(doping,ni);area=lengths_m[1]*lengths_m[2];analytical=-Q*(mu_n*n+mu_p*p)*bias/lengths_m[0]*area
    return {'shape':list(shape),'lengths_m':list(lengths_m),'epsilon_r':11.7,'intrinsic_density_m3':ni,'doping_m3':doping,'temperature_k':temperature_k,'electron_mobility_m2_vs':mu_n,'hole_mobility_m2_vs':mu_p,'contacts':contacts},float(analytical)
