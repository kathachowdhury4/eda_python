"""Conservative cell-centred 3D nonlinear electrothermal finite volumes.

Electrical potential: div(sigma(T) grad(V))=0, half-cell voltage ports.
Thermal: rho cp dT/dt + div(rho cp u T) = div(k grad(T)) + sigma |grad(V)|².
Harmonic material interfaces; conservative face Joule power; implicit upwind
advection and diffusion; Picard feedback and step-doubling error control.
Fluid velocity is prescribed per layer, not a Navier-Stokes solution.
"""
from typing import Any as _EDAAny
from dataclasses import dataclass
import math,time
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import cg,bicgstab,LinearOperator
from ..spec import require

DEFAULT={
"shape":[16,12,10],"size_m":[.012,.008,.004],"voltage_V":.1,
"ambient_K":293.15,"initial_K":293.15,"initial_mode_K":0.,
"duration_s":.15,"initial_dt_s":.015,"time_error_K":.015,
"max_steps":160,"frame_count":12,"robin_h_W_m2K":[20,20,20,20,20,20],
"layers":[{"fraction":.5,"sigma_S_m":100.,"sigma_alpha_K":.004,"k_W_mK":15.,"rho_cp_J_m3K":1.7e6,"velocity_m_s":0.},
          {"fraction":.5,"sigma_S_m":1e-5,"sigma_alpha_K":0.,"k_W_mK":.6,"rho_cp_J_m3K":4.18e6,"velocity_m_s":.025}]}

def _number(x: '_EDAAny',lo: '_EDAAny',hi: '_EDAAny') -> '_EDAAny':
    return type(x) in (int,float) and math.isfinite(x) and lo<=x<=hi
def validate(config: '_EDAAny') -> '_EDAAny':
    require(isinstance(config,dict) and set(config)==set(DEFAULT),"Electrothermal project schema")
    n=config["shape"];L=config["size_m"]
    require(type(n) is list and len(n)==3 and all(type(x) is int and 3<=x<=96 for x in n) and math.prod(n)<=120000,"3D cell budget")
    require(type(L) is list and len(L)==3 and all(_number(x,1e-6,10.) for x in L),"Physical dimensions")
    for k,lo,hi in (("voltage_V",-1000,1000),("ambient_K",200,600),("initial_K",200,600),("initial_mode_K",0,100),("duration_s",1e-8,100.),("initial_dt_s",1e-10,100.),("time_error_K",1e-6,10.)):
        require(_number(config[k],lo,hi),"Invalid "+k)
    require(config["initial_dt_s"]<=config["duration_s"],"Initial time step")
    require(type(config["max_steps"]) is int and 1<=config["max_steps"]<=600,"Accepted step budget")
    require(type(config["frame_count"]) is int and 1<=config["frame_count"]<=60 and math.prod(n)*(config["frame_count"]+1)<=2_500_000,"Frame storage budget")
    h=config["robin_h_W_m2K"];require(type(h) is list and len(h)==6 and all(_number(v,0,1e6) for v in h),"Six Robin coefficients")
    layers=config["layers"];keys={"fraction","sigma_S_m","sigma_alpha_K","k_W_mK","rho_cp_J_m3K","velocity_m_s"}
    require(type(layers) is list and 1<=len(layers)<=min(n[2],12) and all(type(x) is dict and set(x)==keys for x in layers),"Layer schema")
    for l in layers:
        for k,lo,hi in (("fraction",1e-6,1.),("sigma_S_m",1e-10,1e8),("sigma_alpha_K",0,.02),("k_W_mK",.001,1e5),("rho_cp_J_m3K",1e3,1e8),("velocity_m_s",0.,10.)):
            require(_number(l[k],lo,hi),"Invalid material "+k)
    require(math.isclose(sum(l["fraction"] for l in layers),1.,abs_tol=1e-12),"Layer fractions")
    bounds=np.rint(np.cumsum([0]+[l["fraction"] for l in layers])*n[2]).astype(int)
    require(np.all(np.diff(bounds)>0) and np.allclose(bounds,np.cumsum([0]+[l["fraction"] for l in layers])*n[2],rtol=0,atol=1e-8),"Layer interfaces must align with z cells")
    return bounds

class Grid:
    def __init__(self: 'Grid',c: '_EDAAny') -> None:
        bounds=validate(c);self.c=c;self.shape=tuple(c["shape"]);self.n=math.prod(self.shape);self.h=np.array(c["size_m"])/self.shape;self.vol=float(np.prod(self.h));self.ids=np.arange(self.n).reshape(self.shape)
        self.area=self.vol/self.h;self.pairs=[];self.boundaries=[]
        for a in range(3):
            low=[slice(None)]*3;high=low.copy();low[a]=slice(0,-1);high[a]=slice(1,None);self.pairs.append((self.ids[tuple(low)].ravel(),self.ids[tuple(high)].ravel()))
            low[a]=0;high[a]=-1;self.boundaries.extend((self.ids[tuple(low)].ravel(),self.ids[tuple(high)].ravel()))
        for name in ("sigma_S_m","sigma_alpha_K","k_W_mK","rho_cp_J_m3K","velocity_m_s"):
            v=np.empty(self.shape)
            for i,l in enumerate(c["layers"]):v[:,:,bounds[i]:bounds[i+1]]=l[name]
            setattr(self,name,v.ravel())
        self.capacity=self.rho_cp_J_m3K*self.vol
        self.thermal_base,self.thermal_rhs,self.robin,self.flow_in,self.flow_out=self.thermal()
        X=np.meshgrid(*[(np.arange(n)+.5)/n for n in self.shape],indexing="ij")
        self.initial=c["initial_K"]+c["initial_mode_K"]*np.prod([np.cos(np.pi*x) for x in X],axis=0).ravel()
        self.linear_guess=np.broadcast_to(c["voltage_V"]*X[0],self.shape).ravel().copy()
    def conductance(self: 'Grid',k: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        rows=[];cols=[];vals=[];diag=np.zeros(self.n);weights=[]
        for a,(i,j) in enumerate(self.pairs):
            g=2*k[i]*k[j]/(k[i]+k[j])*self.area[a]/self.h[a]
            np.add.at(diag,i,g);np.add.at(diag,j,g);rows.extend((i,j));cols.extend((j,i));vals.extend((-g,-g));weights.append(g)
        return rows,cols,vals,diag,weights
    def sparse(self: 'Grid',r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
        ids=np.arange(self.n);return coo_matrix((np.concatenate([*v,d]),(np.concatenate([*r,ids]),np.concatenate([*c,ids]))),shape=(self.n,self.n)).tocsr()
    def thermal(self: 'Grid') -> 'tuple[_EDAAny, ...]':
        r,c,v,d,_=self.conductance(self.k_W_mK);rhs=np.zeros(self.n);robin=[]
        for b,ids in enumerate(self.boundaries):
            h=self.c["robin_h_W_m2K"][b];a=b//2
            g=self.area[a]/(self.h[a]/(2*self.k_W_mK[ids])+1/h) if h else np.zeros(len(ids))
            d[ids]+=g;rhs[ids]+=g*self.c["ambient_K"];robin.append(g)
        i,j=self.pairs[0];F=self.rho_cp_J_m3K[i]*self.velocity_m_s[i]*self.area[0]
        np.add.at(d,i,F);r.append(j);c.append(i);v.append(-F)
        inlet,outlet=self.boundaries[:2]
        Fi=self.rho_cp_J_m3K[inlet]*self.velocity_m_s[inlet]*self.area[0]
        Fo=self.rho_cp_J_m3K[outlet]*self.velocity_m_s[outlet]*self.area[0]
        rhs[inlet]+=Fi*self.c["ambient_K"];d[outlet]+=Fo
        return self.sparse(r,c,v,d),rhs,robin,Fi,Fo

def linear(A: '_EDAAny',b: '_EDAAny',x0: '_EDAAny',symmetric: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    diag=A.diagonal();require(np.all(diag>0),"Positive diagonal")
    M=LinearOperator(A.shape,matvec=lambda v:v/diag)
    count=0
    def cb(_: '_EDAAny') -> None:
        nonlocal count
        count+=1
    fn=cg if symmetric else bicgstab
    x,status=fn(A,b,x0=x0,rtol=2e-10,atol=1e-18,maxiter=2500,M=M,callback=cb)
    res=float(np.linalg.norm(A@x-b)/max(np.linalg.norm(b),1e-30))
    require(status==0 and np.isfinite(x).all() and res<=2e-8,"Sparse iterative convergence")
    return x,res,count

def electricity(g: '_EDAAny',T: '_EDAAny',guess: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    c=g.c;factor=1+g.sigma_alpha_K*(T-c["ambient_K"])
    require(np.min(factor)>.1 and np.max(factor)<100,"Conductivity temperature-law envelope")
    sigma=g.sigma_S_m/factor;r,col,vals,d,weights=g.conductance(sigma)
    rhs=np.zeros(g.n);lo,hi=g.boundaries[:2];glo=2*sigma[lo]*g.area[0]/g.h[0];ghi=2*sigma[hi]*g.area[0]/g.h[0]
    d[lo]+=glo;d[hi]+=ghi;rhs[hi]+=ghi*c["voltage_V"]
    A=g.sparse(r,col,vals,d);V,res,it=linear(A,rhs,g.linear_guess if guess is None else guess,True)
    power=np.zeros(g.n)
    for (i,j),w in zip(g.pairs,weights):
        q=w*(V[i]-V[j])**2;np.add.at(power,i,q/2);np.add.at(power,j,q/2)
    power[lo]+=glo*V[lo]**2;power[hi]+=ghi*(c["voltage_V"]-V[hi])**2
    Ihi=float(np.sum(ghi*(c["voltage_V"]-V[hi])));Ilo=float(np.sum(glo*V[lo]));P=float(power.sum())
    kcl=abs(Ihi-Ilo)/max(abs(Ihi),abs(Ilo),1e-15)
    balance=abs(P-Ihi*c["voltage_V"])/max(P,abs(Ihi*c["voltage_V"]),1e-15)
    require(kcl<=1e-6 and balance<=1e-6,"Electrical conservation")
    return V,power,{"current_A":Ihi,"power_W":P,"current_balance":kcl,"electrical_energy_error":balance,"electrical_residual":res,"electrical_iterations":it}

def c_constant(g: '_EDAAny') -> '_EDAAny':return g.c["voltage_V"]==0 or not np.any(g.sigma_alpha_K)

def step(g: '_EDAAny',T: '_EDAAny',dt: '_EDAAny',V0: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    A=g.thermal_base+diags(g.capacity/dt);x=T.copy();V=V0;total_it=0;electric_total=0
    for k in range(1,31):
        V,P,e=electricity(g,x,V);electric_total+=e["electrical_iterations"];ambient=g.c["ambient_K"];b=g.capacity/dt*(T-ambient)+P
        theta,res,it=linear(A,b,x-ambient,False);y=theta+ambient;total_it+=it
        err=float(np.max(abs(y-x)))
        if err<=1e-7+1e-9*float(np.max(abs(y))) or c_constant(g):break
        x=.7*y+.3*x
    else:raise RuntimeError("Nonlinear electrothermal Picard did not converge")
    require(np.min(y)>=100 and np.max(y)<=1000,"Temperature envelope")
    ambient=g.c["ambient_K"];qrobin=sum(float(np.dot(w,y[ids]-ambient)) for ids,w in zip(g.boundaries,g.robin))
    qadv=float(np.dot(g.flow_out,y[g.boundaries[1]])-g.flow_in.sum()*ambient)
    accum=float(np.dot(g.capacity,y-T)/dt);q=e["power_W"]
    denom=max(float(np.sum(np.abs(g.capacity*(y-T)/dt)))+abs(qrobin)+abs(qadv)+abs(q),1e-9)
    energy=abs(accum+qrobin+qadv-q)/denom
    # Absolute floor only for numerically zero heat flows.
    require(abs(accum+qrobin+qadv-q)<=1e-7+2e-6*denom,"Thermal energy conservation")
    e.update(thermal_residual=res,thermal_iterations=total_it,picard_iterations=k,thermal_balance=energy,thermal_balance_abs_W=abs(accum+qrobin+qadv-q),electrical_iterations_total=electric_total,accumulation_W=accum,robin_loss_W=qrobin,advection_loss_W=qadv)
    return y,V,P,e

def run(config: '_EDAAny',emit: '_EDAAny'=lambda *args:None,check: '_EDAAny'=lambda:None) -> 'dict[str, _EDAAny]':
    g=Grid(config);start=time.perf_counter();T=g.initial.copy();V,P,e=electricity(g,T);initial_iterations=e["electrical_iterations"]
    time_s=0.;dt=config["initial_dt_s"];end=config["duration_s"];next_frame=end/config["frame_count"];accepted=0;rejected=0;hist=[]
    def frame() -> None:
        emit(time_s,{"temperature_K":T.reshape(g.shape),"potential_V":V.reshape(g.shape),"joule_W_m3":(P/g.vol).reshape(g.shape),"velocity_m_s":g.velocity_m_s.reshape(g.shape)},dict(e))
    frame()
    while time_s < end-1e-12*end:
        check();require(accepted<config["max_steps"] and rejected<config["max_steps"]*4,"Adaptive run step budget exhausted")
        use=min(dt,end-time_s,next_frame-time_s)
        require(use>0,"Positive time step")
        try:
            full=step(g,T,use,V);half=step(g,T,use/2,V);fine=step(g,half[0],use/2,half[1]);err=float(np.max(abs(fine[0]-full[0])))
        except RuntimeError:
            dt=use/2;rejected+=1
            require(dt>=end*1e-9,"Nonlinear step underflow");continue
        if err>config["time_error_K"]:
            dt=use*max(.2,.8*math.sqrt(config["time_error_K"]/err));rejected+=1;continue
        T,V,P,e=fine;time_s+=use;accepted+=1
        e.update(time_s=time_s,dt_s=use,step_doubling_error_K=err,minimum_K=float(T.min()),maximum_K=float(T.max()))
        hist.append(dict(e))
        if time_s>=next_frame-1e-11*end or time_s>=end-1e-12*end:
            frame();next_frame=min(end,next_frame+end/config["frame_count"])
        dt=min(config["initial_dt_s"]*5,use*min(2.,max(.5,.9*math.sqrt(config["time_error_K"]/max(err,1e-16)))))
    return {"status":"completed","cells":g.n,"shape":list(g.shape),"spacing_m":g.h.tolist(),"time_s":time_s,"accepted_steps":accepted,"rejected_steps":rejected,"initial_electrical_iterations":initial_iterations,"elapsed_s":time.perf_counter()-start,"history":hist,"final_temperature_K":T.reshape(g.shape),"final_potential_V":V.reshape(g.shape),"scope":"Structured cell-centred electrothermal FVM, nonlinear conductivity, prescribed layer flow, no full conjugate Navier-Stokes feedback, not industry certified"}
