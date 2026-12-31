"""Independent high precision reference expressions, not calls to upgrade or original solvers."""
from typing import Any as _EDAAny
import math
import mpmath as mp
import numpy as np
from threading import RLock
_LOCK=RLock()

def reference(fid: '_EDAAny',p: '_EDAAny',out: '_EDAAny') -> 'list[_EDAAny]':
    # Preserve actual binary64 inputs, not rounded decimal strings.
    with _LOCK, mp.workdps(80):
        a={k:mp.mpf(v) for k,v in p.items() if type(v) in (float,int)}
        if fid=='D01-F01':
            L,e,r,v0,v1=(a[k] for k in ('length','epsilon','rho','v0','v1'))
            return [float((v0+v1)/2+r*L**2/(8*e))]
        if fid=='D01-F02':
            n=list(map(mp.mpf,p['initial']));j=list(map(mp.mpf,p['face_flux']));dt=a['dt']*a['steps'];life=a['lifetime'];res=[]
            for i,x in enumerate(n):
                g=a['generation']-(j[i]-j[i-1])/a['dx']
                res.append(x*mp.exp(-dt/life)+life*g*(1-mp.exp(-dt/life)))
            return list(map(float,res))
        if fid=='D01-F03':
            v=a['velocity'];L=a['length'];D=a['diffusivity'];l=a['left'];r=a['right'];pe=v*L/D
            j=(l-r)*D/L if not v else v*(l*mp.exp(pe)-r)/mp.expm1(pe)
            return [float(j*mp.mpf('1.602176634e-19'))]
        if fid=='D02-F11':
            eq=a['total']*a['equilibrium_fraction']
            return [float(eq+(a['initial_active']-eq)*mp.exp(-a['rate']*a['time']))]
        if fid in ('D01-F11','D01-F12','D01-F13'):
            d=a['n']*a['p']-a['ni']**2
            if fid=='D01-F11':d/=a['tau_p']*(a['n']+a['n1'])+a['tau_n']*(a['p']+a['p1'])
            elif fid=='D01-F12':d*=a['cn']*a['n']+a['cp']*a['p']
            else:d*=a['b']
            return [float(d)]
        if fid in ('D04-F06','D04-F07','D04-F08','D04-F09','D04-F12'):
            duration=a.get('duration',a.get('dt',0)*a.get('steps',0));x0=a.get('x0',0)
            return [float(a['v']+(x0-a['v'])*mp.exp(-duration/(a['r']*a['c'])))]
        if fid=='D04-F17':
            r,t,lo,hi,c=(a[k] for k in ('resistance','temperature','f_low','f_high','capacitance'))
            w=2*mp.pi*r*c;integral=(mp.atan(w*hi)-mp.atan(w*lo))/w if w else hi-lo
            return [float(4*mp.mpf('1.380649e-23')*t*r*integral)]
        if fid=='D04-F13':
            r,c,h,l,T,d=(a[k] for k in ('resistance','capacitance','high','low','period','duty'))
            u=mp.exp(-T*d/(r*c));v=mp.exp(-T*(1-d)/(r*c))
            # independent fixed point of composed affine maps, solved as linear system.
            x,y=mp.lu_solve(mp.matrix([[1,-v],[-u,1]]),mp.matrix([l*(1-v),h*(1-u)]))
            return list(map(float,[x,y]))
        if fid=='D15-F07':
            return [float(a['emissivity']*a['area']*mp.mpf('5.670374419e-8')*(a['surface']**4-a['ambient']**4))]
        if fid=='D15-F19':
            r,alpha,i,theta,T=(a[k] for k in ('r0','alpha','i','theta','ambient'))
            temp,power=mp.lu_solve(mp.matrix([[1,-theta],[-i*i*r*alpha,1]]),mp.matrix([T,i*i*r*(1-alpha*T)]))
            return list(map(float,[temp,power]))
        if fid=='D14-F02':
            return [float(mp.sin(2*mp.pi*a['mode']*(i-a['courant']*a['steps'])/a['cells'])) for i in range(p['cells'])]
        if fid=='D15-F01':
            # Independent linear system for all layer coefficients, matching T and kT'.
            ls=p['layers'];N=len(ls);z=[mp.mpf(0)]
            for l in ls:z.append(z[-1]+mp.mpf(l['thickness']))
            k=[mp.mpf(l['conductivity']) for l in ls];Q=a['heat'];A=mp.matrix(2*N);b=mp.matrix(2*N,1)
            A[0,1]=1;b[0]=a['cold'];A[1,2*N-2]=z[-1];A[1,2*N-1]=1;b[1]=a['hot']+Q*z[-1]**2/(2*k[-1])
            for i in range(N-1):
                j=2+2*i;x=z[i+1];A[j,2*i]=x;A[j,2*i+1]=1;A[j,2*i+2]=-x;A[j,2*i+3]=-1;b[j]=Q*x*x/2*(1/k[i]-1/k[i+1])
                A[j+1,2*i]=k[i];A[j+1,2*i+2]=-k[i+1]
            coeff=mp.lu_solve(A,b);vertices=np.asarray(out['geometry']['vertices_m']);tet=np.asarray(out['geometry']['tetrahedra']);centers=vertices[tet,2].mean(axis=1)
            zs=list(map(float,z));indices=np.clip(np.searchsorted(zs,centers,side='right')-1,0,N-1)
            return [float(Q*mp.mpf(float(x))-k[int(i)]*coeff[2*int(i)]) for x,i in zip(centers,indices)]
        if fid=='D03-F03':
            vt=mp.mpf(8.617333262145e-05)*a['temperature']
            return [float(a['alpha_f']*a['ies']*mp.expm1(a['vbe']/vt)-a['ics']*mp.expm1(a['vbc']/vt))]
        if fid=='D03-F17':
            ut=mp.mpf(1.380649e-23)*a['temperature']/mp.mpf(1.602176634e-19)
            f=lambda v:mp.log1p(mp.exp((a['kappa']*(a['vg']-a['vth'])-v)/(2*ut)))**2
            return [float(a['ispec']*(f(a['vs'])-f(a['vd'])))]
        if fid=='D09-F09':
            g=a['gamma'];pts=p['points'];return [float(g*sum(mp.log(sum(mp.exp(mp.mpf(x[j])/g) for x in pts)*sum(mp.exp(-mp.mpf(x[j])/g) for x in pts)) for j in range(2)))]
        if fid=='D17-F15':
            return [float((1+a['area']*a['density']/a['alpha'])**(-a['alpha']))]
        if fid=='D19-F19':
            gap=a['incumbent']-a['mean']-a['xi'];sig=a['sigma']
            if not sig:return [float(max(gap,0))]
            z=gap/sig
            return [float(gap*mp.erfc(-z/mp.sqrt(2))/2+sig*mp.exp(-z*z/2)/mp.sqrt(2*mp.pi))]
        if fid=='D12-F15':
            R,L,C,I,V=(a[x] for x in ('r','l','c','load','voltage'))
            # Solve voltage second-order ODE via characteristic roots; no matrix exponential.
            d=R/(2*L);w2=1/(L*C)-d*d;eq=V-R*I;u0=V-eq;ud=-I/C
            def voltage(t: '_EDAAny') -> '_EDAAny':
                w=mp.sqrt(abs(w2));B=ud+d*u0
                if w2>0:return eq+mp.exp(-d*t)*(u0*mp.cos(w*t)+B*mp.sin(w*t)/w)
                if w2<0:return eq+mp.exp(-d*t)*(u0*mp.cosh(w*t)+B*mp.sinh(w*t)/w)
                return eq+mp.exp(-d*t)*(u0+B*t)
            return [float(voltage(mp.mpf(t))) for t in out['series']['time_s']]
        raise KeyError(fid)
