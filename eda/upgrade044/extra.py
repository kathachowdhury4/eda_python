"""Process transport, timing and power improvements."""
from typing import Any as _EDAAny
import math
from bisect import bisect_right
from fractions import Fraction
import numpy as np
from scipy.special import logsumexp
from ..spec import require, positive, nonnegative, result
from ..transport_advanced import KB_EV
from ..digital import order
from ..upgrade038.numeric import product


def fermi(energies: '_EDAAny',fermi: '_EDAAny',temperature: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(temperature=temperature);require(1<=len(energies)<=10000,'energy samples')
    t=(np.longdouble(fermi)-np.asarray(energies,dtype=np.longdouble))/(np.longdouble(KB_EV)*temperature)
    occ=np.exp(-np.logaddexp(np.longdouble(0),-t)).astype(float)
    return result(dict(mid_occupation=occ[len(occ)//2]),dict(energy_ev=energies,occupation=occ))


def implant(energy: '_EDAAny',cutoff: '_EDAAny',fraction: '_EDAAny',mean_free_path: '_EDAAny',ions: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(energy=energy,cutoff=cutoff,mean_free_path=mean_free_path)
    require(0<fraction<1 and cutoff<energy and 1<=ions<=20000,'stopping bounds')
    ratio=(cutoff-energy)/energy
    log_ratio=math.log1p(ratio) if ratio>=-.5 else math.log(cutoff)-math.log(energy)
    q=log_ratio/math.log1p(-fraction);n=math.ceil(q)
    if abs(q-round(q))<1e-10 and 0<round(q)<=10000:
        j=int(round(q));n=j if Fraction(energy)*(1-Fraction(fraction))**j<=Fraction(cutoff) else j+1
    require(1<=n<=10000 and ions*n<=2e6,'trajectory budget')
    s=np.random.default_rng(seed).gamma(n,mean_free_path,size=ions);counts,bins=np.histogram(s,bins=30)
    return result(dict(implanted=int(counts.sum()),mean_depth_m=s.mean(),analytic_mean_m=n*mean_free_path,collisions=n),histogram=counts,bin_edges_m=bins)


def levelset(points: '_EDAAny',initial: '_EDAAny',velocity: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(time=time);require(2<=len(points)<=10000 and all(a<b for a,b in zip(points,points[1:])),'grid')
    interface=Fraction(initial)+Fraction(velocity)*Fraction(time)
    return result(dict(interface_m=float(interface)),dict(points=points,phi=[float(Fraction(x)-interface) for x in points]))


def interp(x: '_EDAAny',y: '_EDAAny',z: '_EDAAny') -> 'float':
    i=max(0,min(len(x)-2,bisect_right(x,z)-1));w=(np.longdouble(z)-x[i])/(np.longdouble(x[i+1])-x[i])
    return float((1-w)*np.longdouble(y[i])+w*np.longdouble(y[i+1]))


def nldm(slew: '_EDAAny',load: '_EDAAny',table: '_EDAAny',query: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(slew)>=2 and len(load)>=2 and len(query)==2 and all(b>a for a,b in zip(slew,slew[1:])) and all(b>a for a,b in zip(load,load[1:])),'axis order')
    require(len(table)==len(slew) and all(len(row)==len(load) for row in table) and slew[0]<=query[0]<=slew[-1] and load[0]<=query[1]<=load[-1],'lookup bounds')
    i=min(len(slew)-2,bisect_right(slew,query[0])-1)
    z=[interp(load,table[j],query[1]) for j in (i,i+1)]
    return result(dict(delay=interp(slew[i:i+2],z,query[0])))


def ccs(times: '_EDAAny',currents: '_EDAAny',capacitance: '_EDAAny',threshold: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(capacitance=capacitance,threshold=threshold);require(2<=len(times)==len(currents)<=10000 and min(currents)>=0 and all(a<b for a,b in zip(times,times[1:])),'waveform')
    t=np.asarray(times,dtype=np.longdouble);i=np.asarray(currents,dtype=np.longdouble);dt=np.diff(t);charge=(i[:-1]+i[1:])*dt/2
    cum=np.r_[np.longdouble(0),np.cumsum(charge)];q=np.longdouble(capacitance)*threshold
    require(cum[-1]>=q,'threshold not reached');j=int(np.searchsorted(cum,q,side='left'))-1;j=max(0,j)
    # Normalize time to segment length and solve the monotone quadratic.
    w=(q-cum[j])/dt[j];a=i[j];d=i[j+1]-a
    tau=2*w/(a+np.sqrt(max(np.longdouble(0),a*a+2*d*w))) if w else 0.
    return result(dict(crossing_s=float(t[j]+tau*dt[j]),final_v=float(cum[-1]/capacitance)))


def ocv(delays: '_EDAAny',early: '_EDAAny',late: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(early=early,late=late);require(early<=late and 1<=len(delays)<=10000 and min(delays)>=0,'derating')
    a=math.fsum(delays);return result(dict(early_ns=early*a,late_ns=late*a))


def aocv(depths: '_EDAAny',depth_derates: '_EDAAny',distances: '_EDAAny',distance_derates: '_EDAAny',depth: '_EDAAny',distance: '_EDAAny',delay: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(delay=delay)
    def factor(x: '_EDAAny',y: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
        require(2<=len(x)==len(y)<=1000 and all(a<b for a,b in zip(x,x[1:])) and min(y)>0 and x[0]<=z<=x[-1],'derate table')
        return interp(x,y,z)
    return result(dict(derated_delay=product([delay,factor(depths,depth_derates,depth),factor(distances,distance_derates,distance)])))


def vectorless(net: '_EDAAny',probabilities: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(set(probabilities)==set(net['inputs']) and all(0<=v<=1 for v in probabilities.values()),'input probabilities')
    p=dict(probabilities)
    def union(v: '_EDAAny') -> '_EDAAny':
        if any(x==1 for x in v):return 1.
        return -math.expm1(math.fsum(math.log1p(-x) for x in v))
    for g in order(net):
        v=[p[x] for x in g['args']];op=g['op']
        if op in ('AND','NAND'):
            x=math.prod(v) if op=='AND' else union([1-x for x in v])
        elif op in ('OR','NOR'):
            x=union(v) if op=='OR' else math.prod(1-x for x in v)
        elif op=='XOR':
            # Incremental probability of odd parity avoids subtracting near-one product.
            x=0.
            for y in v:x=x*(1-y)+(1-x)*y
        else:x=v[0] if op=='BUF' else 1-v[0]
        p[g['id']]=x
    return result(dict(first_output_probability=p[net['outputs'][0]]),probabilities=p)


def glitch(trace: '_EDAAny',capacitance: '_EDAAny',voltage: '_EDAAny',duration: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(duration=duration);nonnegative(capacitance=capacitance,voltage=voltage);require(2<=len(trace)<=10000 and all(x in (0,1) for x in trace),'binary trace')
    n=bytes(map(int,trace)).count(b'\x00\x01');return result(dict(rises=n,power_w=product([n,capacitance,voltage,voltage],[duration])))


def pdn_z(r: '_EDAAny',l: '_EDAAny',c: '_EDAAny',frequencies: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(r=r,l=l,c=c);require(1<=len(frequencies)<=1000 and min(frequencies)>0,'frequencies')
    w=np.asarray(frequencies,dtype=np.longdouble)*np.longdouble(2*math.pi);R=np.longdouble(r);L=np.longdouble(l);C=np.longdouble(c)
    # Z=(R+jwL)/(1-w²LC+jwRC), evaluated in wide exponent.
    z=np.hypot(R,w*L)/np.hypot(1-w*w*L*C,w*R*C);z=z.astype(float)
    return result(dict(first_magnitude=z[0]),dict(frequency_hz=frequencies,impedance_ohm=z))
