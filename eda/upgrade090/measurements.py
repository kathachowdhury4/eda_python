"""Strict reference-data import and uncertainty-aware comparisons.
The parser never claims the data came from an independent measurement.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,re
import numpy as np
from ..spec import require

def touchstone(text: 'str',ports: 'int') -> 'dict[_EDAAny, _EDAAny]':
    """Touchstone v1 RI, MA and DB, frequency scaled to Hz; full column-major S."""
    require(type(text) is str and len(text)<=10_000_000 and type(ports) is int and 1<=ports<=16,"Touchstone input")
    option=None;vals=[]
    for raw in text.splitlines():
        line=raw.split('!',1)[0].strip()
        if not line:continue
        if line.startswith('#'):
            require(option is None and not vals,"Option must precede data")
            tokens=line[1:].upper().split();require(len(tokens)==5 and tokens[0] in ('HZ','KHZ','MHZ','GHZ') and tokens[1]=='S' and tokens[2] in ('RI','MA','DB') and tokens[3]=='R',"Supported Touchstone v1 option")
            z=float(tokens[4]);require(math.isfinite(z) and z>0,"Reference impedance");option=(tokens[0],tokens[2],z)
        else:
            require(option is not None and not line.startswith('['),"Explicit option and Touchstone v1 required")
            vals.extend(float(x.replace('D','E').replace('d','e')) for x in line.split())
    width=1+2*ports*ports;require(option and len(vals)>0 and len(vals)%width==0,"Touchstone record size")
    unit,fmt,z=option;rows=np.asarray(vals,float).reshape(-1,width);require(np.isfinite(rows).all(),"Finite S data")
    f=rows[:,0]*{'HZ':1,'KHZ':1e3,'MHZ':1e6,'GHZ':1e9}[unit];require(np.all(f>=0) and np.all(np.diff(f)>0),"Monotonic frequency")
    a,b=rows[:,1::2],rows[:,2::2]
    if fmt=='RI':s=a+1j*b
    else:
        if fmt=='MA':require(np.all(a>=0),"Negative magnitude")
        s=(a if fmt=='MA' else 10**(a/20))*np.exp(1j*np.deg2rad(b))
    s=s.reshape(-1,ports,ports).transpose(0,2,1);require(np.isfinite(s).all(),"S matrix overflow")
    return dict(frequency_hz=f.tolist(),z0_ohm=z,ports=ports,S_real=s.real.tolist(),S_imag=s.imag.tolist(),scope='Touchstone v1 full matrix; source provenance separate')
def s_compare(reference: '_EDAAny',actual: '_EDAAny',absolute_tolerance: '_EDAAny',frequency_tolerance: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    require(reference['ports']==actual['ports'] and reference['z0_ohm']==actual['z0_ohm'] and absolute_tolerance>=0 and frequency_tolerance>=0,"S basis/impedance mismatch")
    f=np.asarray(reference['frequency_hz']);g=np.asarray(actual['frequency_hz']);require(f.shape==g.shape and len(f)>0 and np.all(abs(f-g)<=frequency_tolerance),"Frequency grid mismatch")
    def convert(x: '_EDAAny') -> '_EDAAny':
        a=np.asarray(x['S_real'],float);b=np.asarray(x['S_imag'],float);require(a.shape==b.shape==(len(f),x['ports'],x['ports']) and np.isfinite(a).all() and np.isfinite(b).all(),"Complex matrix");return a+1j*b
    a,b=convert(reference),convert(actual);err=abs(a-b)
    return dict(maximum_complex_error=float(err.max()),relative_rms_error=float(np.linalg.norm(err)/max(np.linalg.norm(a),1e-30)),passed=bool(np.all(err<=absolute_tolerance)),samples=len(f),scope='aligned S-parameter comparator; no measurement provenance inferred')
def compare_samples(reference: 'list[_EDAAny]',actual: 'list[_EDAAny]',tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Rows have explicit IDs, units, reference uncertainty, actual uncertainty.
    Conservative worst-bound absolute error; no implicit regridding or units."""
    require(type(reference) is list and type(actual) is list and len(reference)>0 and len(reference)<=100000 and tolerance>=0,"Comparison budget")
    def index(rows: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        out={}
        for r in rows:
            require(set(r)=={'id','unit','value','uncertainty'} and isinstance(r['id'],str) and r['id'] not in out and isinstance(r['unit'],str) and r['unit'] and math.isfinite(r['value']) and math.isfinite(r['uncertainty']) and r['uncertainty']>=0,"Measurement schema");out[r['id']]=r
        return out
    a,b=index(reference),index(actual);missing=sorted(set(a)-set(b));extra=sorted(set(b)-set(a));rows=[]
    for k in sorted(set(a)&set(b)):
        x,y=a[k],b[k];require(x['unit']==y['unit'],"Measurement unit mismatch")
        error=abs(x['value']-y['value'])+x['uncertainty']+y['uncertainty'];rows.append(dict(id=k,worst_error=error,passed=error<=tolerance))
    return dict(rows=rows,missing=missing,extra=extra,passed=not missing and not extra and bool(rows) and all(x['passed'] for x in rows),scope='bounded uncertainty comparison; no independent measurement asserted')
def dfm_compare(reference: '_EDAAny',actual: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    def keys(seq: '_EDAAny') -> 'set[_EDAAny]':
        out=set()
        for x in seq:
            require(set(x)=={'rule','layer','geometry_id'} and all(isinstance(v,str) and v for v in x.values()),"DFM violation schema")
            k=(x['rule'],x['layer'],x['geometry_id']);require(k not in out,"Duplicate violation");out.add(k)
        return out
    a,b=keys(reference),keys(actual);tp=len(a&b)
    return dict(matched=tp,missed=sorted(a-b),extra=sorted(b-a),precision=tp/len(b) if b else float(not a),recall=tp/len(a) if a else 1.,passed=a==b,scope='exact caller-supplied DFM violation identity, no fab signoff')
def gpu_status() -> 'dict[_EDAAny, _EDAAny] | None':
    try:
        import cupy as cp
        n=cp.cuda.runtime.getDeviceCount()
        return dict(available=n>0,device_count=n,scope='runtime probe only')
    except Exception as e:_eda_handled_error(e);return dict(available=False,device_count=0,reason=type(e).__name__,scope='CUDA validation unavailable')

def bus_trace(reference: '_EDAAny',actual: '_EDAAny',capacity_bps: '_EDAAny',window_s: '_EDAAny',tolerance_s: '_EDAAny',load_tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Per-packet ID/time/size comparison plus measured-window offered load.
    This is traffic accounting, not ECU or road-vehicle certification.
    """
    require(capacity_bps>0 and window_s>0 and tolerance_s>=0 and load_tolerance>=0,"Bus trace bounds")
    def index(rows: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        out={}
        for r in rows:
            require(set(r)=={'id','sent_s','received_s','bits'} and r['id'] not in out and 0<=r['sent_s']<=r['received_s']<=window_s and type(r['bits']) is int and r['bits']>0,"Trace row")
            out[r['id']]=r
        return out
    a,b=index(reference),index(actual);require(a and b,"Empty trace")
    rows=[]
    for k in sorted(set(a)&set(b)):
        x,y=a[k],b[k];e=abs((x['received_s']-x['sent_s'])-(y['received_s']-y['sent_s']))
        rows.append(dict(id=k,latency_error_s=e,passed=e<=tolerance_s and x['bits']==y['bits']))
    load=lambda z:sum(r['bits'] for r in z.values())/(window_s*capacity_bps)
    la,lb=load(a),load(b)
    return dict(rows=rows,reference_load=la,actual_load=lb,missing=sorted(set(a)-set(b)),extra=sorted(set(b)-set(a)),passed=set(a)==set(b) and all(r['passed'] for r in rows) and abs(la-lb)<=load_tolerance,scope='caller supplied trace comparison; independent measurement not inferred')
def accelerated_life(stress_K: '_EDAAny',current_density: '_EDAAny',lifetime_s: '_EDAAny',heldout: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Black-law log-linear fit with separate held-out validation rows."""
    T,J,L=map(lambda a:np.asarray(a,float),(stress_K,current_density,lifetime_s));h=np.asarray(heldout,bool)
    require(T.ndim==1 and T.shape==J.shape==L.shape==h.shape and len(T)>=6 and np.isfinite(T).all() and np.isfinite(J).all() and np.isfinite(L).all() and np.all(T>0) and np.all(J>0) and np.all(L>0) and h.sum()>0 and (~h).sum()>=3,"Accelerated life data")
    X=np.column_stack([np.ones(len(T)),np.log(J),1/(8.617333262e-5*T)]);require(np.linalg.matrix_rank(X[~h])==3,"Unidentifiable stress experiment")
    p=np.linalg.lstsq(X[~h],np.log(L[~h]),rcond=None)[0];pred=np.exp(X[h]@p);err=float(np.linalg.norm(pred-L[h])/np.linalg.norm(L[h]))
    require(np.isfinite(pred).all(),"Lifetime overflow")
    return dict(prefactor=float(np.exp(p[0])),current_exponent=float(-p[1]),activation_eV=float(p[2]),heldout_grade=100*max(0,1-err),heldout_relative_error=err,training_points=int((~h).sum()),heldout_points=int(h.sum()),scope='held-out Black-law calibration; no independently measured accelerated-life data supplied')

def photonic_spectrum(reference: '_EDAAny',actual: '_EDAAny',tolerance_dB: '_EDAAny',wavelength_tolerance_m: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Aligned wavelength/power transmission data and insertion-loss error."""
    require(tolerance_dB>=0 and wavelength_tolerance_m>=0 and len(reference)==len(actual)>0,"Spectrum grid")
    r=np.asarray(reference,float);a=np.asarray(actual,float);require(r.shape==a.shape==(len(reference),2) and np.isfinite(r).all() and np.isfinite(a).all() and np.all(r[:,0]>0) and np.all(np.diff(r[:,0])>0) and np.all(abs(r[:,0]-a[:,0])<=wavelength_tolerance_m) and np.all(r[:,1]>0) and np.all(a[:,1]>0),"Spectrum units/grid/power")
    loss=10*np.log10(a[:,1]/r[:,1]);return dict(samples=len(a),maximum_insertion_loss_error_dB=float(abs(loss).max()),passed=bool(np.max(abs(loss))<=tolerance_dB),scope='aligned power-spectrum comparison; no measurement provenance inferred')
def process_device_curves(reference: '_EDAAny',actual: '_EDAAny',current_floor_A: '_EDAAny',relative_tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Compare current at explicit (geometry, temperature, Vgs, Vds) keys."""
    require(current_floor_A>0 and relative_tolerance>=0,"Current tolerance")
    def index(rows: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        out={}
        for r in rows:
            require(set(r)=={'geometry','temperature_K','vgs_V','vds_V','ids_A'} and r['temperature_K']>0 and all(math.isfinite(r[k]) for k in ('temperature_K','vgs_V','vds_V','ids_A')),"Device measurement row")
            key=(r['geometry'],r['temperature_K'],r['vgs_V'],r['vds_V']);require(key not in out,"Duplicate device bias");out[key]=r['ids_A']
        return out
    a,b=index(reference),index(actual);require(a and b,"Empty device curves")
    rows=[]
    for k in sorted(set(a)&set(b)):
        error=abs(a[k]-b[k])/max(abs(a[k]),current_floor_A);rows.append(dict(key=k,relative_error=error,passed=error<=relative_tolerance))
    return dict(missing=sorted(set(a)-set(b)),extra=sorted(set(b)-set(a)),rows=rows,passed=set(a)==set(b) and all(r['passed'] for r in rows),scope='explicit process/bias identity comparator; actual measured cards and provenance remain required')
