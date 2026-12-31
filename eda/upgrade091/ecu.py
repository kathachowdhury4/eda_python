"""Bounded SIL/MIL benchmark and HIL observation comparator.
Synthetic sensor/thermal monitor only; no production ECU or physical HIL.
"""
from typing import Any as _EDAAny
import hashlib,math,shutil,subprocess,tempfile
from pathlib import Path
from ..spec import require

C_SOURCE=r"""
#include <stdint.h>
#include <stdio.h>
int main(void) {
    long long t, temp, valid, reset;
    int fault=0, alarm=0; long long last=-1;
    while(scanf("%lld %lld %lld %lld",&t,&temp,&valid,&reset)==4) {
        if(t<=last) return 2;
        if(reset && valid && temp<=75) fault=0;
        if(!valid || temp>=95) fault=1;
        if(fault) alarm=1;
        else if(temp>=80) alarm=1;
        else if(temp<=75) alarm=0;
        last=t;
        printf("%lld %d %d\n",t,fault,alarm);
    }
    return ferror(stdin)||ferror(stdout)?3:0;
}
"""
def _inputs(samples: 'list[_EDAAny]') -> 'list[_EDAAny]':
    require(type(samples) is list and 1<=len(samples)<=100000,"Observation count")
    last=-1
    for s in samples:
        require(type(s) is dict and set(s)=={'tick','temperature_C','valid','reset'} and type(s['tick']) is int and last<s['tick']<=10**12 and type(s['temperature_C']) is int and -100<=s['temperature_C']<=250 and type(s['valid']) is bool and type(s['reset']) is bool,"Sensor sample")
        last=s['tick']
    return samples

def mil(samples: '_EDAAny') -> 'list[_EDAAny]':
    f=False;a=False;out=[]
    for s in _inputs(samples):
        temp=s['temperature_C'];v=s['valid']
        # State transition written as declarative truth expressions, separate
        # from imperative compiled native implementation.
        f=(f and not (s['reset'] and v and temp<=75)) or not v or temp>=95
        a=f or temp>=80 or (a and temp>75)
        out.append(dict(tick=s['tick'],fault=f,alarm=a))
    return out

def sil_mil(samples: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    samples=_inputs(samples);reference=mil(samples)
    compiler=shutil.which('cc');require(compiler is not None,"Native C compiler unavailable")
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);src=p/'monitor.c';src.write_text(C_SOURCE);exe=p/'monitor'
        build=subprocess.run([compiler,'-std=c11','-O2','-Wall','-Wextra','-Werror',str(src),'-o',str(exe)],capture_output=True,text=True,timeout=30)
        require(build.returncode==0,"Native fixture build failed")
        data=''.join(f"{s['tick']} {s['temperature_C']} {int(s['valid'])} {int(s['reset'])}\n" for s in samples)
        result=subprocess.run([str(exe)],input=data,capture_output=True,text=True,timeout=30)
        require(result.returncode==0,"Native fixture execution failed")
        rows=[]
        for line in result.stdout.splitlines():
            t,f,a=map(int,line.split());require(f in (0,1) and a in (0,1),"Native monitor state");rows.append(dict(tick=t,fault=bool(f),alarm=bool(a)))
        require(len(rows)==len(reference),"Native output count")
        version=subprocess.run([compiler,'--version'],capture_output=True,text=True,timeout=10).stdout.splitlines()[0]
        mismatches=[r['tick'] for r,s in zip(reference,rows) if r!=s]
        return dict(samples=len(rows),grade=100*(1-len(mismatches)/len(rows)),mismatches=mismatches,compiler=version,source_sha256=hashlib.sha256(C_SOURCE.encode()).hexdigest(),binary_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),trace=rows,physical_hil_executed=False,scope="Native C SIL versus Python MIL synthetic monitor fixture only")
def hil_compare(samples: '_EDAAny',observations: 'list[_EDAAny]',tick_period_s: '_EDAAny',maximum_latency_s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    expected=mil(samples);require(type(observations) is list and len(observations)==len(expected) and math.isfinite(tick_period_s) and tick_period_s>0 and math.isfinite(maximum_latency_s) and maximum_latency_s>=0,"HIL trace contract")
    mismatch=[];latencies=[]
    for r,e in zip(observations,expected):
        require(set(r)=={'tick','fault','alarm','observed_s','uncertainty_s'} and type(r['tick']) is int and type(r['fault']) is bool and type(r['alarm']) is bool and all(type(r[k]) in (int,float) and math.isfinite(r[k]) for k in ('observed_s','uncertainty_s')) and r['uncertainty_s']>=0,"HIL observation")
        delay=r['observed_s']-e['tick']*tick_period_s;latencies.append(delay)
        if any(r[k]!=e[k] for k in ('tick','fault','alarm')) or delay-r['uncertainty_s']<0 or delay+r['uncertainty_s']>maximum_latency_s:mismatch.append(e['tick'])
    return dict(passed=not mismatch,mismatches=mismatch,grade=100*(1-len(mismatch)/len(expected)),maximum_measured_latency_s=max(latencies),physical_provenance_verified=False,scope="Trace comparison only; independent physical rig evidence and timing calibration required")
