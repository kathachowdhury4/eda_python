"""Bounded model-in-loop battery/vehicle controller and abstract CAN scheduling.
No physical ECU, AUTOSAR conformance, ADAS safety or real CAN bitstream claim.
All units SI; battery current positive for discharge.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse
from pathlib import Path
from .spec import require

def finite(x: '_EDAAny') -> '_EDAAny':
    return type(x) in (int,float) and math.isfinite(x)
def positive(x: '_EDAAny') -> '_EDAAny':return finite(x) and x>0

def battery_run(spec: '_EDAAny') -> 'dict[str, _EDAAny]':
    keys={'capacity_ah','r0_ohm','r1_ohm','c1_f','ocv_empty_v','ocv_full_v','initial_soc','initial_polarization_v','dt_s','current_a'}
    require(isinstance(spec,dict) and set(spec)==keys,'Battery model schema')
    for k in ('capacity_ah','r0_ohm','r1_ohm','c1_f','dt_s'):require(positive(spec[k]),k)
    require(all(finite(spec[k]) for k in ('ocv_empty_v','ocv_full_v','initial_soc','initial_polarization_v')),'Battery values')
    require(0<spec['ocv_empty_v']<spec['ocv_full_v'] and 0<=spec['initial_soc']<=1,'Battery bounds')
    currents=spec['current_a'];require(isinstance(currents,list) and 0<len(currents)<=100000 and all(finite(i) for i in currents),'Battery current series')
    q=spec['capacity_ah']*3600;dt=spec['dt_s'];r0=spec['r0_ohm'];r1=spec['r1_ohm'];c=spec['c1_f'];tau=r1*c
    require(all(positive(x) for x in (q,tau)),'Battery parameter range')
    a=math.exp(-dt/tau);one_minus_a=-math.expm1(-dt/tau);soc=spec['initial_soc'];v=spec['initial_polarization_v'];rows=[];charge=0.
    for step,i in enumerate(currents,1):
        soc-=i*dt/q;require(0<=soc<=1,'SOC outside model domain')
        v=a*v+one_minus_a*r1*i;ocv=spec['ocv_empty_v']+(spec['ocv_full_v']-spec['ocv_empty_v'])*soc
        terminal=ocv-r0*i-v;require(positive(terminal),'Invalid terminal voltage')
        charge+=i*dt;rows.append({'time_s':step*dt,'soc':soc,'polarization_v':v,'terminal_v':terminal,'current_a':i,'ohmic_heat_w':i*i*r0})
    closure=abs(q*(spec['initial_soc']-soc)-charge)
    require(closure<=1e-7*max(q,abs(charge),1),'Charge balance')
    return {'scope':'first-order Thevenin cell, linear OCV, ZOH current, isothermal','history':rows,'charge_balance_error_c':closure,'final_soc':soc}

def can_schedule(spec: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'bitrate_bps','frames'},'CAN schedule schema')
    bitrate=spec['bitrate_bps'];frames=spec['frames']
    require(type(bitrate)==int and bitrate>0,'Bitrate');require(isinstance(frames,list) and 0<len(frames)<=10000,'Frames')
    data=[]
    for k,f in enumerate(frames):
        require(isinstance(f,dict) and set(f)=={'identifier','release_s','deadline_s','duration_bits'},'Frame schema')
        require(type(f['identifier'])==int and 0<=f['identifier']<=2047,'11-bit identifier')
        require(finite(f['release_s']) and f['release_s']>=0 and positive(f['deadline_s']) and type(f['duration_bits'])==int and f['duration_bits']>0,'Frame timing')
        data.append((k,f))
    data.sort(key=lambda p:(p[1]['release_s'],p[0]));import heapq
    waiting=[];t=0.;n=0;out=[]
    while n<len(data) or waiting:
        if not waiting and n<len(data):t=max(t,data[n][1]['release_s'])
        while n<len(data) and data[n][1]['release_s']<=t+1e-15:
            k,f=data[n];heapq.heappush(waiting,(f['identifier'],f['release_s'],k,f));n+=1
        _,_,k,f=heapq.heappop(waiting);start=t;t+=f['duration_bits']/bitrate
        out.append({'frame_index':k,'identifier':f['identifier'],'start_s':start,'finish_s':t,'response_s':t-f['release_s'],'deadline_met':t-f['release_s']<=f['deadline_s']+1e-15})
    return {'scope':'nonpreemptive fixed-priority CAN abstraction; caller supplies on-wire bit budget; no error frames or detailed bit encoding','schedule':out,'deadline_misses':sum(not x['deadline_met'] for x in out),'finish_s':t}

def mil_controller(spec: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'soc_min','voltage_min_v','max_discharge_a','samples'},'Control schema')
    limit=spec['max_discharge_a'];smin=spec['soc_min'];vmin=spec['voltage_min_v']
    require(positive(limit) and positive(vmin) and finite(smin) and 0<=smin<1,'Controller parameters')
    samples=spec['samples'];require(isinstance(samples,list) and 0<len(samples)<=100000,'Samples')
    out=[]
    for x in samples:
        require(isinstance(x,dict) and set(x)=={'soc','voltage_v','requested_a','sensor_valid'} and type(x['sensor_valid'])==bool,'Sample schema')
        require(all(finite(x[k]) for k in ('soc','voltage_v','requested_a')) and 0<=x['soc']<=1 and x['voltage_v']>=0 and x['requested_a']>=0,'Sample bounds')
        permit=x['sensor_valid'] and x['soc']>smin and x['voltage_v']>vmin
        out.append({'command_a':min(limit,x['requested_a']) if permit else 0.,'inhibit':not permit})
    return {'scope':'illustrative discharge limiter MIL executable model, not production BMS/VCU safety logic','outputs':out}

@_eda_instrument("automotive_simulation.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'battery','network','controller'},'Automotive project schema')
    result={'battery':battery_run(spec['battery']),'network':can_schedule(spec['network']),'controller':mil_controller(spec['controller'])}
    dest=Path(dest);require(not dest.exists(),'Destination must not exist');dest.mkdir(parents=True)
    for name,obj in (('project.json',spec),('results.json',result)):(dest/name).write_text(json.dumps(obj,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2))
    return result
@_eda_instrument("automotive_simulation.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)

def sil_compare(spec: '_EDAAny',library_path: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Run compiled native host software on the same input vectors as the MIL model."""
    import ctypes
    reference=mil_controller(spec)
    lib=ctypes.CDLL(str(Path(library_path).resolve()));f=lib.limiter
    f.argtypes=[ctypes.c_double]*3+[ctypes.c_int]+[ctypes.c_double]*3+[ctypes.POINTER(ctypes.c_double)]
    f.restype=ctypes.c_int
    native=[]
    for s in spec['samples']:
        command=ctypes.c_double()
        status=f(s['soc'],s['voltage_v'],s['requested_a'],int(s['sensor_valid']),spec['soc_min'],spec['voltage_min_v'],spec['max_discharge_a'],ctypes.byref(command))
        require(status in (0,1),'Compiled limiter rejected valid input')
        native.append({'command_a':command.value,'inhibit':status==1})
    require(native==reference['outputs'],'MIL/SIL mismatch')
    return {'scope':'compiled native C software-in-loop limiter, not ECU target binary','matched_vectors':len(native),'outputs':native,'binary_sha256':hashlib.sha256(Path(library_path).read_bytes()).hexdigest()}

if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
