"""Hierarchical netlist independent analytic transfer and noise validation."""
import itertools,math,json,time
from pathlib import Path
import numpy as np
from eda.upgrade072.netlist import parse
from eda.upgrade072.analysis import run_analyses,KB
from eda.compact_research import MODELS
from eda.upgrade070.reference import observables,dc,ac,grade,bias_names
from eda.workflow031 import run,verify

def main():
    dest=Path('reports/upgrade072');dest.mkdir(parents=True,exist_ok=True);t0=time.perf_counter();rows=[]
    for R,L,C in itertools.product((100.,1e3,10e3),(1e-6,1e-3),(1e-12,1e-9,1e-6)):
        text=f""".title nested series RLC
.param r={R:.12g} l={L:.12g} c={C:.12g}
.subckt branch a b params: rr=1k ll=1u cc=1n
R1 a mid {{rr}}
L1 mid b {{ll}}
C1 b 0 {{cc}}
.ends branch
.subckt wrapper a b params: rr=1k ll=1u cc=1n
X1 a b branch rr={{rr}} ll={{ll}} cc={{cc}}
.ends wrapper
V1 in 0 DC 1 AC 1
X1 in out wrapper rr={{r}} ll={{l}} cc={{c}}
.ac dec 3 1k 100meg
.noise out V1 dec 3 1k 100meg
.op
.dc V1 -1 1 0.25
.end"""
        p=parse(text);r=run_analyses(p);gs=[]
        for a,n in zip(r['ac_1']['rows'],r['noise_2']['rows']):
            w=2*math.pi*a['frequency_hz'];expected=1/(1-w*w*L*C+1j*w*R*C);v=a['node_voltages']['out']
            gs.extend([grade(complex(v['real_v'],v['imag_v']),expected,1e-15),grade(n['output_noise_psd_v2_hz'],4*KB*300*R*abs(expected)**2,1e-40)])
        gs.extend([grade(x['node_voltages_v']['out'],x['sweep_value'],1e-9) for x in r['dc_4']['rows']])
        rows.append({'kind':'nested_RLC','R':R,'L':L,'C':C,'comparisons':len(gs),'passed':sum(g>=95 for g in gs),'minimum_grade':min(gs)})
    for fid,m in MODELS.items():
        p=m.params(None);a,b=bias_names(p);g,v=p[a],p[b];R=100.;supply=float(v+R*observables(fid,p,g,v)[0]);dev='Q' if a=='vbe' else 'M'
        text=f""".model dut RCD {fid}
.subckt stage g d s
R1 s d {R}
{dev}1 d g 0 dut
.ends stage
Vg g 0 DC {g} AC .01
Vs s 0 {supply}
X1 g d s stage
.op
.ac lin 3 1000 1meg
.end"""
        result=run_analyses(parse(text),{'g':g,'s':supply,'d':v-.01});vr=dc(fid,p,g,supply,R,(v-.04,v+.04));freq=[x['frequency_hz'] for x in result['ac_2']['rows']]
        expected=ac(fid,p,g,vr,R,0.,freq,.01);got=[complex(row['node_voltages']['d']['real_v'],row['node_voltages']['d']['imag_v']) for row in result['ac_2']['rows']]
        gs=[grade(result['op_1']['node_voltages_v']['d'],vr,1e-9)]+[grade(x,y,1e-12) for x,y in zip(got,expected)]
        rows.append({'kind':'nested_compact_device','family_id':fid,'comparisons':len(gs),'passed':sum(g>=95 for g in gs),'minimum_grade':min(gs)})
    summary={'netlists':len(rows),'reduced_device_families':len(MODELS),'total_comparisons':sum(x['comparisons'] for x in rows),'passed_95':sum(x['passed'] for x in rows),'minimum_grade':min(x['minimum_grade'] for x in rows),'elapsed_s':time.perf_counter()-t0,'scope':'Nested parameterized netlists, analytic RLC voltage and Johnson noise, DC continuation plus independent reduced-device load-line/AC reference'}
    (dest/'validation.json').write_text(json.dumps(rows,indent=2));(dest/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    out=dest/'e2e'
    if not out.exists():
        text=""".title nested RC step and noise
.subckt RC a b params: r=1k c=1n
R1 a b {r}
C1 b 0 {c}
.ends RC
V1 in 0 DC 0 AC 1 PWL(0 0 1n 1)
X1 in out RC r=2k
.op
.ac dec 4 1k 10meg
.noise out V1 dec 4 1k 10meg
.tran 100n 10u
.dc V1 0 2 .25
.end"""
        result=run({'kind':'hierarchical_spice_research','project':{'netlist':text}},out);(dest/'e2e_summary.json').write_text(json.dumps({'result':result,'manifest':verify(out)},indent=2))
    return int(summary['passed_95']!=summary['total_comparisons'])
if __name__=='__main__':raise SystemExit(main())
