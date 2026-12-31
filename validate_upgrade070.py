"""Execute independent circuit grade campaign and shared project workflow."""
import itertools,json,time,pathlib
import numpy as np
from eda.compact_research import MODELS
from eda.upgrade070 import reference as ref
from eda.upgrade070.mna import Circuit
from eda.workflow031 import run,verify

def elem(name,kind,a,b,value,**kw):return dict(name=name,kind=kind,a=a,b=b,value=value,**kw)
def make(fid,p,g,supply,r,cap,gac=.01,wave=None):
    a,b=ref.bias_names(p);parameters={k:v for k,v in p.items() if k not in (a,b)}
    return {'elements':[elem('Vg','V','g','0',g,ac_magnitude=gac,**({'waveform':wave} if wave else {})),elem('Vs','V','s','0',supply),elem('R','R','s','d',r),elem('C','C','d','0',cap)],'devices':[{'name':'M','family_id':fid,'terminals':['g','d','0'],'parameters':parameters}]}

def main():
    dest=pathlib.Path('reports/upgrade070');dest.mkdir(parents=True,exist_ok=True);rows=[];wave_rows=[];freq=[1e3,1e6,1e8,1e10];start=time.perf_counter()
    for fid,m in MODELS.items():
        p=m.params(None);a,b=ref.bias_names(p);g0,v0=p[a],p[b]
        # Independently calculated supply from the high precision reference, then
        # separate root solution and candidate perturbed initial guess.
        for go,vo,r in itertools.product((-.03,0.,.03),(-.08,0.,.08),(20.,100.,500.)):
            g=g0+go;v=v0+vo;cap=1e-9
            supply=float(v+r*ref.observables(fid,p,g,v)[0])
            vr=ref.dc(fid,p,g,supply,r,(v-.04,v+.04))
            spec=make(fid,p,g,supply,r,cap)
            initial={'g':g,'d':v-.01,'s':supply}
            c=Circuit(spec);_,_,d=c.dc(initial);out=d['node_voltages_v']['d'];ar=ref.ac(fid,p,g,vr,r,cap,freq,.01)
            ac=c.ac(freq,initial);z=[complex(row['node_voltages']['d']['real_v'],row['node_voltages']['d']['imag_v']) for row in ac['rows']]
            dg=ref.grade(out,vr,1e-9);ag=ref.grade(z,ar,1e-10)
            rows.append({'family_id':fid,'control_voltage_v':g,'target_output_v':v,'r_ohm':r,'grade_dc':dg,'grade_ac':ag,'max_residual':d['max_absolute_residual'],'actual_dc_v':out,'reference_dc_v':vr,'frequency_grades':[ref.grade(x,y,1e-10) for x,y in zip(z,ar)]})
        r=100.;cap=1e-9;tr=r*cap;end=5*tr;g1=g0+.015;supply=float(v0+r*ref.observables(fid,p,g0,v0)[0])
        spec=make(fid,p,g0,supply,r,cap,wave=[[0.,g0],[tr,g1]])
        initial={'g':g0,'s':supply,'d':v0}
        result=Circuit(spec).transient(end,tr/8,initial,rtol=2e-5,atol_v=1e-8,atol_a=1e-11)
        points=[row['time_s'] for row in result['rows']];actual=[row['node_voltages_v']['d'] for row in result['rows']]
        expected=ref.transient(fid,p,g0,g1,supply,r,cap,tr,end,v0,points)
        # Normalize the waveform difference to the actual voltage excursion,
        # not the large DC offset that could conceal transient errors.
        ext=max(np.max(np.abs(expected-v0)),1e-8)
        tg=ref.grade(np.asarray(actual)-v0,expected-v0,ext)
        wave_rows.append({'family_id':fid,'grade':tg,'accepted_steps':result['accepted_steps'],'rejected_steps':result['rejected_steps'],'max_absolute_error_v':float(np.max(abs(np.asarray(actual)-expected))),'reference_excursion_v':float(ext)})
        print(fid,'dc/ac min',min(min(x['grade_dc'],x['grade_ac']) for x in rows if x['family_id']==fid),'transient',tg,flush=True)
    all_grades=[g for row in rows for g in [row['grade_dc'],*row['frequency_grades']]]+[row['grade'] for row in wave_rows]
    summary={'families':len(MODELS),'dc_cases':len(rows),'ac_frequency_cases':len(rows)*len(freq),'transient_cases':len(wave_rows),'total_comparisons':len(all_grades),'passed_95':sum(x>=95 for x in all_grades),'minimum_grade':min(all_grades),'elapsed_s':time.perf_counter()-start,'scope':'Independent high-precision reduced-device oracle, scalar DC load line, finite-difference complex AC and separately integrated nonlinear charge ODE; not calibrated SPICE/foundry validation.'}
    (dest/'dc_ac_validation.json').write_text(json.dumps(rows,indent=2));(dest/'transient_validation.json').write_text(json.dumps(wave_rows,indent=2));(dest/'summary.json').write_text(json.dumps(summary,indent=2))
    output=dest/'e2e'
    if not output.exists():
        project={'circuit':spec,'analyses':[{'name':'operating_point','kind':'dc','parameters':{'initial_node_voltages':initial}},{'name':'frequency','kind':'ac','parameters':{'initial_node_voltages':initial,'frequencies_hz':freq}},{'name':'waveform','kind':'transient','parameters':{'initial_node_voltages':initial,'duration_s':end,'dt_s':tr/8}}]}
        r=run({'kind':'nonlinear_compact_circuit','project':project},output);(dest/'e2e_summary.json').write_text(json.dumps({'workflow':r,'verification':verify(output)},indent=2))
    print(summary,flush=True);return int(summary['passed_95']!=len(all_grades))
if __name__=='__main__':raise SystemExit(main())
