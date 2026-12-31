"""Independent continuum plate, coax and spherical parasitic validation."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from eda.upgrade071.capacitance import extract,EPS0,FACES
from eda.upgrade071.geometry import plate_stack,compile_geometry
from eda.upgrade071.reference import stack_reference,grade
from eda.upgrade071.coupling import stamp_capacitors
from eda.workflow031 import run,verify

def main():
    d=Path('reports/upgrade071');d.mkdir(parents=True,exist_ok=True);rows=[];t0=time.perf_counter();b={f:'insulated' for f in FACES}
    for n,er1,er2 in itertools.product((6,12,22),(1.5,4.,12.),(2.5,8.)):
        p=dict(shape=[n,n+1,15],spacing=[.5e-6,.7e-6,.9e-6],layers=[[5,er1],[5,er2],[5,er1]],electrodes=[[0,1],[6,2],[14,3]])
        spec=plate_stack(**p);lab,er=compile_geometry(spec);r=extract(lab,er,p['spacing'],1);g=grade(r,stack_reference(**p))
        rows.append({'case':'three_electrode_multilayer_stack','shape':p['shape'],'permittivity':[er1,er2],'grade':g['minimum_grade'],'unknowns':r['dielectric_unknowns'],'reciprocity':r['reciprocity_error'],'energy_error':r['stored_energy_relative_error']})
    # Coax and concentric spherical shell: independently analytic curved
    # continuum references. Grid staircasing is measured, not hidden.
    for kind,n,er0 in [(k,n,er) for k,ns in [('coax',(48,80,128)),('sphere',(32,48,52))] for n in ns for er in (2.,6.)]:
        h=1e-6/n;a=.20e-6;rad=.43e-6
        if kind=='coax':
            shape=(n,n,4);L=4*h
            x=(np.arange(n)+.5)*h-.5e-6;X,Y=np.meshgrid(x,x,indexing='ij')
            radius=np.broadcast_to(np.sqrt(X**2+Y**2)[:,:,None],shape)
            expected=2*math.pi*EPS0*er0*L/math.log(rad/a)
        else:
            shape=(n,n,n);x=(np.arange(n)+.5)*h-.5e-6;X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
            radius=np.sqrt(X**2+Y**2+Z**2);expected=4*math.pi*EPS0*er0*a*rad/(rad-a)
        lab=np.zeros(shape,dtype=np.int16);lab[radius>=rad]=1;lab[radius<=a]=2
        r=extract(lab,np.full(shape,er0),[h]*3,1,boundary=b);actual=r['ground_reduced_capacitance_f'][0][0];g=100*max(0.,1-abs(actual-expected)/expected)
        rows.append({'case':kind,'shape':shape,'permittivity':er0,'actual_f':actual,'reference_f':expected,'grade':g,'unknowns':r['dielectric_unknowns'],'reciprocity':r['reciprocity_error'],'energy_error':r['stored_energy_relative_error'],'solver':r['linear_solver']})
        print(kind,n,er0,g,r['dielectric_unknowns'],flush=True)
    # Coarse-grid values retained even if below 95; don't call them passed.
    refined=[r for r in rows if r['case']=='three_electrode_multilayer_stack' or (r['case']=='sphere' and r['shape'][0]==52) or (r['case']=='coax' and r['shape'][0]==128)]
    summary={'total_cases':len(rows),'total_passing_95':sum(r['grade']>=95 for r in rows),'minimum_all_grid_grade':min(r['grade'] for r in rows),'refined_cases':len(refined),'refined_passing_95':sum(r['grade']>=95 for r in refined),'minimum_refined_grade':min(r['grade'] for r in refined),'maximum_dielectric_unknowns':max(r['unknowns'] for r in rows),'elapsed_s':time.perf_counter()-t0,'scope':'Independent continuum multilayer exact plate and curved coaxial/spherical capacitance; coarse voxel staircase error retained, custom device geometry not certified.'}
    (d/'validation.json').write_text(json.dumps(rows,indent=2));(d/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    p=dict(shape=[12,10,18],spacing=[1e-6]*3,layers=[[6,2.],[6,4.],[6,3.]],electrodes=[[0,1],[8,2],[17,3]])
    spec=plate_stack(**p)
    for name,request in [('extraction',{'kind':'capacitance_extraction_3d','project':{'mode':'plate_stack','parameters':p}}),('coupled',{'kind':'coupled_capacitance_circuit','project':{'geometry':spec,'circuit':{'elements':[{'name':'V','kind':'V','a':'s','b':'0','value':0.,'waveform':[[0.,0.],[1e-13,1.]],'ac_magnitude':1.},{'name':'Ra','kind':'R','a':'s','b':'a','value':100.},{'name':'Rb','kind':'R','a':'b','b':'0','value':100.}],'devices':[]},'electrode_node_map':{'1':'0','2':'a','3':'b'},'analyses':[{'name':'ac','kind':'ac','parameters':{'frequencies_hz':[1e9,1e11,1e13]}},{'name':'step','kind':'transient','parameters':{'duration_s':1e-12,'dt_s':1e-14}}]}})]:
        out=d/name
        if not out.exists():
            result=run(request,out);(d/f'{name}_summary.json').write_text(json.dumps({'result':result,'verification':verify(out)},indent=2))
    return int(summary['refined_passing_95']!=summary['refined_cases'])
if __name__=='__main__':raise SystemExit(main())
