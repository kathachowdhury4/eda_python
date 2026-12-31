"""Independent six-face PML point dipole benchmarks, full vector rotations."""
import itertools,json,time,math
from pathlib import Path
from eda.upgrade073.open_maxwell import solve
from eda.upgrade073.reference import grade
from eda.workflow031 import run,verify

def spec(component,er,mr=1.):
    n=56;c=n//2;h=.00075;scale=math.sqrt(er*mr);axes=[i for i in range(3) if i!=component]
    def point(axis,offset):
        p=[c]*3;p[axis]+=offset;return p
    return {'shape':[n]*3,'spacing_m':[h]*3,'epsilon_r':er,'mu_r':mr,'background_er':er,'background_mr':mr,'pml_cells':9,'steps':610,'source':{'point':[c]*3,'component':component,'amplitude':1.,'frequency_hz':10e9/scale,'pulse_width_s':4e-11*scale,'delay_s':1.6e-10*scale},'probes':[{'name':'equator8','point':point(axes[0],8),'component':component},{'name':'equator13','point':point(axes[0],13),'component':component},{'name':'axis13','point':point(component,13),'component':component},{'name':'cross13','point':point(axes[1],13),'component':component},{'name':'negative13','point':point(axes[0],-13),'component':component}],'frequencies_hz':[f/scale for f in (8e9,10e9,12e9)]}
def main():
    dest=Path('reports/upgrade073');dest.mkdir(parents=True,exist_ok=True);rows=[];start=time.perf_counter()
    for component,er,mr in [(c,e,1.) for c,e in itertools.product(range(3),(1.,2.25))]+[(2,1.5,1.8)]:
        p=spec(component,er,mr);r=solve(**p);g=grade(r,'equator8',er,mr);row={'component':component,'epsilon_r':er,'mu_r':mr,'minimum_grade':g['minimum_grade'],'comparisons':g['rows'],'late_probe_fraction':max(r['late_probe_fraction'].values()),'late_energy_fraction':r['late_energy_fraction']};rows.append(row)
        print(component,er,mr,row['minimum_grade'],row['late_probe_fraction'],flush=True)
    allgrade=[x['grade'] for r in rows for x in r['comparisons']]
    summary={'cases':len(rows),'complex_field_comparisons':len(allgrade),'passed_95':sum(x>=95 for x in allgrade),'minimum_grade':min(allgrade),'cell_count':56**3,'maximum_late_probe_fraction':max(x['late_probe_fraction'] for x in rows),'max_late_energy_fraction':max(x['late_energy_fraction'] for x in rows),'elapsed_s':time.perf_counter()-start,'scope':'Six-face split-field PML; independent continuum point-dipole complex field ratios across three orientations and dielectric/magnetic media'}
    (dest/'validation.json').write_text(json.dumps(rows,indent=2));(dest/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    out=dest/'e2e'
    if not out.exists():
        p=spec(2,1.);p['store_every']=200
        r=run({'kind':'open_maxwell_3d','project':{'mode':'homogeneous_reference','parameters':p,'anchor_probe':'equator8'}},out)
        (dest/'e2e_summary.json').write_text(json.dumps({'result':r,'verification':verify(out)},indent=2))
    return int(summary['passed_95']!=len(allgrade))
if __name__=='__main__':raise SystemExit(main())
