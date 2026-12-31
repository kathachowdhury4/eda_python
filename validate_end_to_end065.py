"""End-to-end sealed project execution and artifact reopen checks."""
import json,time,xml.etree.ElementTree as XML
from pathlib import Path
import numpy as np
from eda.workflow031 import run,verify
from eda.upgrade058.yee import C0,Z0
P=Path('reports/upgrade064/e2e_viewer');P.mkdir(parents=True,exist_ok=True)
shape=[32,5,5];spacing=[.002]*3;x=np.arange(shape[0]);E=np.zeros((3,*shape));H=E.copy();E[1]=np.exp(-.5*((x-12)/3)**2)[:,None,None];H[2]=np.exp(-.5*((x-11.5)/3)**2)[:,None,None]/Z0
tcshape=[8,9,10];potential=np.broadcast_to(np.linspace(.001,.019,tcshape[0])[:,None,None],tcshape).tolist()
specs={
'model_selector':dict(kind='model_discovery',project=dict(mode='card',family_id='D08-F02',include_source=True)),
'exact_family_upgrade':dict(kind='model_upgrade',project=dict(family_id='D08-F02',parameters=dict(functions=[dict(name=f'f{i}',inputs=['a','b']) for i in range(50)],max_inputs=2))),
'research_device':dict(kind='compact_research_upgrade',project=dict(mode='dc_ac',parameters=dict(fid='D03-F12',parameters={'vgs':1.3,'vds':.7},frequency_hz=1e9))),
'coupled_device':dict(kind='compact_research_upgrade',project=dict(mode='electrothermal_transient',parameters=dict(fid='D03-F11',parameters={'vgs':1.1},supply_v=2.,load_ohm=1000.,capacitance_f=1e-10,thermal_resistance_k_w=150.,thermal_capacitance_j_k=1e-5,ambient_k=300.,dt_s=1e-6,controls=[1.1,1.2,1.3,1.15],initial_node_v=1.,initial_temperature_k=300.))),
'maxwell_wave':dict(kind='maxwell_transient_3d',project=dict(mode='plane_wave',parameters=dict(shape=[8,9,10],spacing=[.001,.0014,.0018],epsilon_r=2.,mu_r=1.,courant=.8,steps=25,mode=[1,2,1],polarization=[1.,.5,.2],store_every=5))),
'maxwell_absorber':dict(kind='maxwell_transient_3d',project=dict(mode='split_pml',parameters=dict(shape=shape,spacing=spacing,epsilon_r=1.,mu_r=1.,courant=.8,steps=40,thickness=[7,0,0],target_reflection=1e-5,initial_e=E.tolist(),initial_h_a_m=H.tolist()))),
'tcad_equilibrium':dict(kind='tcad_equilibrium_3d',project=dict(mode='manufactured',parameters=dict(shape=[8]*3,lengths_m=[1e-6]*3))),
'tcad_transport':dict(kind='tcad_carrier_transport_3d',project=dict(parameters=dict(shape=tcshape,lengths_m=[1e-6]*3,potential_v=potential,temperature_k=300.,mobility_m2_vs=.04,carrier='electron',contacts={'x_min':dict(potential_v=0.,density_m3=1e18),'x_max':dict(potential_v=.02,density_m3=2e18)}))),
}
rows=[]
for name,spec in specs.items():
    d=P/name
    if d.exists():
        v=verify(d);rows.append(dict(case=name,passed=v['verified'],artifacts=v['count'],scope='previous sealed result reopened'));continue
    t=time.monotonic()
    try:
        result=run(spec,d);v=verify(d)
        for f in d.glob('*.vti'):
            tree=XML.parse(f);assert tree.getroot().attrib['type']=='ImageData'
        actual=result['result'];passed=v['verified']
        if name=='exact_family_upgrade':passed=passed and actual['selected']=='upgrade'
        rows.append(dict(case=name,passed=bool(passed),artifacts=v['count'],seconds=time.monotonic()-t,manifest_sha256=v['manifest_sha256']))
    except Exception as e:rows.append(dict(case=name,passed=False,error=f'{type(e).__name__}: {e}'))
(P.parent/'e2e_viewer_summary.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2));assert all(r['passed'] for r in rows)
