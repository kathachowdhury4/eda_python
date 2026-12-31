"""Physical-to-circuit bridge: positive pairwise capacitors from Maxwell C."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import numpy as np
from .capacitance import require,extract
from .geometry import compile_geometry
from ..upgrade070.mna import Circuit,valid

def stamp_capacitors(result: '_EDAAny',node_map: 'dict[_EDAAny, _EDAAny]',prefix: 'str'='PEX') -> 'tuple[_EDAAny, ...]':
    order=result['electrode_order'];C=np.asarray(result['maxwell_matrix_f'],dtype=float)
    require(type(node_map) is dict and set(node_map)=={str(k) for k in order} and all(valid(x) for x in node_map.values()) and len(set(node_map.values()))==len(order) and node_map[str(result['ground_label'])]=='0','Distinct electrode-to-circuit node mapping with reference 0')
    require(C.shape==(len(order),len(order)) and np.isfinite(C).all(),'Matrix shape')
    scale=float(np.max(abs(C)));require(scale>0,'Nonzero Maxwell matrix')
    require(np.max(abs(C-C.T))<=1e-7*scale and np.max(abs(C.sum(axis=0)))<=1e-7*scale and np.all(np.diag(C)>0),'Reciprocal conservative Maxwell matrix required')
    out=[];rebuilt=np.zeros_like(C)
    for i in range(len(order)):
        for j in range(i+1,len(order)):
            c=-float((C[i,j]+C[j,i])/2)
            require(c>=-scale*1e-8,'Negative pair capacitor')
            if c<=scale*1e-12:continue
            out.append({'name':f'{prefix}_{order[i]}_{order[j]}','kind':'C','a':node_map[str(order[i])],'b':node_map[str(order[j])],'value':c})
            rebuilt[i,i]+=c;rebuilt[j,j]+=c;rebuilt[i,j]-=c;rebuilt[j,i]-=c
    error=float(np.max(abs(rebuilt-C))/scale);require(error<=1e-7,'Pair capacitor matrix reconstruction')
    return out,error

def coupled_circuit(geometry: '_EDAAny',circuit: 'dict[_EDAAny, _EDAAny]',node_map: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    labels,eps=compile_geometry(geometry)
    e=extract(labels,eps,geometry['spacing_m'],geometry['ground_label'],boundary=geometry['boundary'],voltages_v=geometry['voltages_v'])
    caps,error=stamp_capacitors(e,node_map)
    require(type(circuit) is dict and set(circuit)=={'elements','devices'} and type(circuit['elements']) is list,'Circuit schema')
    result={'elements':circuit['elements']+caps,'devices':circuit['devices']}
    Circuit(result)  # Fail closed on name collision or unconnected electrode.
    return e,result,error,caps

@_eda_instrument("upgrade071.coupling.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    import csv,json
    from pathlib import Path
    from ..workflow031 import seal
    from ..upgrade070.project import execute as circuit_execute
    from ..structured_viewer064 import html
    from tempfile import TemporaryDirectory
    require(type(project) is dict and set(project)=={'geometry','circuit','electrode_node_map','analyses'},'Extracted coupled circuit project schema')
    e,c,error,caps=coupled_circuit(project['geometry'],project['circuit'],project['electrode_node_map'])
    d=Path(dest);d.mkdir()
    with TemporaryDirectory(dir=d.parent) as temp:
        tmp=Path(temp)/'circuit';summary=circuit_execute({'circuit':c,'analyses':project['analyses']},tmp)
        for p in tmp.iterdir():
            if p.name!='manifest.json':(d/f'circuit_{p.name}').write_bytes(p.read_bytes())
    (d/'project.json').write_text(json.dumps(project,indent=2,allow_nan=False))
    (d/'extraction.json').write_text(json.dumps(e,allow_nan=False))
    (d/'extracted_capacitors.json').write_text(json.dumps(caps,indent=2))
    fields={'Potential (V)':e['potential_v'],'Electric magnitude (V/m)':np.linalg.norm(e['electric_v_m'],axis=0)}
    (d/'viewer.html').write_text(html(e['shape'],e['spacing_m'],fields,title='Coupled 3D capacitance and circuit extraction'))
    seal(d);return {'circuit':summary,'capacitance_matrix_f':e['maxwell_matrix_f'],'extracted_capacitors':len(caps),'matrix_reconstruction_error':error,'scope':'Quasi-static physical capacitance extraction linked to RLC and reduced-device MNA; no full-wave or foundry signoff'}
