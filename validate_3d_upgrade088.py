"""Independent analytical checks of scoped 3D capabilities."""
import base64,json,math,tempfile,sys
from pathlib import Path
import cadquery as cq
from scipy.constants import mu_0,c
from eda.upgrade088 import cadmesh,rf
def main(out):
    evidence={}
    with tempfile.TemporaryDirectory() as d:
        for name,shape,ref in [('cube',cq.Workplane('XY').box(4,4,4),64e-9),('sphere',cq.Workplane('XY').sphere(3),4*math.pi*.003**3/3)]:
            p=Path(d)/(name+'.step');cq.exporters.export(shape,str(p))
            r=cadmesh.convex_tets(base64.b64encode(p.read_bytes()).decode(),'step',.03,.12)
            error=abs(r['mesh_volume_m3']-ref)/ref
            evidence[name]={'volume_m3':r['mesh_volume_m3'],'analytic_volume_m3':ref,'grade':100*(1-error),'cells':len(r['tets']),'scope':r['scope']}
            assert evidence[name]['grade']>=95
        p=Path(d)/'hollow.step';cq.exporters.export(cq.Workplane('XY').box(6,6,6).cut(cq.Workplane('XY').box(2,2,2)),str(p))
        from eda.errors import ValidationError
        try:cadmesh.convex_tets(base64.b64encode(p.read_bytes()).decode(),'step')
        except ValidationError:evidence['cavity_rejected']=True
        else:raise AssertionError('Cavity erroneously accepted')
    r=rf.multimode([.04,.025,.018],[6,5,5],8e9,[['TE',1,0],['TE',0,1],['TE',2,0],['TE',1,1],['TM',1,1]],order=2)
    evidence['five_mode_waveguide']={k:r[k] for k in ('grade','relative_error','reciprocity','unitarity_error','linear_residual','free_dofs','cells','scope')}
    assert r['grade']>=95 and max(r['reciprocity'],r['unitarity_error'],r['linear_residual'])<1e-7
    f=1e9;ref=mu_0*c*(2*math.pi*f/c)**2/(12*math.pi)
    r=rf.radiated_power([[0,0,0]],[[0,0,1]],[[0,0,0]],f,[12,24,48])
    actual=r['history'][-1]['power_W'];grade=100*(1-abs(actual/ref-1));assert grade>=95
    evidence['dipole']={'grade':grade,'power_W':actual,'analytic_power_W':ref,'scope':'Prescribed point current, not solved antenna'}
    evidence['scope']='Analytic numerical grades; no independent physical/lab or foundry certification.'
    Path(out).write_text(json.dumps(evidence,indent=2));print(json.dumps(evidence))
if __name__=='__main__':main(sys.argv[1])
