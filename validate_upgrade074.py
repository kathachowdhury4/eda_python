"""Independent network scattering validation covering unequal ports and fixtures."""
import itertools,math,json,time
from pathlib import Path
import numpy as np
from eda.upgrade074.network import multiport,from_abcd,deembed,cascade,mixed_mode
from eda.upgrade074.touchstone import export,parse
from eda.workflow031 import run,verify

def array(r):return np.array(r['s_real'])+1j*np.array(r['s_imag'])
def grade(a,b):return float(100*max(0.,1-np.max(abs(a-b)/np.maximum(abs(b),1e-9))))
def main():
    d=Path('reports/upgrade074');d.mkdir(parents=True,exist_ok=True);rows=[];t0=time.perf_counter();freq=[1e6,1e7,1e8,2e8,3e8]
    for R,L,z1,z2 in itertools.product((10.,100.),(1e-9,1e-6),(25.,50.),(50.,75.)):
        spec={'ports':[{'node':'a','reference_ohm':z1},{'node':'b','reference_ohm':z2}],'elements':[{'name':'r','kind':'R','a':'a','b':'x','value':R},{'name':'l','kind':'L','a':'x','b':'b','value':L}],'frequencies_hz':freq}
        r=multiport(spec)
        for row in r['rows']:
            X=R+2j*math.pi*row['frequency_hz']*L;den=z1+z2+X;ref=np.array([[(z2+X-z1)/den,2*math.sqrt(z1*z2)/den],[2*math.sqrt(z1*z2)/den,(z1+X-z2)/den]])
            rows.append({'kind':'unequal_reference_series_RL','grade':grade(array(row),ref),'passive':row['passive']})
    for a,L,z in itertools.product((0.,.2,.9),(.05,.15),(25.,50.,75.)):
        spec={'ports':[{'node':n,'reference_ohm':z} for n in ('a','b','c','d')],'elements':[{'name':name,'kind':'TL','a':node1,'b':node2,'impedance_ohm':z,'length_m':L,'velocity_m_s':2e8,'attenuation_np_m':a} for name,node1,node2 in [('p','a','c'),('n','b','d')]],'frequencies_hz':freq}
        for row in multiport(spec)['rows']:
            val=np.exp(-L*(a+2j*math.pi*row['frequency_hz']/2e8));ref=np.zeros((4,4),complex);ref[2,0]=ref[0,2]=ref[3,1]=ref[1,3]=val
            actual=array(row);M,_,_=mixed_mode(actual,[z]*4,[[0,1],[2,3]])
            rows.append({'kind':'four_port_matched_lines','grade':min(grade(actual,ref),grade(M,ref)),'passive':row['passive']})
    for f in freq:
        w=2*math.pi*f;z=50.
        for r,l,c in itertools.product((10.,50.),(1e-9,10e-9),(1e-12,10e-12)):
            L=np.array([[1,5+1j*w*l],[0,1]]);R=np.array([[1,0],[1j*w*c,1]])
            # independent chain products, DUT is a series resistor
            D=np.array([[1,r],[0,1]],complex);M=L@D@R
            expected=np.array([[r/(2*z+r),2*z/(2*z+r)],[2*z/(2*z+r),r/(2*z+r)]])
            actual=deembed(from_abcd(M,z),from_abcd(L,z),from_abcd(R,z),z)
            rows.append({'kind':'fixture_deembedding','grade':grade(actual,expected),'passive':True})
    summary={'comparisons':len(rows),'passed_95':sum(r['grade']>=95 for r in rows),'minimum_grade':min(r['grade'] for r in rows),'elapsed_s':time.perf_counter()-t0,'scope':'Independent unequal-reference series RL, four-port line and mixed-mode, lossy/lossless propagation, two-port fixture removal.'}
    (d/'validation.json').write_text(json.dumps(rows,indent=2));(d/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    out=d/'e2e'
    if not out.exists():
        rr=run({'kind':'multiport_rf_network','project':{'mode':'network','parameters':{'network':spec,'mixed_mode_pairs':[[0,1],[2,3]]}}},out)
        (d/'e2e_summary.json').write_text(json.dumps({'result':rr,'verification':verify(out)},indent=2))
    return int(summary['passed_95']!=len(rows))
if __name__=='__main__':raise SystemExit(main())
