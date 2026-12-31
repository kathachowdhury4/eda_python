"""Evidence-gated scoped progress; never reclassifies external certification."""
import csv,json,sys
from pathlib import Path
from collections import Counter
from eda.upgrade090.evidence import ROLES
MAP={
'084-07':('process.parameter_audit','test_process','Independent rectangular intersection W/L comparison, U084 typed process; no licensed deck'),
'084-10':('process.parameter_audit','test_process','Independent geometric dimension comparator + local LVS; not external foundry DRC/LVS correlation'),
'085-01':('external.bsim3_calibrate','test_bsim3','Actual Xyce BSIM3 calibration on synthetic curves, held-out bias points; no foundry data'),
'086-10':('measurements.s_compare','test_measurements','Touchstone v1 complex matrix/impedance/grid comparison; no measured S dataset'),
'088-10':('external.xyce_electrothermal','test_xyce','Independent Xyce lumped electrothermal analogue; no laboratory or distributed field reference'),
'089-10':('external.xyce_rc','test_xyce','Independent Xyce transient waveform/threshold comparison; bounded RC only'),
'090-10':('external.formal_sat','test_formal','Independent SymPy DPLL2 SAT equivalence cross-check, bounded combinational gates'),
'092-10':('measurements.dfm_compare','test_measurements','Typed violation identity comparator tested on fixtures; no fabricator data'),
'093-10':('measurements.photonic_spectrum','test_measurements','Wavelength/power spectrum comparator; no measured spectrum'),
'094-10':('measurements.process_device_curves','test_measurements','Geometry/temperature/bias keyed current comparison; no measured process/device data'),
'097-10':('measurements.bus_trace','test_measurements','Per-packet latency and offered-load comparison; no measured vehicle trace'),
'098-10':('measurements.accelerated_life','test_measurements','Black-law held-out stress/lifetime calibration on synthetic data; no accelerated-life measurements'),
}
def build(out):
    from eda.upgrade090.project import OPS
    log=Path('reports/upgrade090/regression.log').read_text()
    if not log.rstrip().endswith('OK') or not Path('reports/upgrade090/resume_tests.log').read_text().rstrip().endswith('OK'):raise RuntimeError('Regression or resume tests not passing')
    r=json.loads(Path('../../outputs/eda089/EDA_U089_Gap_Register.json').read_text())
    evidence=[]
    for x in r:
        k=x['id'].removeprefix('N085-')
        if k in ROLES:
            evidence.append(dict(id=x['id'],requirement=x['requirement'],required_roles='; '.join(sorted(ROLES[k])),intake_contract_test='passed (research fixture)',external_qualification='not supplied; not certified'))
        if k in MAP:
            op,test,scope=MAP[k];assert op in OPS and x['status']=='Open'
            mod,fn=op.split('.');x.update(status='Scoped progress verified',code=f'eda/upgrade090/{mod}.py::{fn}',evidence=f'{test}; {scope}',grade=None)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/'EDA_U090_Gap_Register.json').write_text(json.dumps(r,indent=2))
    with (out/'EDA_U090_Gap_Register.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
    with (out/'EDA_U090_External_Evidence_Requirements.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(evidence[0]));w.writeheader();w.writerows(evidence)
    print(Counter(x['status'] for x in r),f'{len(evidence)} external intake contracts')
if __name__=='__main__':build(sys.argv[1])
