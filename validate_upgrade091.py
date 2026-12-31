"""U091 gap register and reproducible qualification evidence assembly.
The status of the four code-side work packages is distinct from the actual
externally dependent industrial requirements. No external signoff is fabricated.
"""
import csv,json,re,sys,hashlib,collections
from pathlib import Path
from eda.upgrade090.evidence import ROLES
MAP={
 '084-01':('foundry.licensed_layout','test_signed_deck','Signed typed declarative DRC/LVS deck bound to process identity, design, license authorization, revision and expiry; synthetic authorization only.'),
 '088-08':('fv3d.solve','test_budget_and_gpu; test_independent_heterogeneous; test_scale_3d; test_live_runtime','Memory-budgeted matrix-free CPU/CUDA PCG and live field pipeline; actual CPU and independent sparse-LU verification, CUDA device unavailable.'),
 '095-10':('ecu.sil_mil','test_mil_sil_hil','Native compiled C SIL compared with separate Python MIL on 3,000 synthetic sensor transitions; HIL trace comparator tested; no physical HIL rig.'),
 '096-10':('assessment.review_release','test_trace','Signed external review bound to current release design and test artifact hashes, independent roster checks, no actual independent ISO assessor.'),
}
EXTERNAL_STILL_REQUIRED={
 '084-01':'Foundry-issued licensed deck, scoped authorization and actual deck correlation',
 '088-08':'CUDA device identity, memory trace and CPU/GPU independent comparison under workload',
 '095-10':'Independent real target ECU SIL/MIL/HIL report and hardware timing trace',
 '096-10':'Independent qualified functional-safety assessment, actual scope and reviewer',
 '099-01':'Authorized foundry PDK package with revision and licensed access',
 '099-02':'Foundry layer map, GDS datatypes and independent verification',
 '099-03':'Authorized model cards, provenance and independent SPICE execution',
 '099-04':'Foundry corners, voltage/temperature mapping and revision',
 '099-05':'Foundry golden inverter decks and results',
 '099-06':'Foundry ring oscillator reference and timing correlation',
 '099-07':'Foundry DRC test structures and reference results',
 '099-08':'Foundry SRAM statistical samples and independent correlations',
 '099-09':'Foundry PEX signoff reference and comparison',
 '099-10':'Foundry acceptance document and trusted signatory',
 '100-04':'Independent external reference coverage for all physics families',
 '100-08':'Independent coupled multimodel reference campaign',
 '100-10':'Independent release-grade review and acceptance decision',
}
def test_count(log):
    txt=Path(log).read_text();assert txt.rstrip().endswith('OK'),f'Nonpassing suite: {log}'
    m=re.search(r'Ran (\d+) tests? in ',txt);assert m;return int(m.group(1))
def build(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);root=Path('reports/upgrade091')
    regression=test_count(root/'regression.log');new=test_count(root/'new_tests.log');replay_tests=test_count(root/'replay_tests.log')
    old=json.loads(Path('../../outputs/eda090/EDA_U090_Gap_Register.json').read_text());remaining=[]
    for x in old:
        i=x['id'].removeprefix('N085-')
        if i in MAP:
            op,test,note=MAP[i];assert x['status']=='Open';module,fn=op.split('.')
            x.update(status='Scoped progress verified',evidence=f'{test}; {note}',code=f'eda/upgrade091/{module}.py::{fn}',grade=None)
        if i in EXTERNAL_STILL_REQUIRED:
            remaining.append(dict(id=x['id'],requirement=x['requirement'],implementation_status=x['status'],external_qualification='not obtained',required_external_evidence=EXTERNAL_STILL_REQUIRED[i],intake_roles='; '.join(sorted(ROLES[i]))))
    assert collections.Counter(x['status'] for x in old)=={'Scoped progress verified':187,'Blocked external':13}
    (out/'EDA_U091_Gap_Register.json').write_text(json.dumps(old,indent=2))
    for name,rows in [('EDA_U091_Gap_Register.csv',old),('EDA_U091_External_Qualification_Still_Required.csv',remaining)]:
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    ev={p.stem:json.loads(p.read_text()) for p in sorted(root.glob('*.json'))};ev['regression_tests_passed']=regression;ev['new_tests_passed']=new;ev['replay_tests_passed']=replay_tests
    ev['ga_batch_replay']=json.loads((root/'replay_ga.log').read_text().splitlines()[-1])
    ev['scope']='Actual scoped simulated/analytic/direct-LU and native compiled comparisons; not full industry or foundry qualification.'
    (out/'EDA_U091_3D_And_Engineering_Qualification_Evidence.json').write_text(json.dumps(ev,indent=2,allow_nan=False))
    (out/'EDA_U091_Regression.log').write_text((root/'regression.log').read_text()+'\n'+(root/'new_tests.log').read_text()+'\n'+(root/'replay_tests.log').read_text())
    print(dict(regression=regression,new=new,replay_tests=replay_tests,scoped=187,external_only=13,full_external_requirements_still_unmet=len(remaining)))
if __name__=='__main__':build(sys.argv[1])
