"""Keep the original 200 industrial requirements and scoped progress explicit."""
import json,csv
from pathlib import Path
MAP={
'081-01':('digital.generated_clock','test_digital_timing','Clock ratios, phase and latency; no arbitrary SDC propagation'),
'081-06':('digital.recovery_removal','test_digital_timing','Recovery/removal timing for explicit edges'),
'081-07':('digital.gate_enable','test_digital_timing','Explicit high-interval enable violation checks'),
'082-04':('digital.crosstalk_windows','test_digital_timing','Aggressor alignment windows; not capacitance waveform signoff'),
'085-05':('electronics.covariance','test_device_measured_kernels','Sample covariance extraction given user data; no foundry calibration'),
'085-08':('electronics.flicker_fit','test_device_measured_kernels','Log-linear measured PSD fit; no trap physics'),
'086-02':('cad.describe','test_cad_curved_brep','Curved OCCT B-rep tessellation; not curved volume Maxwell discretization'),
'086-03':('electronics.rectangular_modes','test_rf_network','Rectangular longitudinal TE mode orthogonality/cutoffs'),
'086-05':('electronics.impedance','test_rf_network','Good-conductor skin depth and surface impedance'),
'086-06':('dispersive.solve','test_debye_relaxation','Single-pole isotropic Debye ADE; not anisotropic material fit'),
'086-07':('electronics.passivity_projection','test_rf_network','Discrete S-matrix contraction; broadband causality unverified'),
'087-01':('cad.describe','test_cad_curved_brep','STEP curved B-rep through OCCT, cylinder analytic volume'),
'087-02':('cad.describe','test_iges_and_nonconvex_intersection','IGES cylinder reconstruction through OCCT; arbitrary trimmed surface round-trip not certified'),
'087-03':('cad.boolean','test_iges_and_nonconvex_intersection','Non-convex solid intersection benchmark; general Boolean robustness not certified'),
'087-05':('cad.describe','test_cad_curved_brep','Angular/chord tessellation of curved B-rep, manifold healing'),
'087-06':('geometry.graded_tets','test_graded_tets','Conforming graded Cartesian tetra cells; arbitrary B-rep grading unverified'),
'087-09':('geometry.quadratic_jacobians','test_curved_jacobian','Sampled 10-node isoparametric Jacobian, global positivity not certified'),
'088-01':('coupled.solve','test_monolithic_energy','Monolithic coupled DC electrical/thermal Newton, not RF Maxwell'),
'089-05':('electronics.noise_integral','test_device_measured_kernels','One-sided PSD RMS integration; no stochastic transient AMS injection'),
'090-04':('digital.sva_eventually','test_digital_timing','Bounded eventually assertion monitor; not complete SVA grammar'),
'091-01':('digital.scan_partition','test_digital_timing','Clock-domain partitioning; no RTL insertion'),
'091-07':('digital.lbist','test_digital_timing','Signature polynomial recurrence, no physical LBIST hardware'),
'093-02':('dispersive.solve','test_debye_relaxation','3D Debye polarization auxiliary equations'),
'093-06':('electronics.optical_cascade','test_rf_network','Modal two-port Redheffer star product'),
'093-07':('electronics.kerr_split_step','test_optical_nonlinear','Lossless scalar NLSE envelope, not full-vector Kerr FDTD'),
'093-08':('electronics.thermal_shift','test_optical_nonlinear','Analytic thermo-optic resonance shift'),
'094-04':('electronics.fermi_half','test_device_measured_kernels','Fermi-Dirac half-integral numerical quadrature'),
'094-08':('electronics.implant_profile','test_device_measured_kernels','Analytic Gaussian implant diffusion profile'),
'095-07':('digital.nvm_regions','test_vehicle_safety_reliability','NVM region checks, not AUTOSAR schema'),
'096-06':('digital.fault_tree_probability','test_vehicle_safety_reliability','Exact independent cut-set union, not safety certification'),
'097-04':('digital.someip','test_vehicle_safety_reliability','SOME/IP base header and payload serialization'),
'098-03':('digital.weibull_fit','test_vehicle_safety_reliability','Censored Weibull MLE, no independently measured aging reference'),
}
def run():
    base=Path('reports/upgrade086/gap_register.json');rows=json.loads(base.read_text());before={r['id']:r['status'] for r in rows}
    for r in rows:
        key=r['id'].removeprefix('N085-')
        if key in MAP:
            op,test,scope=MAP[key];r.update(status='Scoped progress verified',code='eda/upgrade087/'+op.replace('.','.py::',1),evidence=test+'; '+scope)
    dest=Path('reports/upgrade087');dest.mkdir(exist_ok=True)
    log=dest/'regression_final.log'
    if not log.exists() or not log.read_text().strip().endswith('OK'):
        raise ValueError('Run final regression successfully before marking scoped progress verified')
    if (dest/'3d_benchmark.json').exists():
        b=json.loads((dest/'3d_benchmark.json').read_text())
        if b['total']!=b['passed']:raise ValueError('3D benchmark gate failed')
        grades={'N085-087-01':b['cases'][0]['grade'],'N085-087-06':b['cases'][1]['grade'],'N085-088-01':min(x['grade'] for x in b['cases'][2:4]),'N085-093-02':min(x['grade'] for x in b['cases'][4:]),'N085-086-06':min(x['grade'] for x in b['cases'][4:])}
        for r in rows:
            if r['id'] in grades:r['grade']=grades[r['id']];r['evidence']+=f"; scoped benchmark grade {r['grade']:.9f} (not industrial grade)" 
    counts={s:sum(r['status']==s for r in rows) for s in sorted({r['status'] for r in rows})}
    new=sum(before[r['id']]!='Scoped progress verified' and r['status']=='Scoped progress verified' for r in rows)
    (dest/'gap_register.json').write_text(json.dumps(rows,indent=2))
    with (dest/'gap_register.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['id','domain','operation','requirement','priority','status','code','evidence','grade'],extrasaction='ignore');w.writeheader();w.writerows(rows)
    s=dict(new_scoped_progress=new,counts=counts,full_industrial_closure=0,remaining_original_industrial_requirements=200,scope='Verified bounded implementations, not complete industrial acceptance')
    (dest/'gap_summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s))
if __name__=='__main__':run()
