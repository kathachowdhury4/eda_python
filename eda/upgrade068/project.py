"""Sealed TCAD bipolar project with VTK export, field viewer and bias continuation."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json,pathlib
import numpy as np
from ..spec import require
from .bipolar import solve,ohmic_contacts,uniform_case
from .reference import smooth_junction
def grade(value: '_EDAAny',reference: '_EDAAny') -> '_EDAAny':
    return 100*max(0.,1-float(np.linalg.norm(np.asarray(value)-np.asarray(reference))/max(np.linalg.norm(reference),1e-30)))
@_eda_instrument("upgrade068.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    from ..workflow031 import seal
    from ..structured_viewer064 import html
    require(type(project) is dict and set(project)=={'mode','parameters'} and project['mode'] in ('uniform_reference','junction_reference','custom','bias_sweep','illuminated_recombination_reference','junction_recombination_reference'),'Bipolar TCAD project schema')
    p=project['parameters'];mode=project['mode']
    if mode=='uniform_reference':
        spec,reference=uniform_case(**p);r=solve(**spec)
        val=r['total_contact_current_a']['x_max']
        q=grade([val],[reference]) if reference else 100. if abs(val)<=1e-15 else 0.
        r['reference']={'grade':q,'current_reference_a':reference,'source':'uniform neutral semiconductor analytical drift current'}
        require(q>=95,'Uniform bipolar analytical grade')
    elif mode=='junction_reference':
        spec,reference=smooth_junction(**p);r=solve(**spec)
        grades={'potential':grade(np.asarray(r['potential_v'])[:,0,0],reference['potential_v']),'electron':grade(np.asarray(r['electron_density_m3'])[:,0,0],reference['n_m3']),'hole':grade(np.asarray(r['hole_density_m3'])[:,0,0],reference['p_m3'])}
        if abs(reference['x_max_current_a'])>1e-18:grades['current']=grade([r['total_contact_current_a']['x_max']],[reference['x_max_current_a']])
        r['reference']={'grade':min(grades.values()),'grades':grades,'source':'independent 1D continuum solve_bvp collocation','collocation_nodes':reference['collocation_nodes'],'max_collocation_residual':reference['max_collocation_residual']}
        require(r['reference']['grade']>=95,'Junction continuum grade below 95; refine mesh')
    elif mode in ('illuminated_recombination_reference','junction_recombination_reference'):
        from ..upgrade075.reference import illuminated_slab,recombining_junction
        spec,ref=(illuminated_slab if mode=='illuminated_recombination_reference' else recombining_junction)(**p);r=solve(**spec)
        expected_n=ref.get('electron_density_m3',ref.get('density_m3'));expected_p=ref.get('hole_density_m3',ref.get('density_m3'))
        grades={'electron':grade(np.asarray(r['electron_density_m3'])[:,0,0],expected_n),'hole':grade(np.asarray(r['hole_density_m3'])[:,0,0],expected_p),'recombination':grade([r['integrated_recombination_particles_s']],[ref['integrated_recombination_particles_s']])}
        for k in ('electron_contact_current_a','hole_contact_current_a'):
            grades[k]=grade([r[k][f] for f in ('x_min','x_max')],[ref[k][f] for f in ('x_min','x_max')])
        if 'potential_v' in ref:grades['potential']=grade(np.asarray(r['potential_v'])[:,0,0],ref['potential_v'])
        r['reference']={'grade':min(grades.values()),'grades':grades,'source':'Independent 1D nonlinear continuum drift-diffusion/generation-recombination collocation','collocation_residual':ref['max_collocation_residual']}
        require(r['reference']['grade']>=95,'Nonlinear recombination reference grade below 95')
    elif mode=='bias_sweep':
        require(type(p) is dict and set(p)=={'device','biases_v'} and type(p['biases_v']) is list and 1<=len(p['biases_v'])<=100,'Bias sweep controls')
        device=dict(p['device']);contact_names=device.pop('contact_names',['x_min','x_max'])
        require(type(contact_names) is list and len(contact_names)==2 and len(set(contact_names))==2,'Two contact sweep')
        previous=None;rows=[]
        for b in p['biases_v']:
            contacts=ohmic_contacts(device['shape'],device['doping_m3'],device['intrinsic_density_m3'],device['temperature_k'],{contact_names[0]:0.,contact_names[1]:b})
            r=solve(**device,contacts=contacts,initial_potential_v=previous);previous=r['potential_v']
            rows.append({'bias_v':b,'current_a':r['total_contact_current_a'][contact_names[1]],'gummel_iterations':r['gummel_iterations'],'poisson_residual':r['residual_history'][-1]['poisson_residual']})
        r['bias_sweep']=rows;r['reference']={'grade':None,'scope':'bias continuation with conservation checks, no external I-V reference'}
    else:r=solve(**p);r['reference']={'grade':None,'scope':'custom self-consistency and global conservation only'}
    d=pathlib.Path(dest);d.mkdir()
    (d/'project.json').write_text(json.dumps(project,allow_nan=False,indent=2));(d/'results.json').write_text(json.dumps(r,allow_nan=False))
    fields={'potential_v':r['potential_v'],'electron_density_m3':r['electron_density_m3'],'hole_density_m3':r['hole_density_m3'],'charge_density_c_m3':r['charge_density_c_m3'],'recombination_rate_m3_s':r['recombination_rate_m3_s'],'electric_field_v_m':r['electric_field_v_m']}
    (d/'viewer.html').write_text(html(r['shape'],r['spacing_m'],fields,title='Self-consistent 3D bipolar drift-diffusion TCAD'))
    nx,ny,nz=r['shape'];dx,dy,dz=r['spacing_m'];extent=f'0 {nx} 0 {ny} 0 {nz}';arrays=[]
    for key,value in fields.items():
        a=np.asarray(value);ncomp=3 if a.ndim==4 else 1;a=a.transpose(2,1,0,3) if ncomp==3 else a.transpose(2,1,0)
        arrays.append(f'<DataArray type="Float64" Name="{key}" NumberOfComponents="{ncomp}" format="ascii">'+ ' '.join(format(float(x),'.12g') for x in a.ravel())+'</DataArray>')
    (d/'device_fields.vti').write_text(f'<?xml version="1.0"?><VTKFile type="ImageData" version="0.1" byte_order="LittleEndian"><ImageData WholeExtent="{extent}" Origin="0 0 0" Spacing="{dx} {dy} {dz}"><Piece Extent="{extent}"><CellData>{"".join(arrays)}</CellData></Piece></ImageData></VTKFile>')
    seal(d);return {'dofs':r['dofs'],'gummel_iterations':r['gummel_iterations'],'reference':r['reference'],'total_contact_current_a':r['total_contact_current_a'],'scope':r['scope']}
