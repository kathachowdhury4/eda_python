"""Fail-closed external evidence intake for all U089 outstanding criteria.

Trust keys and approved scopes must be provided independently of the bundle.
A signed numerical record is a reviewed artifact, not certification issued
by this tool. Test-fixture evidence can never be promoted to industry evidence.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import base64,hashlib,json
from pathlib import Path
from ..spec import require
from ..signoff import canonical,safe_file,file_digest,HEX
# Explicit requirement-to-artifact contract, each must be separately evidenced.
ROLES={
'084-01':{'license_authorization','rule_deck','deck_ingestion_log'},
'084-07':{'process_deck','extraction_reference','comparison'},
'084-10':{'verification_reference','comparison'},
'085-01':{'licensed_model_card','measured_iv','calibration','heldout_validation'},
'086-10':{'measured_sparameters','calibration','comparison'},
'088-08':{'gpu_device_identity','execution_log','memory_budget','comparison'},
'088-10':{'laboratory_measurement','coupled_field_setup','comparison'},
'089-10':{'independent_waveform','simulation_setup','comparison'},
'090-10':{'independent_formal_suite','proof_log','comparison'},
'092-10':{'fabricator_feedback','design_revision','comparison'},
'093-10':{'measured_photonic_data','calibration','comparison'},
'094-10':{'measured_process_data','measured_device_data','comparison'},
'095-10':{'sil_report','mil_report','hil_report','configuration'},
'096-10':{'independent_assessment','assessment_scope','reviewer'},
'097-10':{'measured_bus_trace','measurement_setup','comparison'},
'098-10':{'accelerated_life_data','stress_protocol','comparison'},
'099-01':{'license_authorization','pdk_manifest','pdk_revision'},
'099-02':{'pdk_manifest','layer_map','datatype_verification'},
'099-03':{'license_authorization','model_cards','ingestion_log'},
'099-04':{'corner_definitions','temperature_mapping','pdk_revision'},
'099-05':{'golden_inverter_deck','comparison','pdk_revision'},
'099-06':{'ring_oscillator_reference','timing_comparison','pdk_revision'},
'099-07':{'test_structure','drc_reference','comparison','pdk_revision'},
'099-08':{'sram_reference','statistical_validation','pdk_revision'},
'099-09':{'pex_reference','signoff_comparison','pdk_revision'},
'099-10':{'foundry_acceptance','reviewer','pdk_revision'},
'100-04':{'independent_family_reference','family_coverage','comparison'},
'100-08':{'coupled_reference','multimodel_setup','comparison'},
'100-10':{'independent_quality_review','release_gate','reviewer'},
}
def strict_json(path: '_EDAAny') -> '_EDAAny':
    def pairs(seq: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        d={}
        for k,v in seq:
            require(k not in d,"Duplicate JSON key");d[k]=v
        return d
    return json.loads(Path(path).read_text(),object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('Nonfinite JSON')))

@_eda_instrument("upgrade090.evidence.assess_bundle")
def assess_bundle(root: '_EDAAny',trust_path: '_EDAAny',requirement: '_EDAAny',expected_design_sha256: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Local operator supplies the independent trust file and exact design hash."""
    require(requirement in ROLES and HEX.fullmatch(expected_design_sha256),"Requirement/design binding")
    root=Path(root);trust=strict_json(trust_path);m=strict_json(safe_file(root,'evidence.json'))
    require(set(m)=={'schema','requirement','authority','organization','kind','design_sha256','reviewer','grade','artifacts','scope'} and m['schema']=='eda.external-gap.v1' and m['requirement']==requirement and m['design_sha256']==expected_design_sha256,"Manifest identity")
    require(m['kind'] in ('research_fixture','independent_simulator','independent_measurement','foundry_authority','independent_assessment'),"Evidence kind")
    require(m['authority'] in trust,"Untrusted authority")
    entry=trust[m['authority']]
    require(set(entry)=={'organization','public_key','requirements','kinds'} and entry['organization']==m['organization'] and requirement in entry['requirements'] and m['kind'] in entry['kinds'],"Authority scope mismatch")
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    sig=base64.b64decode(safe_file(root,'signature.txt').read_text().strip(),validate=True)
    Ed25519PublicKey.from_public_bytes(base64.b64decode(entry['public_key'],validate=True)).verify(sig,canonical(m))
    require(isinstance(m['reviewer'],str) and m['reviewer'].strip() and isinstance(m['scope'],str) and m['scope'].strip() and type(m['grade']) in (int,float) and 0<=m['grade']<=100,"Reviewer/grade")
    require(1<=len(m['artifacts'])<=100,"Evidence artifact budget")
    roles=set();paths=set()
    for a in m['artifacts']:
        require(set(a)=={'role','path','sha256'} and a['role'] in ROLES[requirement] and a['role'] not in roles and a['path'] not in paths and HEX.fullmatch(a['sha256']),"Artifact role/path")
        path=safe_file(root,a['path']);require(path.stat().st_size<=500_000_000 and file_digest(path)==a['sha256'],"Artifact digest mismatch")
        roles.add(a['role']);paths.add(a['path'])
    require(roles==ROLES[requirement],"Missing evidence roles")
    # Kind must actually be appropriate to the requirement. Research fixtures
    # always remain fixtures even when signed using an operator trust key.
    kind=m['kind']
    if requirement.startswith('099-') or requirement in ('084-01','084-07','085-01'):
        acceptable=kind=='foundry_authority'
    elif requirement in ('096-10','100-10'):
        acceptable=kind=='independent_assessment'
    elif requirement in ('086-10','088-10','092-10','093-10','094-10','095-10','097-10','098-10'):
        acceptable=kind=='independent_measurement'
    else:acceptable=kind in ('independent_simulator','independent_measurement','foundry_authority','independent_assessment')
    return dict(requirement=requirement,authenticated=True,roles=sorted(roles),grade=m['grade'],evidence_kind=kind,eligible_for_human_review=bool(acceptable and m['grade']>=95),manifest_sha256=hashlib.sha256(canonical(m)).hexdigest(),certification_issued=False,scope='integrity/authority/coverage gate only; reviewer must establish truth, applicability and release approval')

def intake_status(requirement: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(requirement in ROLES,"Unknown requirement")
    return dict(requirement=requirement,required_artifacts=sorted(ROLES[requirement]),status='awaiting_authorized_evidence',certification_issued=False)
