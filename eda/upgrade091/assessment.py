"""Release trace completeness and signed external-review handoff.
No ISO certification or foundry authority issued by the product.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import hashlib
from pathlib import Path
from ..spec import require
from ..signoff import HEX,canonical,safe_file,file_digest
from ..upgrade090.evidence import assess_bundle,strict_json

def trace_audit(requirements: 'list[_EDAAny]',tests: 'list[_EDAAny]',results: 'list[_EDAAny]',independent_reviewers: 'list[_EDAAny]') -> 'dict[_EDAAny, _EDAAny]':
    require(type(requirements) is list and 1<=len(requirements)<=10000 and type(tests) is list and len(tests)<=50000 and type(results) is list and len(results)<=50000,"Assessment budget")
    require(type(independent_reviewers) is list and len(set(independent_reviewers))==len(independent_reviewers),"Independent reviewer roster")
    req={};ts={};rs={}
    for r in requirements:
        require(set(r)=={'id','owner','critical'} and isinstance(r['id'],str) and r['id'] and r['id'] not in req and isinstance(r['owner'],str) and r['owner'] and type(r['critical']) is bool,"Requirement identity");req[r['id']]=r
    for t in tests:
        require(set(t)=={'id','requirement','author'} and t['id'] not in ts and t['requirement'] in req and isinstance(t['author'],str) and t['author'],"Test trace");ts[t['id']]=t
    for r in results:
        require(set(r)=={'test','status','artifact_sha256','reviewer'} and r['test'] in ts and r['test'] not in rs and r['status'] in ('passed','failed','blocked') and HEX.fullmatch(r['artifact_sha256']) and isinstance(r['reviewer'],str),"Result identity");rs[r['test']]=r
    rows=[]
    for k,v in req.items():
        covered=[t for t in ts.values() if t['requirement']==k];issues=[]
        if not covered:issues.append('no_test')
        for t in covered:
            r=rs.get(t['id'])
            if r is None:issues.append('missing_result:'+t['id']);continue
            if r['status']!='passed':issues.append('not_passed:'+t['id'])
            if v['critical'] and (r['reviewer'] not in independent_reviewers or r['reviewer'] in (v['owner'],t['author'])):issues.append('independence:'+t['id'])
        rows.append(dict(requirement=k,critical=v['critical'],tests=len(covered),issues=issues))
    return dict(ready_for_independent_review=all(not r['issues'] for r in rows),requirements=rows,coverage=100*sum(not r['issues'] for r in rows)/len(rows),certification_issued=False,scope="Trace/reviewer roster audit; not an ISO 26262 compliance conclusion")

@_eda_instrument("upgrade091.assessment.review_release")
def review_release(root: '_EDAAny',trust_path: '_EDAAny',requirement: '_EDAAny',design_sha256: '_EDAAny',trace_path: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(requirement in ('096-10','100-10','099-10'),"Release review category")
    evidence=assess_bundle(root,trust_path,requirement,design_sha256);root=Path(root)
    m=strict_json(safe_file(root,'evidence.json'));require(hashlib.sha256(canonical(m)).hexdigest()==evidence['manifest_sha256'],"Review manifest changed")
    trace=strict_json(trace_path);require(set(trace)=={'design_sha256','requirements','tests','results','independent_reviewers','artifact_paths'} and trace['design_sha256']==design_sha256,"Release trace design mismatch")
    role={'096-10':'assessment_scope','100-10':'release_gate','099-10':'foundry_acceptance'}[requirement]
    require(next(x for x in m['artifacts'] if x['role']==role)['sha256']==file_digest(Path(trace_path)),"Signed review does not bind release trace")
    paths=trace['artifact_paths'];require(type(paths) is dict and set(paths)=={r['test'] for r in trace['results']} and len(set(paths.values()))==len(paths),"Result artifact identity")
    for r in trace['results']:require(file_digest(safe_file(root,paths[r['test']]))==r['artifact_sha256'],"Result artifact hash mismatch")
    audit=trace_audit(**{k:v for k,v in trace.items() if k not in ('design_sha256','artifact_paths')})
    reviewer=m['reviewer'];independent=reviewer in trace['independent_reviewers'] and all(reviewer!=x['owner'] for x in trace['requirements']) and all(reviewer!=x['author'] for x in trace['tests'])
    return dict(evidence=evidence,trace=audit,reviewer_independent_in_declared_roster=independent,eligible_for_release_review=bool(independent and audit['ready_for_independent_review'] and evidence['eligible_for_human_review']),certification_issued=False)
