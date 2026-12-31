"""Independent extractive, structural RTL, graph and policy checks."""
from typing import Any as _EDAAny
import hashlib,json,itertools,re
from collections import Counter
from ..ai import retrieve,TASKS
from ..models import MODELS
from . import assistant as a

def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D20-F01':
        docs=[dict(id=d['id'],text=d['text']) for d in p['documents'] if d['allowed'] is True and d['revision']==p['revision']];hits=retrieve(p['query'],docs);ids=[x['id'] for x in hits];terms=set(re.findall('[a-z0-9]+',p['query'].lower()))
        expected=[dict(id=d['id'],revision=p['revision'],score=d['score'],matched_terms=sorted(terms&set(re.findall('[a-z0-9]+',d['text'].lower()))),text_sha256=hashlib.sha256(d['text'].encode()).hexdigest()) for d in hits]
        return m['sources']==len(ids) and m['abstained']==(not ids) and ids==o['citations'] and o['answer']==('\n'.join('['+d['id']+'] '+d['text'] for d in hits) if hits else 'No authorized evidence.') and o['evidence']==expected and o['authorized_document_count']==len(docs)
    if fid=='D20-F02':
        n=p['width'];op=p['operator'];lines=o['rtl_draft'].splitlines();top=f"module {p['module']}(input [{n-1}:0] a,b, output [{n-1}:0] y);"
        if not lines or lines[0]!=top or lines[-1]!='endmodule':return False
        # Independently parse only the restricted generated expressions.
        body=lines[1:-1];expected=[]
        if op=='ADD':
            expected=[f'wire [{n}:0] c;',"assign c[0] = 1'b0;"]
            for i in range(n):expected += [f'assign y[{i}] = a[{i}] ^ b[{i}] ^ c[{i}];',f'assign c[{i+1}] = (a[{i}] & b[{i}]) | (c[{i}] & (a[{i}] ^ b[{i}]));']
        else:expected=[f"assign y[{i}] = a[{i}] {'&' if op=='AND' else '^'} b[{i}];" for i in range(n)]
        if body!=expected:return False
        mask=(1<<n)-1;output=bytes(((a+b)&mask if op=='ADD' else a&b if op=='AND' else a^b) for a,b in itertools.product(range(1<<n),repeat=2))
        return m['verified'] and m['vectors']==len(output) and o['truth_table_sha256']==hashlib.sha256(output).hexdigest() and o['structural_gate_count']==n*(5 if op=='ADD' else 1)
    if fid=='D20-F06':
        s,t=p['source'],p['target'];E=set(map(tuple,p['edges']));D={s:0};fr=[s];counts={s:1}
        while fr:
            nf=set()
            for u,v in E:
                if u in fr and v not in D:nf.add(v)
            for v in nf:D[v]=D[fr[0]]+1;counts[v]=sum(counts[u] for u,z in E if z==v and u in fr)
            fr=sorted(nf)
        if D!=o['reachable_distances'] or m['found']!=(t in D) or m['hops']!=D.get(t,-1) or o['shortest_path_count']!=counts.get(t,0):return False
        path=o['path']
        if t not in D:return path==[] and o['shortest_path_dag']==[]
        if len(path)!=D[t]+1 or path[0]!=s or path[-1]!=t or any((a,b) not in E for a,b in zip(path,path[1:])):return False
        viable={t};dag=set()
        for level in reversed(range(D[t])):
            previous={(u,v) for u,v in E if D.get(u)==level and v in viable and D[v]==level+1};dag|=previous;viable|={u for u,v in previous}
        return sorted(map(list,dag))==o['shortest_path_dag']
    if fid=='D20-F07':
        f=TASKS[p['task'].lower().strip()];plan=o['plan'];steps=['validate model parameters','obtain approval for immutable plan','execute isolated reference solver','record provenance'];ref=dict(task=p['task'].lower().strip(),family_id=f,parameters=MODELS[f].defaults,steps=steps,requires_approval=True,external_effects=False)
        return m['selected_family']==f and m['requires_approval'] and plan==ref and o['steps']==steps and not o['executed_external_effects'] and o['plan_sha256']==hashlib.sha256(json.dumps(ref,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()
    if fid=='D20-F09':
        reasons=[k for k,v in [('tool_not_allowlisted',not p['allowlisted']),('state_not_approved',p['state']!='approved'),('empty_plan_hash',not p['plan_hash']),('hash_mismatch',p['plan_hash']!=p['approved_hash'])] if v]
        return m['allowed']==(not reasons) and o['denial_reasons']==reasons and o['hash_match']==(p['plan_hash']==p['approved_hash']) and not o['external_effects_executed']
    if fid=='D20-F10':
        R,P=set(p['required']),set(p['present'])
        return m['completeness']==len(R&P)/len(R) and set(o['missing_fields'])==R-P and set(o['unexpected_fields'])==P-R and set(o['covered_fields'])==R&P and o['duplicate_required']==sorted(x for x,n in Counter(p['required']).items() if n>1) and o['duplicate_present']==sorted(x for x,n in Counter(p['present']).items() if n>1) and o['evidence_complete']==(R<=P)
    raise KeyError(fid)
D={
'D20-F01':(a.retrieval,dict(query='clock timing clock',revision='R2',documents=[dict(id='A',text='clock timing',allowed=True,revision='R2'),dict(id='B',text='clock clock',allowed=True,revision='R2'),dict(id='C',text='clock timing',allowed=False,revision='R2'),dict(id='D',text='clock timing',allowed=True,revision='R1')]),'Indexed authorized retrieval with exact evidence hashes'),
'D20-F02':(a.rtl,dict(module='adder6',width=6,operator='ADD'),'Original structural carry ripple HDL and exhaustive packed truth table'),
'D20-F06':(a.graph,dict(edges=[['s','a'],['s','b'],['a','t'],['b','t'],['t','s']],source='s',target='t'),'BFS shortest-path count, shortest-path DAG and reachability certificate'),
'D20-F07':(a.planner,dict(task='solid boolean design'),'Immutable typed model plan with hash and approval requirement'),
'D20-F09':(a.approval,dict(state='queued',plan_hash='a',approved_hash='b',allowlisted=False),'Fail-closed approval decision with explicit denial reasons'),
'D20-F10':(a.provenance,dict(required=['a','b','a','c'],present=['a','d','d']),'Explicit evidence completeness, omissions and duplicate audit'),
}
