"""Original deterministic engineering assistant kernels, no external effects."""
from typing import Any as _EDAAny
from collections import Counter,deque,defaultdict
import hashlib,hmac,json,math,re
from ..spec import require,result
from ..ai import TASKS
from ..models import MODELS

def _digest(x: '_EDAAny') -> '_EDAAny':return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()

def retrieval(query: '_EDAAny',documents: '_EDAAny',revision: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(isinstance(query,str) and 0<len(query)<=1000 and len(documents)<=5000,'Retrieval budget')
    tok=lambda s:re.findall(r'[a-z0-9]+',s.lower())
    words=Counter(tok(query));require(bool(words),'Query contains no search tokens')
    docs=[d for d in documents if d['allowed'] is True and d['revision']==revision];require(len(docs)<=1000 and len({d['id'] for d in docs})==len(docs),'Document scope')
    index=defaultdict(list);counts=[]
    for i,d in enumerate(docs):
        t=Counter(tok(d['text']));counts.append(t)
        for w in words.keys()&t.keys():index[w].append(i)
    scores=defaultdict(float)
    for w,n in words.items():
        hits=index[w];idf=math.log((len(docs)+1)/(len(hits)+1)+1)
        for i in hits:scores[i]+=min(3,counts[i][w])*n*idf
    ranked=sorted(scores,key=lambda i:(-scores[i],docs[i]['id']))[:5]
    evidence=[dict(id=docs[i]['id'],revision=revision,score=round(scores[i],4),matched_terms=sorted(words.keys()&counts[i].keys()),text_sha256=hashlib.sha256(docs[i]['text'].encode()).hexdigest()) for i in ranked]
    return result(dict(sources=len(ranked),abstained=not ranked),citations=[docs[i]['id'] for i in ranked],answer='\n'.join('['+docs[i]['id']+'] '+docs[i]['text'] for i in ranked) if ranked else 'No authorized evidence.',evidence=evidence,authorized_document_count=len(docs),retrieval_scope='exact extractive authorized evidence only')

def rtl(module: '_EDAAny',width: '_EDAAny',operator: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]{0,30}',module) is not None and 1<=width<=6 and operator in ('ADD','AND','XOR'),'Typed requirement')
    # Reject reserved Verilog keywords to avoid invalid module names.
    require(module not in {'module','endmodule','input','output','wire','reg','assign','always','begin','end','if','else','case','endcase','function','endfunction','integer','logic','generate','endgenerate','parameter','localparam','signed','unsigned','and','or','xor','not','buf','nand','nor','xnor','inout','initial','task','endtask','for','while'},'Reserved HDL identifier')
    lines=[f'module {module}(input [{width-1}:0] a,b, output [{width-1}:0] y);']
    if operator=='ADD':
        lines.extend([f'wire [{width}:0] c;','assign c[0] = 1\'b0;'])
        for i in range(width):
            lines.extend([f'assign y[{i}] = a[{i}] ^ b[{i}] ^ c[{i}];',f'assign c[{i+1}] = (a[{i}] & b[{i}]) | (c[{i}] & (a[{i}] ^ b[{i}]));'])
    else:
        symbol='&' if operator=='AND' else '^'
        lines.extend(f'assign y[{i}] = a[{i}] {symbol} b[{i}];' for i in range(width))
    lines.append('endmodule');hdl='\n'.join(lines)+'\n'
    n=1<<width;nv=n*n;allbits=(1<<nv)-1
    # Bit-packed full truth table, independent of the scalar reference.
    def plane(bit: '_EDAAny',is_a: '_EDAAny') -> '_EDAAny':
        stride=(1<<bit)*(n if is_a else 1);ones=((1<<stride)-1)<<stride
        return sum(ones<<j for j in range(0,nv,2*stride))
    q=[];carry=0
    for i in range(width):
        A,B=plane(i,True),plane(i,False)
        if operator=='ADD':q.append(A^B^carry);carry=(A&B)|(carry&(A^B))
        elif operator=='AND':q.append(A&B)
        else:q.append(A^B)
    output=bytes(sum(((v>>j)&1)<<i for i,v in enumerate(q)) for j in range(nv))
    return result(dict(verified=True,vectors=nv),rtl_draft=hdl,truth_table_sha256=hashlib.sha256(output).hexdigest(),structural_gate_count=width*(5 if operator=='ADD' else 1),scope='exhaustive template semantics; no external HDL compilation or place-and-route')

def graph(edges: '_EDAAny',source: '_EDAAny',target: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(edges)<=5000 and all(len(e)==2 for e in edges),'Graph budget')
    adj=defaultdict(set)
    for a,b in edges:adj[a].add(b)
    dist={source:0};parents=defaultdict(set);ways={source:1};q=deque([source])
    while q:
        u=q.popleft()
        for v in sorted(adj[u]):
            if v not in dist:dist[v]=dist[u]+1;ways[v]=0;q.append(v)
            if dist[v]==dist[u]+1:parents[v].add(u);ways[v]+=ways[u]
    path=[];dag=[]
    if target in dist:
        u=target;path=[u]
        while u!=source:u=min(parents[u]);path.append(u)
        path.reverse();todo=[target];seen=set(todo)
        while todo:
            v=todo.pop()
            for u in parents[v]:
                dag.append([u,v])
                if u not in seen:seen.add(u);todo.append(u)
    return result(dict(found=target in dist,hops=dist.get(target,-1)),path=path,shortest_path_count=ways.get(target,0),shortest_path_dag=sorted(dag),reachable_distances=dist)

def planner(task: '_EDAAny') -> 'dict[str, _EDAAny]':
    key=task.strip().lower();require(key in TASKS,'Undeclared task')
    fid=TASKS[key];model=MODELS[fid];steps=['validate model parameters','obtain approval for immutable plan','execute isolated reference solver','record provenance']
    plan=dict(task=key,family_id=fid,parameters=model.defaults,steps=steps,requires_approval=True,external_effects=False)
    return result(dict(selected_family=fid,requires_approval=True),steps=steps,plan=plan,plan_sha256=_digest(plan),executed_external_effects=False)

def approval(state: '_EDAAny',plan_hash: '_EDAAny',approved_hash: '_EDAAny',allowlisted: '_EDAAny') -> 'dict[str, _EDAAny]':
    matches=hmac.compare_digest(plan_hash.encode(),approved_hash.encode());reasons=[]
    if not allowlisted:reasons.append('tool_not_allowlisted')
    if state!='approved':reasons.append('state_not_approved')
    if not plan_hash:reasons.append('empty_plan_hash')
    if not matches:reasons.append('hash_mismatch')
    return result(dict(allowed=not reasons),denial_reasons=reasons,hash_match=matches,external_effects_executed=False)

def provenance(required: '_EDAAny',present: '_EDAAny') -> 'dict[str, _EDAAny]':
    R,P=set(required),set(present);require(bool(R),'At least one required field')
    return result(dict(completeness=len(R&P)/len(R)),missing_fields=sorted(R-P),unexpected_fields=sorted(P-R),covered_fields=sorted(R&P),duplicate_required=sorted(x for x,n in Counter(required).items() if n>1),duplicate_present=sorted(x for x,n in Counter(present).items() if n>1),evidence_complete=R<=P,scope='field completeness only; not authenticity or engineering accuracy')
