"""Deterministic bounded generation and diagnostics, not claims of live generative AI."""
from typing import Any as _EDAAny
import re
from .spec import alternate_model as model,result,require
from .digital import truth,order,NET
from .verification_extensions import assertions
from .ai import retrieve

@model('D20-F03','Assertion template with verification loop','Restricted request/acknowledge bounded-response SystemVerilog assertion template, verified against supplied binary sampled trace with independent Python monitor; no LLM or HDL execution','ticks',dict(request=[0,1,0,0],ack=[0,0,1,0],bound=2),dict(violations=0,pending=0,passed=True))
def assertion_template(request: 'list[_EDAAny]',ack: 'list[_EDAAny]',bound: 'int') -> 'dict[str, _EDAAny]':
    out=assertions(request,ack,bound);out['systemverilog_template']=f'assert property (@(posedge clk) req |-> ##[0:{bound}] ack);';out['scope']='Assumes binary samples, no reset; pending suffix is not proven. Template not compiled in external HDL simulator.';return out

@model('D20-F04','Exhaustive combinational test-vector generation','Enumerates and evaluates all binary input assignments to bounded DAG; output expectations and input-coverage count, no LLM or external HDL testbench execution','logic',dict(net=NET),dict(vectors=8,input_coverage=1.))
def test_vectors(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    order(net);require(len(net['inputs'])<=8,'Exhaustive generation restricted to 8 inputs');rows=truth(net);return result(dict(vectors=len(rows),input_coverage=len({tuple(r[i] for i in net['inputs']) for r in rows})/2**len(net['inputs'])),vectors=[dict(stimulus={i:r[i] for i in net['inputs']},expected={i:r[i] for i in net['outputs']}) for r in rows])

@model('D20-F05','Diagnostic retrieval over run records','Lexical evidence lookup over caller-supplied bounded diagnostic records; returns original IDs and text, no inferred root cause','workflow',dict(query='thermal residual',records=[dict(id='RUN-A',text='thermal residual above tolerance'),dict(id='RUN-B',text='digital simulation complete')],limit=2),dict(top_id='RUN-A',matches=1))
def diagnostics(query: 'str',records: 'list[_EDAAny]',limit: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(records)<=1000 and all(isinstance(r,dict) and set(r)=={'id','text'} and isinstance(r['id'],str) and isinstance(r['text'],str) and 1<=len(r['text'])<=5000 for r in records) and len({r['id'] for r in records})==len(records),'Diagnostic record schema');found=retrieve(query,records,limit);return result(dict(top_id=found[0]['id'] if found else None,matches=len(found)),sources=found)
