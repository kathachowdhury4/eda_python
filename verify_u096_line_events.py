"""Line-event coverage proxy for new U096 package tests (not branch coverage)."""
from __future__ import annotations
import collections
import dis
import json
import os
from pathlib import Path
import sys
import threading
from types import CodeType, FrameType
import unittest

root=Path.cwd()
target=root/'eda'/'upgrade096'
hits:dict[str,set[int]]=collections.defaultdict(set)
def trace(frame:FrameType,event:str,arg:object) -> object:
    file=frame.f_code.co_filename
    if not file.startswith(str(target)+os.sep):
        return None
    if event=='line':
        hits[file].add(frame.f_lineno)
    return trace

def lines(code:CodeType) -> set[int]:
    result={i.starts_line for i in dis.get_instructions(code)
            if i.starts_line is not None and i.opname not in {'RESUME','CACHE','EXTENDED_ARG','RETURN_GENERATOR'}}
    for value in code.co_consts:
        if isinstance(value,CodeType):
            result.update(lines(value))
    return result

sys.settrace(trace);threading.settrace(trace)
suite=unittest.defaultTestLoader.discover(str(root/'tests'),pattern='test_upgrade096.py')
test=unittest.TextTestRunner(verbosity=1).run(suite)
sys.settrace(None);threading.settrace(None)
rows=[]
for f in sorted(target.glob('*.py')):
    potential=lines(compile(f.read_text(),str(f),'exec'))
    visited=potential&hits[str(f)]
    rows.append({'file':str(f.relative_to(root)),'potential_lines':len(potential),'visited_lines':len(visited),
                 'unvisited':sorted(potential-visited),'line_event_fraction':len(visited)/max(len(potential),1)})
total=sum(x['potential_lines'] for x in rows);visited=sum(x['visited_lines'] for x in rows)
report={'method':'Python disassembly possible line starts intersected with sys.settrace line events; all Python threads in this process; approximation, no branches or subprocesses',
        'tests':test.testsRun,'failures':len(test.failures),'errors':len(test.errors),'skipped':len(test.skipped),
        'potential_lines':total,'visited_lines':visited,'line_event_fraction':visited/total,'files':rows}
(root/'reports/upgrade096/line_trace.json').write_text(json.dumps(report,indent=2))
sys.exit(not test.wasSuccessful())
