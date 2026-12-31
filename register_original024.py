from pathlib import Path
from shutil import copyfile
copyfile('reports/original024_allowed.py','eda/original024_slots.py')
p=Path('eda/campaign.py');s=p.read_text()
marker='def structured_eligible(fid,pid,slot):'
code='''from .original_profiles024 import RECIPES as PROFILE_RECIPES024
from .original024_slots import ALLOWED as PROFILE_SLOTS024
for key,slots024 in PROFILE_SLOTS024.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES024[key]
    STRUCTURED_SLOTS[key]=frozenset(slots024)
'''
assert marker in s and code not in s
p.write_text(s.replace(marker,code+marker))
