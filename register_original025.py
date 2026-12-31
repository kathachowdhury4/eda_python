from pathlib import Path
from shutil import copyfile
copyfile('reports/original025_allowed.py','eda/original025_slots.py')
p=Path('eda/campaign.py');s=p.read_text()
marker='def structured_eligible(fid,pid,slot):'
code='''from .original_profiles025 import RECIPES as PROFILE_RECIPES025
from .original025_slots import ALLOWED as PROFILE_SLOTS025
for key,slots025 in PROFILE_SLOTS025.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES025[key]
    STRUCTURED_SLOTS[key]=frozenset(slots025)
'''
assert marker in s and code not in s
p.write_text(s.replace(marker,code+marker))
