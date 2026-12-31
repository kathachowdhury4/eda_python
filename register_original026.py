from pathlib import Path
from shutil import copyfile
copyfile('reports/original026_allowed.py','eda/original026_slots.py')
p=Path('eda/campaign.py');s=p.read_text()
marker='def structured_eligible(fid,pid,slot):'
code='''from .original_profiles026 import RECIPES as PROFILE_RECIPES026
from .original026_slots import ALLOWED as PROFILE_SLOTS026
for key,slots026 in PROFILE_SLOTS026.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES026[key]
    STRUCTURED_SLOTS[key]=frozenset(slots026)
'''
assert marker in s and code not in s
p.write_text(s.replace(marker,code+marker))
