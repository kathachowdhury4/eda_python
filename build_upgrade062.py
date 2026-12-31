import json,csv
from pathlib import Path
from eda.upgrade062.catalog import card,mapping
from eda.family_grid import all_families
P=Path('reports/upgrade062');P.mkdir(exist_ok=True)
rows=[card(f) for f in all_families()]
(P/'400_family_principle_cards.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
with (P/'400_family_principle_index.csv').open('w',newline='') as f:
    keys=['family_id','name','domain','upgrade_id','method','principle','scope','qualification','exact_family','source_file','source_function','source_sha256'];w=csv.DictWriter(f,fieldnames=keys);w.writeheader()
    for r in rows:w.writerow({**{k:r.get(k) for k in keys[:-3]},'source_file':r['source']['file'],'source_function':r['source']['function'],'source_sha256':r['source']['sha256']})
print(dict(cards=len(rows),exact=sum(r['exact_family'] for r in rows),research=sum(not r['exact_family'] for r in rows),source_hashed=sum(bool(r['source']['sha256']) for r in rows)),flush=True)
