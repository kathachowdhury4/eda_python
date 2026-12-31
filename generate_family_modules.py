"""Materialize exactly one importable Python module per BRD family."""
import pathlib,importlib,json
from eda.family_grid import all_families, summary
from eda.compact_provider import BLOCKED_FAMILIES
root=pathlib.Path('eda/family_modules');root.mkdir(exist_ok=True)
(root/'__init__.py').write_text('"""Importable one-file-per-family EDA adapters."""\n')
for fid in all_families():
    path=root/(fid.lower().replace('-','_')+'.py')
    path.write_text(f'''"""Family {fid}: 10,000 addressable slots; see configuration status before execution."""
from eda import family_grid as grid
from eda.models import MODELS

FAMILY_ID = {fid!r}
CONFIGURATION_COUNT = grid.SLOTS

def configuration(slot):
    return grid.configuration(FAMILY_ID, slot)

def solve(slot, custom_parameters=None):
    return grid.solve(FAMILY_ID, slot, custom_parameters)

def validate(slot):
    return grid.validate(FAMILY_ID, slot)

def catalog(offset=0, limit=20):
    return grid.page(FAMILY_ID, offset, limit)

def parameter_template(slot=1):
    return grid.parameter_template(FAMILY_ID, slot)


def compact_bundle(bundle_path, approved_digest):
    return grid.compact_bundle(FAMILY_ID, bundle_path, approved_digest)
''')
    if fid in BLOCKED_FAMILIES:
        with path.open('a') as stream:stream.write('\n\n# Explicit, separate research model. The existing exact-model API stays blocked.\ndef research_configuration(slot):\n    from eda.compact_research import configuration\n    return configuration(FAMILY_ID, slot)\n\ndef research_solve(slot, custom_parameters=None):\n    from eda.compact_research import solve\n    return solve(FAMILY_ID, slot, custom_parameters)\n\ndef research_validate(slot):\n    from eda.compact_research import validate\n    return validate(FAMILY_ID, slot)\n\ndef research_parameter_template():\n    from eda.compact_research import MODELS as research_models\n    return research_models[FAMILY_ID].card()\n')
    compile(path.read_text(),str(path),'exec')
    mod=importlib.import_module('eda.family_modules.'+path.stem)
    assert mod.FAMILY_ID==fid and mod.CONFIGURATION_COUNT==10000
assert len(tuple(root.glob('d??_f??.py')))==400
print(json.dumps(summary(),indent=2))
