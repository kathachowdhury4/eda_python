from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
from ..spec import require
from .transport import solve
@_eda_instrument("upgrade064.project.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    require(set(project)=={'parameters'},'Carrier transport project request');r=solve(**project['parameters']);d=Path(dest);d.mkdir();(d/'results.json').write_text(json.dumps(r,allow_nan=False));(d/'project.json').write_text(json.dumps(project,allow_nan=False))
    from ..structured_viewer064 import html
    (d/'viewer.html').write_text(html(r['shape'],r['spacing_m'],{'Carrier density (m⁻³)':r['density_m3']},title='Computed 3D carrier transport'))
    seal(d);return dict(carrier=r['carrier'],dofs=r['dofs'],linear_relative_residual=r['linear_relative_residual'],contact_current_a=r['contact_current_a'],scope=r['scope'])
