"""Validate supplied FPGA/ASIC implementation prerequisites without claiming signoff."""
from typing import Any as _EDAAny
import json,pathlib,argparse
REQUIRED={'fpga':('part','clock_mhz','constraints_file','toolchain'),'asic':('pdk','liberty','lef','sdc','floorplan','toolchain')}
def check(target: '_EDAAny', config: '_EDAAny', base: '_EDAAny'=pathlib.Path('.')) -> 'dict[str, _EDAAny]':
    missing=[k for k in REQUIRED[target] if not config.get(k)]
    paths=('constraints_file',) if target=='fpga' else ('liberty','lef','sdc','floorplan')
    missing += [k+' (file missing)' for k in paths if config.get(k) and not (base/config[k]).is_file()]
    return {'target':target,'status':'READY_FOR_EXTERNAL_FLOW' if not missing else 'BLOCKED','missing':missing,'signoff':'NOT_PERFORMED'}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('target',choices=REQUIRED);a.add_argument('config',type=pathlib.Path);a.add_argument('-o',type=pathlib.Path,default=pathlib.Path('target_check.json'));v=a.parse_args();v.o.write_text(json.dumps(check(v.target,json.loads(v.config.read_text()),v.config.parent),indent=2)+'\n')
