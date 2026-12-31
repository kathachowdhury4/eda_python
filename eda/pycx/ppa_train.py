"""Train measured-data ridge predictor; never fabricate training observations."""
from typing import Any as _EDAAny
import json,math,argparse,pathlib

def fit(rows: '_EDAAny',features: 'tuple[_EDAAny, ...]'=('registers','operators','depth'),target: 'str'='area',ridge: 'float'=1e-6) -> 'dict[str, _EDAAny]':
    if len(rows)<len(features)+2:raise ValueError('insufficient real measurements')
    import numpy as np
    for r in rows:
        if not r.get('measurement_source') or any(type(r.get(k)) not in (int,float) or not math.isfinite(r[k]) for k in (*features,target)):raise ValueError('invalid measured row')
    x=np.array([[1.0]+[float(r[k]) for k in features] for r in rows]);y=np.array([r[target] for r in rows]);reg=np.eye(x.shape[1])*ridge;reg[0,0]=0
    coef=np.linalg.solve(x.T@x+reg,x.T@y);pred=x@coef
    return {'features':list(features),'target':target,'coefficients':coef.tolist(),'training_rows':len(rows),'training_rmse':float(np.sqrt(np.mean((pred-y)**2))),'qualification':'TRAINING_FIT_ONLY_NO_HELDOUT_VALIDATION'}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('measurements',type=pathlib.Path);a.add_argument('--target',choices=('area','delay','power'),default='area');a.add_argument('-o',type=pathlib.Path,default=pathlib.Path('ppa_model.json'));v=a.parse_args();v.o.write_text(json.dumps(fit(json.loads(v.measurements.read_text()),target=v.target),indent=2)+'\n')
