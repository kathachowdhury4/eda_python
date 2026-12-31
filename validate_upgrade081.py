from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,copy,resource,time,sys
from eda.upgrade081.reference import diffusion,nonlinear,parallel_layers,advection
from eda.upgrade081.runtime import execute,CFD_DEFAULT
from eda.upgrade081.electrothermal import DEFAULT,run
root=Path(sys.argv[1]);root.mkdir(exist_ok=False,parents=True)
def write(n,r):
    (root/n).write_text(json.dumps(r,indent=2,allow_nan=False));print(n,json.dumps(r),flush=True)
r=[diffusion(n) for n in (6,12,24)]
write("diffusion.json",r)
assert all(x["grade"]>=95 for x in r) and r[2]["relative_error"]<r[1]["relative_error"]<r[0]["relative_error"]
for name,fn in (("nonlinear",nonlinear),("parallel_layers",parallel_layers),("advection",advection)):
    result=fn();write(name+".json",result);assert result["grade"]>=95
a=execute({"engine":"electrothermal","parameters":DEFAULT},root/"electrothermal_runtime")
b=execute({"engine":"cfd","parameters":CFD_DEFAULT},root/"cfd_runtime")
write("runtime_summary.json",{"electrothermal":a,"cfd":b})
assert a["status"]==b["status"]=="completed" and a["frames"]>=3 and b["frames"]>=2
# nonuniform 100k-cell field, two time steps, no claim of large-scale production certification
c=copy.deepcopy(DEFAULT);c.update(shape=[50,50,40],initial_mode_K=.5,duration_s=.0003,initial_dt_s=.0003,time_error_K=.01,frame_count=1,max_steps=4)
r=run(c);write("scale.json",{"cells":r["cells"],"elapsed_s":r["elapsed_s"],"peak_rss_KiB":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,"accepted_steps":r["accepted_steps"],"current_balance":r["history"][-1]["current_balance"],"initial_electrical_iterations":r["initial_electrical_iterations"],"electrical_iterations":r["history"][-1]["electrical_iterations_total"],"thermal_iterations":r["history"][-1]["thermal_iterations"]})
