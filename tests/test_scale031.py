import unittest,math,time,resource,platform,json,tempfile
from pathlib import Path
from scipy.integrate import quad
from eda.cooling_channel031 import channel,boiling
from eda.integration031 import die_link,mixed_signal
from eda.workflow031 import optimize,surrogate
from test_cooling031 import C,B
from test_integration031 import L,M
class Scale(unittest.TestCase):
 def test_scoped_large_workloads(self):
    rows=[]
    def run(name,n,fn,ref,metric):
      t=time.perf_counter();r=fn();elapsed=time.perf_counter()-t;actual=metric(r);error=abs(actual-ref)/max(abs(ref),1e-15);self.assertLess(error,.05);rows.append(dict(name=name,size=n,seconds=elapsed,peak_process_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,grade=100*(1-error),host=platform.machine()))
    h=C['half_gap_m'];ref=quad(lambda y:100*y/(1000*(1e-6+1e-5*(1-y/h)**2)),0,h)[0]
    for n in (1001,100001):run('channel',n,lambda:channel(dict(C,nodes=n,eddy_profile='wall_damped')),ref,lambda x:x['velocity_m_s'][0])
    for n in (1000,100000):run('boiling',n,lambda:boiling(dict(B,cells=n)),.5,lambda x:x['vapor_mass_fraction'][-1])
    for n in (1000,100000):run('matched link',n,lambda:die_link(dict(L,frequency_hz=[float(i)*1e5 for i in range(n)])),math.exp(-.1),lambda x:x['differential_magnitude'][-1])
    for n in (1000,100000):run('mixed RC',n,lambda:mixed_signal(dict(M,digital=[1]*n)),1.,lambda x:x['analog_v'][-1])
    for n in (1000,100000):run('resistor grid',n,lambda:optimize(dict(voltage_v=2.,target_current_a=1.,max_power_w=2.5,resistances_ohm=[1+i*.001 for i in range(n+1)][:n])),2.,lambda x:x['best']['resistance_ohm'])
    for n in (1000,10000):
      tx=[i/n for i in range(n)];vx=[.5/n,1.5/n];px=[.75];f=lambda x:2+3*x+x*x
      run('polynomial surrogate',n,lambda:surrogate(dict(train_x=tx,train_y=list(map(f,tx)),validation_x=vx,validation_y=list(map(f,vx)),predict_x=px,degree=2,tolerance=.01)),f(.75),lambda x:x['predictions'][0])
    print('SCOPE_SCALE',json.dumps(rows),flush=True)
