import unittest,tempfile,pathlib,itertools,math
from eda.digital import eval_net,order
from eda.upgrade066.gate_analysis import stuck_at,packed_evaluate,compare_packed,analyze
from eda.upgrade066.gate_geometry import layout,viewer_html
from eda.upgrade066.compiler import compile_project,export_project,check_manifest,DEFAULT_SOURCE
class GateAnalysisTests(unittest.TestCase):
    NET={'inputs':['a','b'],'gates':[{'id':'y','op':'AND','args':['a','b']}],'outputs':['y']}
    def test_packed_matches_eda(self):
        seq=order(self.NET)
        vectors=[dict(zip(self.NET['inputs'],v)) for v in itertools.product((0,1),repeat=2)]
        r=compare_packed(self.NET,[(v,eval_net(self.NET,v,sequence=seq)) for v in vectors])
        self.assertEqual(r,{'checked':4,'failed':0,'exhaustive':True})
        self.assertEqual(packed_evaluate(self.NET)['y'],8)
    def test_faults_match_scalar(self):
        net=compile_project(DEFAULT_SOURCE)['gate_proof']['netlist'];seq=order(net);r=stuck_at(net)
        # Independent scalar replay of each reported first detecting vector.
        for f in r['fault_matrix']:
            if f['detected']:
                v=f['first_pattern']
                self.assertNotEqual(eval_net(net,v,sequence=seq),eval_net(net,v,(f['site'],f['stuck_at']),seq))
        self.assertGreater(r['coverage'],0.5)
    def test_timing(self):
        r=analyze(self.NET,corners={'typ':{'delays_ns':{'AND':[0.1,0.2]},'period_ns':1.,'setup_ns':0.1,'hold_ns':0.02,'uncertainty_ns':0.01}})
        self.assertAlmostEqual(r['timing']['corners']['typ']['y']['setup_slack_ns'],0.69)
        self.assertEqual(r['structure']['logic_depth'],1)
        self.assertEqual(r['fault_coverage']['detected'],6)
    def test_layout(self):
        r=layout(self.NET);self.assertEqual(r['metrics']['node_count'],3);self.assertEqual(r['metrics']['route_count'],2)
        for route in r['routes']:
            ends=route['polyline_m']
            for a,b in zip(ends,ends[1:]):self.assertEqual(sum(x!=y for x,y in zip(a,b)),1)
        self.assertIn('illustrative',r['scope'])
        self.assertIn('Verified gate-network topology',viewer_html(r))
    def test_all_artifacts(self):
        with tempfile.TemporaryDirectory() as d:
            dest=pathlib.Path(d)/'build';r=export_project(DEFAULT_SOURCE,dest,analyze_gates=True,layout_preview=True,require_proof=True)
            self.assertEqual(r['gate_analysis']['status'],'COMPUTED');self.assertEqual(r['layout_preview']['status'],'GENERATED')
            self.assertTrue(all(check_manifest(dest).values()))
            self.assertTrue((dest/'layout.html').exists());self.assertTrue((dest/'gate_analysis.json').exists())
if __name__=='__main__':unittest.main()
