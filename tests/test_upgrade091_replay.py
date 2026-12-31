import collections,gzip,hashlib,json,tempfile,unittest
from pathlib import Path
from eda.upgrade091.ga_batch import batch,key,reference
from eda.upgrade091.tail_replay import masks_for
from eda.upgrade052.optimization import genetic
from eda.upgrade052.reference import certify
from eda.catalog import hash_value
from eda.family_grid import configuration

class Replay091(unittest.TestCase):
    def test_batch_exact(self):
        groups=collections.defaultdict(list)
        for i in range(500,524):
            p=configuration('D19-F21',i)['parameters'];groups[key(p)].append(p)
        for params in groups.values():
            outputs=batch(params);self.assertTrue(all(reference(params,outputs)))
            for p,o in zip(params,outputs):
                original=genetic(**p);self.assertEqual(hash_value(o),hash_value(original));self.assertTrue(certify('D19-F21',p,original))
    def test_family_mask(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'data.gz';meta=Path(d)/'meta.json'
            with gzip.open(p,'wt') as f:
                for r in [{'family':'D19-F21','slot':2,'grade':100.,'status':'passed'},{'family':'D19-F22','slot':3,'grade':99.,'status':'passed'}]:f.write(json.dumps(r,separators=(',',':'))+'\n')
            m={'fresh_records_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'families':{'D19-F21':{'attempted':1},'D19-F22':{'attempted':1}}};meta.write_text(json.dumps(m))
            x=masks_for([(p,meta)],['D19-F21']);self.assertEqual(sum(x['D19-F21']),1);self.assertTrue(x['D19-F21'][2])
            m['families']['D19-F21']['attempted']=2;meta.write_text(json.dumps(m))
            with self.assertRaises(Exception):masks_for([(p,meta)],['D19-F21'])
if __name__=='__main__':unittest.main()
