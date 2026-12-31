import unittest
from eda.upgrade062.catalog import card,discover,mapping
class Upgrade062(unittest.TestCase):
    def test_mapping(self):
        self.assertEqual(len(mapping()),382)
        c=card('D01-F01');self.assertTrue(c['exact_family']);self.assertIn('Poisson',c['principle']);self.assertTrue(c['implemented_expressions'])
        c=card('D03-F12');self.assertFalse(c['exact_family']);self.assertIn('unavailable',c['qualification'])
    def test_discovery(self):
        rows=discover('Poisson',mode='exact_family',limit=10);self.assertTrue(rows);self.assertTrue(all(r['exact_family'] for r in rows))
        rows=discover('MOS',mode='research_alternative',limit=30);self.assertTrue(rows);self.assertTrue(all(not r['exact_family'] for r in rows))
    def test_source_hash(self):
        c=card('D08-F02',True);self.assertEqual(c['upgrade_id'],'D08-F02-U059');self.assertIn('Tutte-Berge',c['principle']);self.assertIn('def lut(',c['source']['code'])
