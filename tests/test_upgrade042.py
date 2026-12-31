import random
import unittest
from eda.upgrade042.kernels import arbitrate
from eda.upgrade041.registry import certify


class ArbitrationTests(unittest.TestCase):
    def test_generated_traces(self):
        rng = random.Random(42)
        for width in (1, 2, 7, 32, 128):
            for initial in range(width):
                requests = [rng.choices((0, 1), k=width) for _ in range(12)]
                requests.extend([[0] * width, requests[0]])
                params = dict(requests=requests, initial=initial)
                self.assertTrue(certify('D06-F07', params, arbitrate(**params)))

    def test_invalid(self):
        for rows in ([[0], [2]], [[0], [0, 1]], [[0.5]]):
            with self.assertRaises(ValueError):
                arbitrate(rows, 0)
