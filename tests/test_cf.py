import unittest
from src.certified_cf import coefficients
class CertifiedCF(unittest.TestCase):
    def test_prefix(self):
        self.assertEqual(coefficients(),[1,1,1,2,2,3,1,5,2,23,2,2,1,1,55,1,4,3,1,1])
