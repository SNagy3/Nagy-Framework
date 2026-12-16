import unittest
from itertools import product
from src.certificates import census,cylinder
from src.syracuse import step
class Certificates(unittest.TestCase):
    def test_words(self):
        for L in range(1,5):
            for w in product(range(1,5),repeat=L):
                r,m=cylinder(w)
                for k in range(3):
                    n=r+k*2**m
                    for t in w:
                        n,a=step(n); self.assertEqual(a,t)
    def test_census(self):
        for m,count in [(9,1),(10,2),(11,2),(12,3)]:
            self.assertEqual(len(census(m)),count)
