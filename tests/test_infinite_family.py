import unittest
from src.syracuse import step
class InfiniteFamily(unittest.TestCase):
    def test_family(self):
        self.assertEqual(pow(2,178,179),1)
        for m in (35,213):  # user-approved modulus cap 300
            M=1<<m
            r,rem=divmod(64*M-251,179)
            self.assertEqual(rem,0)
            x=r; seen=set()
            for i,t in enumerate((1,1,2,1,1)):
                self.assertTrue(0<x<M)
                self.assertNotIn(x,seen); seen.add(x)
                y,a=step(x)
                self.assertEqual(a,t)
                self.assertEqual(y>=M,i==4)
                x=y%M
            self.assertEqual(x,r)
