import unittest
from fractions import Fraction
from src.syracuse import step, representative_step, closure, positive_cycle

class SyracuseTests(unittest.TestCase):
    def test_fixed(self):
        self.assertEqual(step(1),(1,2))
        self.assertTrue(positive_cycle([2]))
        self.assertTrue(positive_cycle([2,2]))
    def test_nonquotient(self):
        self.assertEqual(1%8,9%8)
        self.assertNotEqual(step(1)[0]%8,step(9)[0]%8)
    def test_closure(self):
        self.assertEqual(closure([1,2]),Fraction(-5))
        self.assertFalse(positive_cycle([1,2]))
        self.assertEqual(closure([1,3]),Fraction(5,7))
    def test_representative(self):
        self.assertEqual(representative_step(1,3),(1,2))
    def test_invalid(self):
        with self.assertRaises(ValueError): step(0)
        with self.assertRaises(ValueError): closure([])
