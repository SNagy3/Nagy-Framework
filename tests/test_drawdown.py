"""Independent small-block enumeration and exact large-block certificates."""
import unittest
from fractions import Fraction
from itertools import product

from src.drawdown import increments, paths, max_paths, growth_cutoff
from src.syracuse import step


def direct_changes(block):
    """Midpoints in multiplicative phase space, without updating floors."""
    cuts = {Fraction(1), Fraction(2)}
    for j in range(1, block+1):
        for f in range(1, 2*j+1):
            u = Fraction(2**f, 3**j)
            if 1 < u < 2:
                cuts.add(u)
    cuts = sorted(cuts)
    for lo, hi in zip(cuts, cuts[1:]):
        u = (lo+hi)/2
        floors = [(int(u*3**j)).bit_length()-1 for j in range(1, block+1)]
        yield tuple(b-a for a, b in zip(floors, floors[1:]))


class Drawdown(unittest.TestCase):
    def test_phase_cells_and_strict_paths(self):
        for block in range(1, 8):
            self.assertEqual(list(increments(block)), list(direct_changes(block)))
            for change in direct_changes(block):
                for width in (1, 2, 3):
                    count = sum(all(d+x > y for d, x, y in
                                    zip(change, offsets, offsets[1:]))
                                for offsets in product(range(width), repeat=block))
                    self.assertEqual(paths(width, change), count)

    def test_certified_growth_exponents(self):
        # One integer power comparison per endpoint, no floating logs.
        limit = 3**512000
        for width, numerator in enumerate(
                (1913, 1411, 1256, 1185, 1145, 1119, 1102, 1089), 2):
            count = max_paths(width, 512)
            self.assertLess(count**numerator, limit)
            self.assertGreaterEqual(count**(numerator+1), limit)

    def test_growth_cutoff_strict_equality(self):
        self.assertEqual(growth_cutoff(3, 2), Fraction(1999, 1000))
        self.assertEqual(max_paths(1, 16), 1)
        self.assertEqual(max_paths(2, 2), 4)

    def test_cylinder_and_correction(self):
        for n in range(3, 1024, 2):
            x, power, offset = n, 0, 0
            correction = Fraction(1)
            for j in range(1, 11):
                correction *= Fraction(3*x+1, 3*x)
                offset = 3*offset + 2**power
                x, t = step(x)
                power += t
                modulus = 2**(power+1)
                residue = (2**power-offset)*pow(3**j, -1, modulus) % modulus
                self.assertEqual(n % modulus, residue)
                self.assertEqual(2**power*x, n*3**j*correction)

    def test_quadratic_family(self):
        # All binary choices in the first 12 positions of the independent
        # subfamily. z_j = 2**F_j. Fractional part <= 1/2 iff z_j^2 <= 2*4^floor.
        words = [()]
        for j in range(1, 13):
            z = Fraction(3**j * 64**2, (64+j)**2)
            floor = int(z).bit_length()-1
            choices = (0, 1) if z*z <= 2*4**floor else (0,)
            words = [w+(floor-e,) for w in words for e in choices]
        self.assertGreater(len(words), 1)
        for totals in words:
            prev, offset = 0, 0
            for j, total in enumerate(totals, 1):
                self.assertGreater(total, prev)
                self.assertGreater(3**j, 2**total)
                offset = 3*offset + 2**prev
                prev = total
            mod = 2**(prev+1)
            n = (2**prev-offset)*pow(3**len(totals), -1, mod) % mod
            total = 0
            for expected in totals:
                n, t = step(n)
                total += t
                self.assertEqual(total, expected)
