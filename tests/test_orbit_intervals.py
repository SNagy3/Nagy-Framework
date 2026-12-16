"""Independent finite checks of the counting and last-visit arguments."""
import unittest
from fractions import Fraction

from src.orbit_intervals import (
    charges, exceptional_ranges, image_scale, simple_prefix,
    small_pair, surviving_words,
)


def shortcut(x):
    return (3*x + 1)//2 if x % 2 else x//2


def direct_prefix(n, steps):
    values = [n]
    totals = [0]
    for _ in range(steps):
        x = shortcut(values[-1])
        t = 1
        while x % 2 == 0:
            x = shortcut(x)
            t += 1
        if x in values:
            break
        values.append(x)
        totals.append(totals[-1]+t)
    return values, totals


class OrbitIntervals(unittest.TestCase):
    def test_translated_intervals_and_word_count(self):
        # Use a tighter test barrier so small exhaustive levels see both cases.
        for k in range(1, 13):
            start = 10**30 + 17*k
            words = set()
            good = 0
            for x in range(start, start + 2**k):
                s, word, survives = 0, 0, True
                for j in range(1, k + 1):
                    s += x % 2
                    word = 2*word + x % 2
                    x = shortcut(x)
                    factor = 3**s
                    offset = 2**j*x - start*factor
                    self.assertTrue(0 <= offset < factor * 2**(k+1))
                    scale = image_scale(k, j, s)
                    self.assertTrue(2**(scale-1+j) < factor*2**(k+1)
                                    <= 2**(scale+j))
                    if factor * (1+min(j, k-j))**4 < 2**j:
                        survives = False
                words.add(word)
                good += survives
            self.assertEqual(len(words), 2**k)
            self.assertEqual(good, surviving_words(k, shift=0))

    def test_full_barrier_and_rounding(self):
        self.assertFalse(small_pair(20, 20, 0))
        self.assertEqual(surviving_words(21), 2**21-1)
        for k in (21, 32, 64, 128, 256):
            total = Fraction()
            for j in range(1, k + 1):
                for s in range(j + 1):
                    if not small_pair(k, j, s):
                        break
                    ell = image_scale(k, j, s)
                    self.assertTrue(1 <= ell < k)
                    # Rational upper bound on 16 * 2^(-(k-ell)/2).
                    total += Fraction(16, 2**((k-ell)//2))
            self.assertTrue(0 < total < Fraction(3, 8))

    def test_finite_example_and_overlap(self):
        v, _ = simple_prefix(27, 10)
        self.assertEqual(exceptional_ranges(27, 10, 103), [(90, 90, 4, 8)])
        # At margin 50 the first witness can cover several other ranges.
        ranges = [(27, 30, 0, 4), (31, 46, 2, 3), (47, 70, 3, 4),
                  (71, 90, 4, 8)]
        self.assertEqual(list(charges(v, ranges)), [(27, 0, 4), (71, 4, 8)])

    def test_direct_last_visits_and_disjoint_charges(self):
        for n in range(1, 128, 2):
            for steps in (0, 5, 12, 30):
                v, t = direct_prefix(n, steps)
                self.assertEqual((v, t), simple_prefix(n, steps))
                for margin in (0, Fraction(3, 2), 5):
                    limit = min(500, v[-1])
                    expected = {}
                    for h in range(min(v), limit+1):
                        a = max(i for i, x in enumerate(v) if x <= h)
                        for b in range(a+1, len(v)):
                            if v[a]*3**(b-a) <= (h+margin)*2**(t[b]-t[a]):
                                expected[h] = a
                                break
                    ranges = exceptional_ranges(n, steps, limit, margin)
                    actual = {h: a for lo, hi, a, b in ranges
                              for h in range(lo, hi+1)}
                    self.assertEqual(actual, expected)
                    end, covered = 0, set()
                    for h, a, b in charges(v, ranges):
                        self.assertTrue(end <= a < b)
                        end = b
                        self.assertEqual(expected[h], a)
                        self.assertLessEqual(v[a]*3**(b-a),
                                             (h+margin)*2**(t[b]-t[a]))
                        product = Fraction(1)
                        for x in v[a:b]:
                            product *= Fraction(3*x+1, 3*x)
                        self.assertEqual(v[b]*2**(t[b]-t[a]),
                                         v[a]*3**(b-a)*product)
                        self.assertLessEqual(v[b]-h, (h+margin)*product-h)
                        covered.update(range(h, min(v[b], limit+1)))
                    self.assertTrue(expected.keys() <= covered)
