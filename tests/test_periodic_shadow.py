import unittest
from itertools import product

from src.certificates import census
from src.periodic_shadow import periodic_shadow, representative_cycle_shadow
from src.syracuse import step


def direct_mismatch(start, word, limit):
    """Direct odd integer iteration, bounded explicitly."""
    n = start
    for i in range(limit):
        n = 3*n+1
        t = 0
        while n % 2 == 0:
            n //= 2
            t += 1
        expect = word[i % len(word)]
        if t != expect:
            return i, 'higher' if t > expect else 'lower'
    return None


class PeriodicShadowTests(unittest.TestCase):
    def test_exhaustive_small_words_and_starts(self):
        for length in range(1, 5):
            for word in product(range(1, 4), repeat=length):
                for n in range(1, 256, 2):
                    answer = periodic_shadow(n, word)
                    actual = direct_mismatch(n, word, 128)
                    if answer.matched_steps is None:
                        self.assertIsNone(actual)
                        self.assertEqual(n, 1)
                        self.assertEqual(set(word), {2})
                    else:
                        self.assertEqual(actual, (answer.matched_steps,
                                                  answer.mismatch_direction))
                        self.assertEqual(answer.full_periods,
                                         answer.matched_steps // length)

    def test_historical_cycles_all_rotations(self):
        for m in (10, 11, 12, 20):
            for c in census(m):
                if not c['dangerous']:
                    continue
                residues = c['residues']
                for j in range(len(residues)):
                    rotated = residues[j:] + residues[:j]
                    word = tuple(step(x)[1] for x in rotated)
                    answer, first = representative_cycle_shadow(m, rotated)
                    self.assertEqual(answer.distance_valuation, m + first)
                    self.assertEqual(direct_mismatch(rotated[0], word, 512),
                                     (answer.matched_steps, answer.mismatch_direction))

    def test_recurring_families_and_positive_lifts(self):
        families = [(12, 25, 601, 128, 817, (1,1,2,1,1,1)),
                    (35, 178, 179, 64, 251, (1,1,2,1,1))]
        for first_m, period, D, B, N, word in families:
            for m in range(first_m, 301, period):
                M = 1 << m
                r, remainder = divmod(B*M-N, D)
                self.assertEqual(remainder, 0)
                x, residues = r, []
                for t in word:
                    residues.append(x)
                    y, actual = step(x)
                    self.assertEqual(t, actual)
                    x = y % M
                self.assertEqual(x, r)
                s, wrap = representative_cycle_shadow(m, residues)
                self.assertEqual(wrap, sum(word))
                self.assertEqual(s.full_periods, (m+wrap-1)//wrap)
                for q in (0, 1, 2, 7, 128):
                    n = r + M*q
                    result = periodic_shadow(n, word)
                    self.assertEqual(direct_mismatch(n, word, 512),
                                     (result.matched_steps, result.mismatch_direction))

    def test_reject_invalid_and_over_cap(self):
        for args in [(301, (1,)), (12, (1,)), (12, (871,)), (12, (1,1))]:
            with self.assertRaises(ValueError):
                representative_cycle_shadow(*args)
        for args in [(0, (1,)), (2, (1,)), (3, ()), (3, (0,))]:
            with self.assertRaises(ValueError):
                periodic_shadow(*args)

    def test_examples(self):
        a, first = representative_cycle_shadow(12, (871,1307,1961,1471,2207,3311))
        self.assertEqual((a.distance_valuation, a.full_periods, a.matched_steps,
                          a.mismatch_direction, first), (19, 2, 15, 'higher', 7))
        self.assertIsNone(periodic_shadow(1, (2,)).matched_steps)
