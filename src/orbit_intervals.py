"""Finite checks for Nagy_Orbit_Intervals.tex. No assumption of divergence."""
from fractions import Fraction
from math import ceil

from src.syracuse import step


def small_pair(k, j, s, shift=20):
    """Equation (2) with a configurable shift for small exhaustive tests."""
    return (3**s * (1 + min(j, k - j))**4 << shift) < 1 << j


def surviving_words(k, shift=20):
    """Count words with no small pair by prefix length and number of ones."""
    if k < 0 or shift < 0:
        raise ValueError("length and shift must be nonnegative")
    counts = [1]
    for j in range(1, k + 1):
        row = [0] * (j + 1)
        for s, count in enumerate(counts):
            row[s] += count
            row[s + 1] += count
        for s in range(j + 1):
            if small_pair(k, j, s, shift):
                row[s] = 0
        counts = row
    return sum(counts)


def image_scale(k, j, s):
    """Rounded image length exponent for fixed prefix counts, section 3."""
    if not 0 <= s <= j <= k:
        raise ValueError("require 0 <= s <= j <= k")
    return k + 1 - j + (3**s - 1).bit_length()


def simple_prefix(n, steps):
    """Return distinct odd states and cumulative division counts up to a cap."""
    if n < 1 or n % 2 == 0 or steps < 0:
        raise ValueError("require a positive odd start and nonnegative cap")
    values, totals, seen = [n], [0], {n}
    for _ in range(steps):
        n, t = step(n)
        if n in seen:
            break
        seen.add(n)
        values.append(n)
        totals.append(totals[-1] + t)
    return values, totals


def exceptional_ranges(n, steps, limit, margin=0):
    """Return (lo, hi, a, b) with inclusive heights and a minimizing witness.

    Last visits are relative only to the finite prefix. Each nonfinal suffix
    minimum a owns heights from n_a through the next suffix minimum minus 1.
    Minimize 3**b / 2**T_b over b > a in the same backward pass.
    """
    if margin < 0 or limit < 1:
        raise ValueError("require a nonnegative margin and positive limit")
    values, totals = simple_prefix(n, steps)
    last = len(values) - 1
    floor, b = values[last], last
    ranges = []
    for a in range(last - 1, -1, -1):
        if values[a] < floor:
            prediction = Fraction(values[a] * 3**(b-a), 1 << (totals[b]-totals[a]))
            lo = max(values[a], ceil(prediction - margin))
            hi = min(floor - 1, limit)
            if lo <= hi:
                ranges.append((lo, hi, a, b))
            floor = values[a]
        if 1 << (totals[b]-totals[a]) < 3**(b-a):
            b = a
    return ranges[::-1]


def charges(values, ranges):
    """Greedy covering in Theorem 3. Yields (height, start, end) per block."""
    cutoff = 1
    for lo, hi, a, b in ranges:
        h = max(cutoff, lo)
        if h <= hi:
            yield h, a, b
            cutoff = values[b]
