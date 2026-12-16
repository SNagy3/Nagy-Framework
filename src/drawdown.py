"""Exact phase counts for the odd Collatz drawdown bound.

Run with python -m src.drawdown. All certification uses integers.
"""
from fractions import Fraction
from itertools import accumulate


def increments(block):
    """All generic floor increments for positions 1,...,block.

    Rotate the phase from 0 to 1. At position j the floor increases
    when 2**phase crosses 2**ceil(j*log2(3))/3**j.
    """
    if block < 1:
        raise ValueError("positive block length required")
    floors, cuts = [], []
    power = 1
    for j in range(block):
        power *= 3
        f = power.bit_length() - 1
        floors.append(f)
        cuts.append((Fraction(1 << (f+1), power), j))
    yield tuple(b-a for a, b in zip(floors, floors[1:]))
    for _, index in sorted(cuts):
        floors[index] += 1
        yield tuple(b-a for a, b in zip(floors, floors[1:]))


def paths(width, changes):
    """Count offsets 0 <= e_j < width with strictly increasing totals."""
    if width < 1:
        raise ValueError("positive integer width required")
    ways = [1]*width
    for delta in changes:
        if delta not in (1, 2):
            raise ValueError("each floor increment must be 1 or 2")
        suffix = list(accumulate(ways[::-1]))[::-1]
        ways = [suffix[max(0, e+1-delta)] for e in range(width)]
    return sum(ways)


def max_paths(width, block):
    return max(paths(width, changes) for changes in increments(block))


def growth_cutoff(count, block, scale=1000):
    """Largest a on the 1/scale grid with count**a < 3**block."""
    if count <= 1 or block < 1 or scale < 1:
        raise ValueError("count > 1 and positive block and scale required")
    limit = 3**(block*scale)
    lo, hi = 0, limit.bit_length()//(count.bit_length()-1) + 1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if count**mid < limit:
            lo = mid
        else:
            hi = mid
    return Fraction(lo, scale)


if __name__ == "__main__":
    block = 512
    print("ratio | block | maximum paths | certified growth exponent")
    for width in range(2, 10):
        count = max_paths(width, block)
        print(2**width, block, count, growth_cutoff(count, block), sep=" | ")
