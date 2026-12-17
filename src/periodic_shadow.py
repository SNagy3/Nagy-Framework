"""Exact valuation shadow length, not a claim of integer descent."""
from dataclasses import dataclass
from src.syracuse import closure, step

MAX_MODULUS_EXPONENT = 300


def _valuation(x):
    if not x:
        raise ValueError('valuation of zero is not finite')
    x = abs(x)
    return (x & -x).bit_length() - 1


@dataclass(frozen=True)
class Shadow:
    """None fields denote exact periodicity, not a numerical timeout."""
    distance_valuation: int | None
    full_periods: int | None
    matched_steps: int | None
    mismatch_direction: str | None


def periodic_shadow(n, word):
    """Predict exact first valuation mismatch against a repeated word.

    'higher' means strictly greater than expected; 'lower' means exactly
    the residual precision (distance valuation minus matched valuations).
    """
    if not isinstance(n, int) or n <= 0 or n % 2 == 0:
        raise ValueError('positive odd integer required')
    word = tuple(word)
    c = closure(word)
    delta = c.denominator * n - c.numerator
    if delta == 0:
        return Shadow(None, None, None, None)
    h = _valuation(delta)
    total = sum(word)
    periods, rem = divmod(h - 1, total)
    remaining = rem + 1
    j = 0
    while remaining > word[j]:
        remaining -= word[j]
        j += 1
    direction = 'higher' if remaining == word[j] else 'lower'
    return Shadow(h, periods, periods * len(word) + j, direction)


def representative_cycle_shadow(m, residues):
    """Return (Shadow, first-wrap prefix valuation) for an expanding cycle.

    Verify a supplied ordered primitive representative cycle directly;
    do not enumerate the modulus. The start is its first residue.
    """
    if not isinstance(m, int) or not 1 <= m <= MAX_MODULUS_EXPONENT:
        raise ValueError('modulus exponent must be in 1..300')
    M = 1 << m
    residues = tuple(residues)
    if (not residues or len(set(residues)) != len(residues) or
            any(not isinstance(r, int) or not 0 < r < M or r % 2 == 0
                for r in residues)):
        raise ValueError('distinct canonical odd residues required')
    word, prefix, first_wrap = [], 0, None
    for r, nxt in zip(residues, residues[1:] + residues[:1]):
        s, t = step(r)
        if s % M != nxt:
            raise ValueError('not a representative cycle')
        word.append(t)
        prefix += t
        if s >= M and first_wrap is None:
            first_wrap = prefix
    if (1 << prefix) >= 3 ** len(word) or first_wrap is None:
        raise ValueError('expanding representative cycle required')
    result = periodic_shadow(residues[0], word)
    if result.distance_valuation != m + first_wrap:
        raise ArithmeticError('wrap distance identity failed')
    return result, first_wrap
