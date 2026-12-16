"""Exact arithmetic reference; no statistical proof assumptions."""
from fractions import Fraction

def step(n):
    if n <= 0 or n % 2 == 0:
        raise ValueError('positive odd integer required')
    a = 3*n+1
    t = (a & -a).bit_length()-1
    return a >> t, t

def representative_step(r, m):
    if m < 1 or not 0 < r < 1 << m:
        raise ValueError('invalid canonical residue')
    s,t = step(r)
    return s % (1 << m),t

def closure(word):
    word = tuple(word)
    if not word or any(not isinstance(t,int) or t<1 for t in word):
        raise ValueError('nonempty positive integer valuation word required')
    numerator, power = 0, 0
    for t in word:
        numerator = 3*numerator + (1 << power)
        power += t
    return Fraction(numerator, (1 << power)-3**len(word))

def positive_cycle(word):
    word = tuple(word)
    n = closure(word)
    if n.denominator != 1 or n <= 0 or n.numerator % 2 == 0:
        return False
    x = int(n)
    for t in word:
        x, actual = step(x)
        if actual != t:
            return False
    return x == n
