# Nagy Framework

Computational Number Theory & Syracuse Dynamics

Research program on Syracuse dynamics, modular healing, and integer-cycle obstructions. Historical work by Stephen L. Nagy and AI collaborators. This repository does not claim a proof of Collatz.

- `docs/`: reconstructed project history, claim audit and research roadmap.
- `src/`: exact arithmetic reference implementation.
- `tests/`: regression tests.
- [Historical archive](archive/historical-2026/)

## Current work on divergence

[How far must a slowly escaping Collatz orbit fall?](papers/Nagy_Orbit_Drawdowns.pdf)
([LaTeX](papers/Nagy_Orbit_Drawdowns.tex)) bounds the falls required in
a hypothetical divergent orbit, counting odd steps only. If the orbit
stays below a fixed quadratic bound even along an infinite subsequence,
its values must fall by a factor greater than 3.836 at arbitrarily late
times. Section 5 excludes an uncountable family of expanding valuation
sequences from realization by a single positive integer. Faster escape
and escape with deeper falls remain open.

Run `python -m src.drawdown` to reproduce the eight integer certificates
for the growth thresholds in Section 4. The [tests](tests/test_drawdown.py)
also compare small cases with direct enumeration.

## Earlier interval bound

[Interval counts and the cost of rising Collatz minima](papers/Nagy_Orbit_Intervals.pdf)
([LaTeX](papers/Nagy_Orbit_Intervals.tex)) develops the
[future-minimum argument](docs/FUTURE_MINIMUM_CHAINS.md).

The draft bounds how many distinct values one orbit can have in any translated
interval. It then bounds the height gained from the additive term between
successive future minima. Theorem 3 applies to every later odd step after
the last visit at or below a given height. Its exceptions concern heights.
Several heights can share a last visit.

The remaining problem is to exclude an infinite expanding tail from a
positive integer. Nontrivial cycles require a separate argument. The
[finite checks](tests/test_orbit_intervals.py) cover the interval arithmetic,
parity counts and disjoint charging argument. All last visits in the code
are relative to a finite prefix.

Run `python -m unittest discover -s tests -v` from the repository root (Python 3.10+).
