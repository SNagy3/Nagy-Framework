# Exact periodic-word shadowing (NF-005, NF-006, NF-009, NF-010)

2026-12-17. Derived here from existing affine closure and precision identities.
No priority claim; no external literature comparison completed.

## The first-mismatch theorem

Let w=(t_0,...,t_(L-1)) be a nonempty positive-integer valuation word,
P_j=sum of its first j valuations, T=P_L, A=3^L, B=2^T and
N=sum_j 3^(L-1-j)2^P_j. Let c=N/(B-A), a rational odd 2-adic integer.
Extend P to the infinite repetition of w, so P_(kL+j)=kT+P_j.

For a positive odd integer n, if n=c then the complete valuation
sequence is w repeated (a positive integer cycle, not necessarily
primitive). Otherwise let h=v2((B-A)n-N), which is finite and >=1.
The exact number J of initial matching valuations satisfies
P_J<h<=P_(J+1). In particular the number of complete matching copies is

    K = floor((h-1)/T).

At the first mismatch, if h=P_(J+1), the actual valuation is strictly
larger than t_(J mod L). If h<P_(J+1), the actual valuation is exactly
h-P_J, strictly smaller than the expected valuation.

Proof: For each cyclic rotation i let N_i be its affine numerator
and c_i=N_i/(B-A). Each N_i and B-A is odd; the rotated closure identity
2^t_i c_(i+1)=3c_i+1 makes each c_i an odd 2-adic rational with
v2(3c_i+1)=t_i. At a stage where all valuations so far match,
the difference between the integer state and c_i is
3^j(n-c)/2^P_j. Its valuation is h-P_j (the denominator B-A is odd).
The next valuation is the valuation of 3c_i+1 plus three times that
difference. If h-P_j>t_i, it is t_i; if h-P_j<t_i, it is h-P_j;
if equal, the odd parts add to an even number, so it is >t_i.
This proves the criterion by induction; the case n=c follows directly
from the rotated identities. Since P_j strictly increases without
bound, every n!=c has a finite first mismatch.

Consequences:
- Exact periodic-word cylinder: n matches k copies iff
  (B-A)n-N is divisible by 2^(kT+1), including the n=c case.
- A dangerous word (A>B) has c<0. No positive integer can realize
  it forever; indeed h<=floor(log2((A-B)n+N)), giving an explicit
  logarithmic-in-n bound on the duration for a fixed word.
- Any eventually periodic infinite valuation word realized by a
  positive integer forces an eventual positive integer cycle. A
  divergent positive orbit must have a non-eventually-periodic
  valuation sequence. This does not eliminate aperiodic divergent
  trajectories or positive nontrivial cycles.

## Exact connection to representative cycles

Let r_i be a primitive dangerous canonical cycle modulo M=2^m, with
wrap indicators k_i=(S(r_i)-r_(i+1))/M in {0,1}. Set D=A-B>0 and
W=sum_i k_i 3^(L-1-i)2^P_(i+1). By the wrap identity,

    D*r_0+N = M*W.

There must be at least one wrap. Let b be the cumulative valuation
P_(i+1) at the first wrap. All nonzero summands of W have distinct
strictly increasing valuations P_(i+1), so v2(W)=b, exactly.
Therefore for the genuine integer orbit starting at the canonical
representative r_0,

    h=m+b,   K=floor((m+b-1)/T).

This holds for any rotation of the cycle, including multi-wrap
patterns. For any positive lift n=r_0+M*q, q>=0, the exact formula is
h=m+v2(W+D*q). The first-mismatch theorem then applies without any
assumption that S descends to a fixed-modulus quotient.

For the historical length-six single-wrap family m=12+25k,
w=(1,1,2,1,1,1), D=601, N=817, W=B=128 (see
SINGLE_WRAP_RECURRENCE.md). Here b=7. Exact direct integer checks:

| m | complete matched copies | matched odd steps | mismatch expected -> actual |
|---|---:|---:|---|
| 12 | 2 | 15 | 1 -> 4 |
| 37 | 6 | 37 | 1 -> 2 |
| 62 | 9 | 58 | 1 -> 2 |
| 287 | 41 | 251 | 1 -> 8 |

At m=12, the canonical start is 871. The genuine orbit first breaks
the periodic valuation word on its sixteenth odd step, not at the
first canonical wrap. Recurring patterns can shadow true integer
orbits for longer as m increases, but this does not imply that one
fixed positive integer realizes the infinite periodic word. Nor does
the mismatch imply descent, convergence, or geometric frequencies.

The historical 2025 lift algorithm refines seed residues and traces
new canonical graphs; it does not track these genuine integer
valuation cylinders. This result supplies an exact alternative for
testing valuation persistence, not a redefinition of the original
conjecture. Original texts are unchanged.

## Reproduction and limits

Run python -m unittest discover -s tests -p test_periodic_shadow.py -v.
The direct comparison independently computes valuations by repeated
integer division, not by the closure formula. It tests all 120 words
with lengths 1..4 and entries 1..3 against all 128 positive odd
starts below 256 (15,360 pairs); all 86 rotations of the five
historical dangerous cycles after a finite census of m=10,11,12,20;
and both explicit recurring families at all 14 exponents <=300
(70 targeted positive lifts). No census of high moduli is claimed.
Direct comparisons have explicit step limits; they are checks of the
theorem, not a substitute for its proof. The family result at m=391
reported historically was NOT repeated; active regression coverage
has been restricted to m<=300.
