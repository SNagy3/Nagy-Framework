# Exact descent obstructions
Re-executed local non_descent.py through depth 14. Counts 1,2,3,7,12,30,85,173,476,961,2652,8045,17637,51033. No finite-upper-bound surviving cylinders at these depths. Independently compared complete predicted survivor sets against direct trajectories for all odd starts 3..9999 at depths 1..8; all matched.

## Lifting digit
Let r be canonical representative of a length-L cylinder, B=2^T, A=3^L, x=(Ar+N)/B (positive odd). A child with valuation t has representative r'=r+2Bc, 0<=c<2^t. Its valuation condition is 3x+1+6Ac=2^t mod 2^(t+1). Dividing by two gives c=((2^(t-1)-(3x+1)/2)*inverse(3A)) mod 2^t. Thus c=0 iff v2(3x+1)=t. Eventual zero digits merely encode an actual integer orbit; this alone is not an obstruction.

## Density bound
For each finite depth L, the surviving set is a finite union of cylinders, possibly truncated by finite upper bounds. Finiteness follows from n>=3 and the exact inequality B'n<=A'n+N', bounding each child valuation. Only unbounded cylinders contribute natural density, and they require 2^T<3^L. Uniform odd residues give independent geometric valuations with P(t=j)=2^-j for finite words (cylinder density 2^-T). Markov's inequality applied to 2^(-T/2) yields relative survivor density <= (sqrt(3)/(2^(3/2)-1))^L. Consequently the permanently non-descending set has upper relative natural density zero. This is a classical type of almost-all descent result, not universal descent or a novelty claim.

## Finite exception reduction
If a permanently non-descending positive start ever has 2^T>3^L, its start is bounded by floor(N/(2^T-3^L)). Each such prefix permits finite exact verification, but infinitely many prefixes remain and no uniform bound is known. If no such prefix occurs, T_L<L log_2 3 at every depth. Excluding positive integers with this property remains open. Do not infer universal descent from zero density or from finite depth results.
