# Minimum-rotation pruning

For a positive odd primitive cycle of length L, rotate to its minimum n. Let A_j=3^j, B_j=2^P_j, N_0=0, N_(j+1)=3N_j+B_j. Put D=B_L-A_L>0. Closure forces n=N_L/D. The minimum condition at each prefix is exactly
(B_j-A_j)N_L <= D N_j.
This is an integer inequality, with strict inequality for 0<j<L in a primitive cycle.

A useful stronger ordering restriction follows directly: the first valuation is 1 for any nontrivial minimum n>1, since t>=2 gives (3n+1)/4<n. The last valuation is >=2, since t=1 increases its input and cannot return to the minimum.

## Exact finite decision
For each word of positive valuations with fixed L,T and D>0, compute N_L. Require D divides N_L. The quotient is positive odd because both are odd. Rotated closure numerators are integral multiples of D: the cyclic identities 2^t_i N_(i+1)=3N_i+D propagate divisibility since D is odd. Each quotient is odd. Therefore the affine recurrence has exactly the prescribed valuations. Check distinctness and minimum rotation to avoid repeated cycles and duplicates. This is necessary and sufficient for a primitive positive cycle with that word.

## Prefix pruning with a certified minimum H
For any candidate cycle minimum n>=H, a prefix with B_j>A_j and (B_j-A_j)H>=N_j cannot be a proper prefix of a primitive minimum-rotated cycle. This follows from strict n_j>n. Thus prune without enumerating suffixes.

## Scope
These restrictions are finite-word exclusions, not a uniform bound on L or T. They do not exclude divergence. No new computation or novelty claim is made here.
