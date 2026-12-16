# Distinct-orbit obstruction

Let n_i=S^i(n), n odd >=3, T_L=sum_{i<L} v2(3n_i+1). Exact telescoping gives
T_L = L log2(3) - log2(n_L/n) + sum_{i<L} log2(1+1/(3n_i)).

If n_0,...,n_{L-1} are distinct and all >=n, their increasing rearrangement is bounded below by n+2j. Therefore
sum log2(1+1/(3n_i)) <= (1/(3 ln 2)) sum_{j=0}^{L-1} 1/(n+2j)
<= (1/(3 ln 2)) [1/n + (1/2) ln(1+2(L-1)/n)].
If n_L>=n, this bounds T_L-L log2(3) by the same expression. Equivalently,
2^T_L/3^L <= exp(1/(3n)) (1+2(L-1)/n)^(1/6).
The stronger inequality with factor n/n_L holds without the final non-descent condition.

Any nonrepeating integer orbit tends to infinity, because only finitely many positive integers lie below any fixed bound. Thus the Cesaro mean of log2(1+1/(3n_i)) tends to zero, and limsup T_L/L <= log2(3). This is necessary, not sufficient. Repeating orbits require separate cycle exclusion.

For a positive cycle of length L with minimum n and distinct odd states, the same telescoping and harmonic estimate hold with n_L=n and T_L>L log2(3). This gives an explicit necessary inequality on n,L,T_L, but does not exclude all cycles.

No universal lower bound on canonical representatives has been proved. The harmonic bound is a direct integer constraint, not a claim of novelty or proof of Collatz. No computational tests were executed in this iteration.