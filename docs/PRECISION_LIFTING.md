# Exact precision-aware lifting (NF-005)

If n=r mod 2^m and t=v2(3r+1)<m, then S(n)=(3r+1)/2^t mod 2^(m-t). The output precision loses t bits. Otherwise the valuation is unresolved.

For a positive valuation word let T=sum(t_i), P_j=sum_{i<j}t_i and N=sum_j 3^(L-1-j)*2^P_j. The exact word cylinder is n=(2^T-N)*3^(-L) mod 2^(T+1). Necessity follows from the affine iterate and odd final value. Sufficiency follows by induction, reducing the congruence to the suffix after division by 2^t_0; for L=1 the congruence directly forces the valuation. Every finite word occurs in infinitely many positive integers.

Periodic closure requires n=N/(2^T-3^L). Dangerous words have a negative candidate, so cannot be positive integer cycles. This does not exclude safe cycles or divergence. Finite word feasibility alone cannot prove healing.
