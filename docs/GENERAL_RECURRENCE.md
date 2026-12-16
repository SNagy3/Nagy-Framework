# General fixed-pattern recurrence theorem

Let L>=1, t_i>=1, k_i in {0,1}, T=sum t_i, B=2^T, A=3^L, D=A-B>0. Require k_i=0 whenever t_i>=2 (for M>=4). For each cyclic rotation i define N_i=sum_j 3^(L-1-j)2^P_j and W_i=sum_j 3^(L-1-j)2^P_(j+1) k_(i+j), with P_j the prefix sums of the rotated valuations. Any representative cycle with this pattern must have r_i=(M W_i-N_i)/D.

Theorem: For a fixed dangerous pattern, the set of exponents m>=2 realizing it as a closed walk is eventually periodic, with period dividing ord_D(2) (period 1 if D=1). It is eventually empty unless 0<W_i<=D for every i.

Proof: The affine equations uniquely determine the displayed rational residues and satisfy 3r_i+1=2^t_i(r_(i+1)+M k_i) by direct substitution (or uniqueness of the cyclic affine system). Since N_i>0, canonical bounds 0<r_i<M hold eventually iff 0<W_i<=D for all i. Integrality of all r_i is equivalent to D dividing M W_i-N_i for every i. These congruences depend only on m modulo ord_D(2). For m>=1+max t_i, each integral r_i has residue modulo 2^(1+max t_i) equal to -N_i D^(-1) modulo that power, independent of m. Exact valuation tests therefore stabilize. When all tests hold, the affine equations and canonical bounds imply precisely the prescribed representative transitions. Distinctness, if required for primitive cycles, also stabilizes: each pair of affine functions is either identical or coincides at at most one M. This proves the theorem.

Corollary: for each bounded L there are finitely many dangerous patterns, because T<L log_2(3) and k_i is binary. The set of exponents supporting a dangerous cycle of length at most L is eventually periodic. This does not imply eventual periodicity for unbounded lengths.

The known family m=35 mod 178 implies lower asymptotic density at least 1/178 for exponents supporting dangerous cycles. This is a lower bound, not an exact density or a statement about integer Collatz cycles.

Independent exact checks of the known family at m=35,213,391 and order 178 were executed in this iteration. No full suite run claimed.
