# Collatz-aligned research direction

The representative recurrence results are auxiliary, not a proof of Collatz. Prioritize exact integer descent.

## NF-032: Descent equivalence
For positive odd n define S(n)=(3n+1)/2^v2(3n+1). Collatz is equivalent to every odd n>1 having some j>=1 with S^j(n)<n. Necessity follows from reaching 1; sufficiency follows by strong induction.

For a realized valuation prefix of length L, T=sum t_i, P_j=sum_{i<j}t_i, N=sum_{j=0}^{L-1}3^(L-1-j)2^P_j, we have 2^T S^L(n)=3^L n+N. Thus descent occurs exactly when (2^T-3^L)n>N. If 2^T<=3^L, descent is impossible at that prefix. If 2^T>3^L, the obstruction is a finite threshold n<=N/(2^T-3^L).

## NF-033: Exact finite cylinder coverage
Every valuation prefix defines one odd residue class modulo 2^(T+1), via n=(2^T-N)*inverse(3^L) mod 2^(T+1). For a finite collection of descent prefixes, each contracting cylinder certifies all its members above its exact threshold. Finite exceptions must be checked separately. No finite collection covers all odd inputs: for any maximum prefix length K, n=2^(K+1)-1 realizes K consecutive valuations 1 and has no descent during those steps. Hence a universal proof must use an unbounded argument or a different induction invariant.

## NF-034: Exact bridge from representative walks
For n_i=r_i+M q_i with canonical r_i and representative pattern t_i,k_i, if the true valuation equals t_i then q_(i+1)=(3q_i)/2^t_i+k_i. Equality of valuations is guaranteed when 2^t_i divides q_i (for t_i<m); otherwise it must be checked directly. This formula is conditional on matching valuations and integer q_(i+1). A modular cycle does not imply a true integer cycle.

## NF-035: Non-descent tree
Study the tree of valuation prefixes for which all intermediate affine descent inequalities fail for at least one positive odd integer n in the cylinder. Distinguish finite realizability, infinite 2-adic branches, and a single positive integer realizing an infinite branch. Compactness in Z_2 does not establish the latter. In particular -1 realizes the all-ones infinite word but is not positive.

## Decision
Suspend density expansion unless it supplies a concrete integer obstruction. Next implement exact descent-cylinder certificates and investigate bounds on positive-integer realizability of non-descent branches. No claim of universal descent or Collatz proof is made.
