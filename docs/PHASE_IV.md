# Phase IV

## NF-004
Local exhaustive census extended through m=25: m=23,24,25 each has only the fixed point 1. Total states across m=1..25: 33,554,431. Existing seven regression tests passed.

## NF-007
For Haar-uniform odd 2-adic input, the exact word cylinder has conditional measure 2^(-T), so finite valuations are iid geometric under this input law. This does not imply orbit equidistribution for positive integers or cycles. Pearson divergence D=sum(q_j-p_j)^2/p_j equals sum(q_j^2*2^j)-1. Exact historical values by (m,minimum): (10,47) 5/26; (11,91) 101/625; (12,703) 17/49; (12,871) 1/2; (20,37147) 7/22. Fixed point has D=3 despite mean 2. Cauchy-Schwarz yields |mean-2|<=sqrt(2D).

## NF-008
Rational interval arithmetic certifies first 20 coefficients of log2(3): [1,1,1,2,2,3,1,5,2,23,2,2,1,1,55,1,4,3,1,1]. Use log(x)=2 sum z^(2k+1)/(2k+1), z=(x-1)/(x+1); remainder bounded by 2*z^(2K+1)/((2K+1)*(1-z*z)). No floating-point assumptions.

## NF-009
For a single-wrap cycle rotate so the wrap is last. Then (3^L-2^T)r=N_negative_sign_adjusted: explicitly (3^L-2^T)r=2^(m+T)-N. Thus for dangerous words the necessary divisibility is 2^(m+T) congruent N modulo 3^L-2^T. It is not sufficient: all intermediate residues must be canonical and valuations exact. Since 3^L-2^T is odd, for each fixed word admissible exponents satisfy a periodic congruence (or none). This does not bound all words or prove healing.
