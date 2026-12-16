# Fixed-word single-wrap healing

Rotate a single-wrap cycle so its wrap is last. Put M=2^m, A=3^L, B=2^T, D=A-B>0 and N=sum_j 3^(L-1-j)2^P_j. Then D*r=B*M-N. Since r<M, (B-D)*M<N. Consequently if A<2B, then M<N/(2B-A). This is a finite bound for that subclass, not all dangerous words.

For arbitrary dangerous words, the last wrap must have valuation 1, since S(r)<M for t>=2 and canonical r<M. Hence the final pre-wrap residue is (2(r+M)-1)/3. Its canonical bound requires 2r<M+1, giving (2B-D)*M<2N+D. If A<3B, this gives M<(2N+D)/(3B-A).

Neither bound applies when A>=3B. In fact universal fixed-word healing is false: word (1,1) has A=9,B=4,N=5,D=5. For m congruent 0 mod 4, M=2^m, r=(4M-5)/5 is integral but violates the final wrap bound. This illustrates why divisibility alone is insufficient. A genuine counterexample is word (1,1,1,1), A=81,B=16,N=65,D=65; classification requires checking intermediate bounds rather than assuming healing. The latter is a candidate only, not a certified counterexample.

Correction: no universal fixed-word healing claim is established here. Only the conditional bound above is proved.
