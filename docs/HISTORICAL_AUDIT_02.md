# Audit 02
Actual independent local Python census m=8..23 reproduced all five historical dangerous cycles and no others; m=23 has only (L,T,min)=(1,2,1). Timeout regression checks passed (seed 3,m8,budget0 -> timeout; seed1 -> trivial; seed47,m10,budget100 -> cycle).
Exact wrap edges (m,L,source,unreduced successor,reduced successor):
10,26,719,1079,55
11,25,1619,2429,381
12,6,3311,4967,871
12,7,3563,5345,1249
20,22,723815,1085723,37147
Each historical dangerous cycle has exactly one wrap edge. Since S(r)<= (3r+1)/2 <2*2^m for canonical r, every edge has wrap indicator e in {0,1}. Exact recurrence 2^t r_next=3r+1-e*2^(m+t). Iteration gives (2^T-3^L)r0=N-2^m W, W=sum e_j 2^P_(j+1)3^(L-1-j). If T<L log2(3), then W>0. Thus every dangerous canonical cycle necessarily uses at least one artificial wrap. This does not imply that every wrapped cycle is dangerous or that integer trajectories descend.
Precision-aware lifting: a valuation word with total T requires T+1 input bits to certify its valuations and odd endpoint; to determine endpoint modulo 2^k requires T+k bits. This follows directly from affine iteration and oddness. Fixed-width canonical graph lifting cannot replace this rule.
Historical healing.py inspected directly from GitHub; timeout fallback confirmed. Local corrected audit implementation tested, historical source unchanged. Full lift-tree audit, higher census and proof remain open. No novelty claim.