# Fixed-word bounds and infinite counterexample to permanent healing

For a single-wrap dangerous cycle rotated so the wrap is last, put M=2^m, A=3^L, B=2^T, D=A-B>0. Then D*r=B*M-N. Since r<M, if A<2B then M<N/(2B-A). The last wrap necessarily has valuation 1, so its pre-wrap residue (2(r+M)-1)/3 is <M, implying 2r<M+1. If A<3B this yields M<(2N+D)/(3B-A). These bounds are conditional.

## Infinite family

For w=(1,1,2,1,1), L=5,T=6,N=251,D=179. For every m=35+178k, k>=0, let M=2^m. The five residues are (64M-251)/179, (96M-287)/179, (144M-341)/179, (108M-211)/179, (162M-227)/179. The final unreduced image is (243M-251)/179 = M+r0.

Proof: exact modular exponentiation gives 2^178=1 mod 179 and 64*2^35=251 mod 179. Thus r0 is integral for the entire progression. Since m>=35, r0 mod 128 is constant (179 is odd), so the exact valuation word agrees with the directly checked base case by the valuation-cylinder theorem. The displayed affine expressions follow by applying each valuation. All five residues are strictly between 0 and M and distinct for M>=2^35, by their slopes and intercepts. The final image wraps exactly once. Hence each is a length-five dangerous cycle with T/L=6/5. This disproves eventual absence of dangerous cycles in the canonical representative graph, even for a fixed word. It does not disprove Collatz.

Verified directly at m=35,213,391; the last is outside the historical experimental cap of 300 and is only an algebraic spot check, not exhaustive enumeration.
