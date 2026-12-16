# Exact wrap certificates

Exhaustive local execution through m=22 confirms all five dangerous representative cycles have exactly one wrap. For M=2^m, define k_i=(S(r_i)-r_(i+1))/M. Iterating 2^t_i r_(i+1)=3r_i+1-M*2^t_i*k_i gives (2^T-3^L)r_0=N-M*sum_i 3^(L-1-i)*2^P_(i+1)*k_i. Thus every dangerous representative cycle requires a positive wrap contribution; without it the closure is negative. This is not a proof of eventual disappearance of wraps.

|m|minimum|L|T|closure|
|---|---|---|---|---|
|10|47|26|37|-5739192681529/2404426874857|
|11|91|25|37|-2199012694031/709849655971|
|12|703|7|9|-2123/1675|
|12|871|6|7|-817/601|
|20|37147|22|30|-73973083229/30307317785|

Reproduce: python -m src.certificates 22. Local tests: 7 passed, including 340 valuation words with three representatives each. No general healing or Collatz proof claimed.
