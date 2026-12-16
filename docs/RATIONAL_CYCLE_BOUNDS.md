# Rational cycle and prefix crossing bounds

For a primitive positive odd cycle of length L and minimum n, write B=2^T, A=3^L. Telescoping gives B/A=product(1+1/(3n_i)). Distinctness and the minimum imply, after sorting, n_i>=n+2i. Hence
B/A <= product_{j=0}^{L-1}(3n+6j+1)/(3n+6j).
The right side decreases strictly with n. For any certified lower bound H on the cycle minimum, a candidate (L,T) is excluded whenever
B product_{j=0}^{L-1}(3H+6j) > A product_{j=0}^{L-1}(3H+6j+1).
This is an exact integer test. For fixed L the weakest candidate T is the smallest integer with 2^T>3^L, namely bit_length(3^L). Excluding it excludes every larger T. This test does not exclude unbounded lengths.

For a non-descending distinct prefix, the same product bounds B/A because n_L>=n. At the first multiplicative crossing L, T_{L-1}< (L-1)log2(3) and T_L>L log2(3). If n_L>=n then B/A obeys the rational bound. A crossing is not guaranteed, and a bound on crossing lengths is not established.

## Sharper conditional divergence criterion
For any nonrepeating positive orbit, n_i tends to infinity, so the average additive logarithmic correction tends to zero. The exact identity implies limsup T_L/L <= log2(3). Conversely, if limsup T_L/L > log2(3), the orbit cannot be nonrepeating, and must enter a cycle. This does not identify the cycle. If liminf T_L/L > log2(3), the same conclusion holds. To prove Collatz via this route one still needs a deterministic valuation theorem for all nonrepeating positive orbits, or another contradiction.

No numerical search or literature review is claimed in this commit.