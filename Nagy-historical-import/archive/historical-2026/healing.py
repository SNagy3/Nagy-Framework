import math

def v2(n):
    """Compute the 2-adic valuation of n using bit operations."""
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1

def T_m(r, m):
    """Compute T_m(r) for odd residue r modulo 2^m."""
    s = 3 * r + 1
    t = v2(s)
    value = s // (2 ** t)
    modulus = 2 ** m
    return value % modulus

def find_cycle(seed, m, max_iterations=10000):
    """Find the cycle containing a given seed in the T_m graph."""
    visited = {}
    path = []
    current = seed
    
    for i in range(max_iterations):
        if current in visited:
            cycle_start = visited[current]
            cycle = path[cycle_start:]
            return cycle
        
        visited[current] = len(path)
        path.append(current)
        current = T_m(current, m)
        if current == 1:  # Check if we reach the trivial cycle
            break
    
    # If we reach 1, the cycle is trivial
    return [1]

def analyze_cycle(cycle, m):
    """Analyze a cycle, computing t-values and statistics."""
    if not cycle:
        return [], 0, []
    
    t_values = [v2(3*r+1) for r in cycle]
    avg_t = sum(t_values) / len(t_values)
    
    # Create histogram of t-values
    max_t = max(t_values) if t_values else 0
    histogram = [0] * (max_t+2)  # +2 to avoid index errors
    for t in t_values:
        if t < len(histogram):
            histogram[t] += 1
    
    # Normalize histogram
    total = len(t_values)
    norm_histogram = [count/total for count in histogram]
    
    return t_values, avg_t, norm_histogram

def print_histogram(histogram, title):
    """Print a text-based histogram."""
    print(f"\n{title}")
    print("t-value | Frequency")
    print("--------|----------")
    for j in range(1, len(histogram)):
        if histogram[j] > 0:
            bar = "#" * int(histogram[j] * 50)  # Scale for visibility
            print(f"{j:7} | {bar} ({histogram[j]:.3f})")

# Known dangerous cycle at m=20 (from earlier computation)
m20_cycle = [119009, 89257, 66943, 100415, 150623, 225935, 338903, 508355, 762533, 142975, 214463, 321695, 482543, 723815, 37147, 55721, 41791, 62687, 94031, 141047, 211571, 317357]
print("Dangerous cycle at m=20:")
print(f"Residues: {m20_cycle}")
print(f"Cycle length: {len(m20_cycle)}")

# Analyze the m=20 cycle
t_values_20, avg_t_20, hist_20 = analyze_cycle(m20_cycle, 20)
print(f"t-values: {t_values_20}")
print(f"Average t: {avg_t_20:.6f}")

# Find the cycle at m=22 for a representative residue from the m=20 cycle
# We use the first residue and lift it to m=22 by adding multiples of 2^20
representative = m20_cycle[0]
m22_cycle = None
for k in range(4):  # Check a few lifts; might need to adjust range
    lift = representative + k * (2**20)
    cycle_candidate = find_cycle(lift, 22)
    if cycle_candidate and cycle_candidate != [1]:
        m22_cycle = cycle_candidate
        break

if m22_cycle is None:
    # If no non-trivial cycle found, use the trivial cycle
    m22_cycle = [1]
    print("\nNo non-trivial cycle found at m=22. Using trivial cycle.")
else:
    print(f"\nFound a cycle at m=22 with length {len(m22_cycle)}")

# Analyze the m=22 cycle
t_values_22, avg_t_22, hist_22 = analyze_cycle(m22_cycle, 22)
print(f"Average t at m=22: {avg_t_22:.6f}")

# Print histograms
print_histogram(hist_20, "m=20 Cycle Histogram")
print_histogram(hist_22, "m=22 Cycle Histogram")

# Compare with geometric distribution
print("\nComparison with geometric distribution (0.5^j):")
print("t-value | m=20 freq | m=22 freq | Geometric")
print("--------|-----------|-----------|----------")
max_j = max(len(hist_20), len(hist_22))
for j in range(1, max_j):
    freq20 = hist_20[j] if j < len(hist_20) else 0
    freq22 = hist_22[j] if j < len(hist_22) else 0
    geo = 0.5**j
    print(f"{j:7} | {freq20:9.6f} | {freq22:9.6f} | {geo:9.6f}")