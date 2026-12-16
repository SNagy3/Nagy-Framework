import math
import time
from collections import defaultdict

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

def find_cycle(seed, m, max_iterations=100000):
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
            return [1]
    
    return None  # No cycle found within max iterations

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

def analyze_modulus(m, dangerous_only=True):
    """Analyze all cycles at a given modulus m."""
    print(f"\n{'='*50}")
    print(f"Analyzing modulus m = {m}")
    print(f"{'='*50}")
    
    # Known dangerous cycles for specific moduli
    known_cycles = {
        10: [[47, 71, 107, 161, 121, 91, 137, 103, 155, 233, 175, 263, 395, 593, 445, 167, 251, 377, 283, 425, 319, 479, 719, 55, 83, 125]],
        11: [[91, 137, 103, 155, 233, 175, 263, 395, 593, 445, 167, 251, 377, 283, 425, 319, 479, 719, 1079, 1619, 381, 143, 215, 323, 485]],
        12: [[703, 1055, 1583, 2375, 3563, 1249, 937], [871, 1307, 1961, 1471, 2207, 3311]],
        20: [[119009, 89257, 66943, 100415, 150623, 225935, 338903, 508355, 762533, 142975, 214463, 321695, 482543, 723815, 37147, 55721, 41791, 62687, 94031, 141047, 211571, 317357]]
    }
    
    log2_3 = math.log2(3)
    cycles = known_cycles.get(m, [])
    
    # If we don't have known cycles for this modulus, find them
    if not cycles:
        print(f"Finding cycles for m={m} (this may take a while)...")
        # For larger moduli, we'll sample rather than exhaustively search
        if m > 15:
            print(f"Sampling cycles for m={m}...")
            # Sample some starting points
            samples = range(1, min(2**m, 10000), 2)
        else:
            samples = range(1, 2**m, 2)
            
        cycles = []
        visited = set()
        
        for seed in samples:
            if seed in visited:
                continue
                
            cycle = find_cycle(seed, m)
            if cycle:
                # Add all elements of the cycle to visited set
                visited.update(cycle)
                cycles.append(cycle)
    
    dangerous_cycles = []
    for i, cycle in enumerate(cycles):
        t_values, avg_t, hist = analyze_cycle(cycle, m)
        
        is_dangerous = avg_t < log2_3
        status = "DANGEROUS" if is_dangerous else "SAFE"
        
        print(f"\nCycle {i+1} (length {len(cycle)}, {status}):")
        if len(cycle) <= 10:
            print(f"Residues: {cycle}")
        else:
            print(f"First 10 residues: {cycle[:10]}...")
        
        print(f"Average t: {avg_t:.6f}")
        print(f"t-values: {t_values}")
        
        if is_dangerous:
            dangerous_cycles.append((cycle, avg_t, hist))
        
        print_histogram(hist, f"Cycle {i+1} Histogram")
    
    return dangerous_cycles

def lift_and_analyze(cycle, m_from, m_to):
    """Lift a cycle from m_from to m_to and analyze the result."""
    print(f"\nLifting cycle from m={m_from} to m={m_to}:")
    
    # Try a few representatives from the cycle
    representatives = cycle[:min(3, len(cycle))]
    found_cycle = None
    
    for rep in representatives:
        # Lift the representative
        lift = rep
        found_cycle = find_cycle(lift, m_to)
        
        if found_cycle and (len(found_cycle) > 1 or found_cycle[0] != 1):
            break
    
    if not found_cycle:
        # If no non-trivial cycle found, use the trivial cycle
        found_cycle = [1]
    
    t_values, avg_t, hist = analyze_cycle(found_cycle, m_to)
    
    print(f"Cycle at m={m_to} (length {len(found_cycle)}):")
    if len(found_cycle) <= 10:
        print(f"Residues: {found_cycle}")
    else:
        print(f"First 10 residues: {found_cycle[:10]}...")
    
    print(f"Average t: {avg_t:.6f}")
    print_histogram(hist, f"m={m_to} Cycle Histogram")
    
    return found_cycle, avg_t, hist

def main():
    """Main function to analyze dangerous cycles across moduli."""
    # Adjust these ranges as needed
    low_moduli = [10, 11, 12, 20]  # Moduli where dangerous cycles are known to exist
    high_moduli = [22, 24, 26]      # Moduli to lift to
    
    all_dangerous_cycles = {}
    
    # Analyze low moduli for dangerous cycles
    for m in low_moduli:
        dangerous_cycles = analyze_modulus(m)
        if dangerous_cycles:
            all_dangerous_cycles[m] = dangerous_cycles
    
    # Lift dangerous cycles to higher moduli
    for m, cycles in all_dangerous_cycles.items():
        for cycle_info in cycles:
            cycle, avg_t, hist = cycle_info
            for M in high_moduli:
                if M > m:  # Only lift to higher moduli
                    lift_and_analyze(cycle, m, M)
    
    # Analyze higher moduli directly for any dangerous cycles
    for m in high_moduli:
        analyze_modulus(m, dangerous_only=True)

if __name__ == "__main__":
    start_time = time.time()
    main()
    end_time = time.time()
    print(f"\nTotal execution time: {end_time - start_time:.2f} seconds")