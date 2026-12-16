import math

def v2(n):
    """Compute the 2-adic valuation of n using bit operations."""
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1

def T_m(r, m):
    """Compute T_m(r) for odd r modulo 2^m."""
    s = 3 * r + 1
    t = v2(s)
    value = s // (2 ** t)
    modulus = 2 ** m
    return value % modulus

def find_cycles(m):
    """Find all cycles in the graph of T_m for odd residues modulo 2^m."""
    residues = list(range(1, 2**m, 2))
    n = len(residues)
    index_map = {}
    for idx, r in enumerate(residues):
        index_map[r] = idx

    graph = [0] * n
    for idx, r in enumerate(residues):
        next_r = T_m(r, m)
        if next_r not in index_map:
            next_r = 1  # Fallback if needed (should not occur)
        graph[idx] = index_map[next_r]

    visited = [False] * n
    cycles = []
    for i in range(n):
        if visited[i]:
            continue
        path = []
        current = i
        while not visited[current]:
            visited[current] = True
            path.append(current)
            current = graph[current]
            if current in path:
                cycle_start = path.index(current)
                cycle_indices = path[cycle_start:]
                cycle_residues = [residues[idx] for idx in cycle_indices]
                cycles.append(cycle_residues)
                break
    return cycles

log2_3 = math.log2(3)
m_list = list(range(10, 30))  # From m=10 to m=30

for m in m_list:
    cycles = find_cycles(m)
    dangerous_cycles = []
    for cycle in cycles:
        t_sum = 0
        for r in cycle:
            s = 3 * r + 1
            t = v2(s)
            t_sum += t
        avg_t = t_sum / len(cycle)
        if avg_t < log2_3:
            dangerous_cycles.append((cycle, avg_t))
    print(f"For m={m}, number of cycles: {len(cycles)}")
    if dangerous_cycles:
        print(f"  Found {len(dangerous_cycles)} dangerous cycles:")
        for cycle, avg_t in dangerous_cycles:
            print(f"    Cycle: {cycle}, avg_t={avg_t}")
    else:
        print("  No dangerous cycles.")