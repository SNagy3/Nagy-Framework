#!/usr/bin/env python3
# syracuse_analysis.py

import math
import time

LOG2_3 = math.log(3, 2)

def v2(n: int) -> int:
    """Return 2-adic valuation of n (number of trailing zeros in binary)."""
    return (n & -n).bit_length() - 1

def syracuse_step(r: int, m: int):
    """Compute successor of odd residue r modulo 2^m, with its t label."""
    val = 3 * r + 1
    t = v2(val)
    succ = (val >> t) % (1 << m)
    return succ, t

def build_graph(m: int):
    """Build Syracuse residue graph for modulus 2^m."""
    nodes = list(range(1, 1 << m, 2))
    index = {r: i for i, r in enumerate(nodes)}
    nxt = [0] * len(nodes)
    tvals = [0] * len(nodes)
    for i, r in enumerate(nodes):
        s, t = syracuse_step(r, m)
        nxt[i] = index[s]
        tvals[i] = t
    return nodes, nxt, tvals

def find_cycles(nxt):
    """Decompose functional graph into cycles. Return list of lists of node indices."""
    n = len(nxt)
    state = [0] * n
    cycles = []
    for start in range(n):
        if state[start] != 0:
            continue
        cur = start
        stack = []
        while state[cur] == 0:
            state[cur] = 1
            stack.append(cur)
            cur = nxt[cur]
        if state[cur] == 1:
            if cur in stack:
                pos = stack.index(cur)
                cycles.append(stack[pos:])
        for v in stack:
            state[v] = 2
    return cycles

def cycle_stats(cycle, tvals):
    ts = [tvals[v] for v in cycle]
    L = len(ts)
    avg_t = sum(ts) / L
    return {
        "length": L,
        "avg_t": avg_t,
        "min_t": min(ts),
        "max_t": max(ts),
    }

def analyze_modulus(m: int, verbose=False):
    start_time = time.time()
    nodes, nxt, tvals = build_graph(m)
    cycles = find_cycles(nxt)
    safe, dangerous = 0, 0
    results = []
    for cyc in cycles:
        stats = cycle_stats(cyc, tvals)
        results.append(stats)
        if stats["avg_t"] >= LOG2_3:
            safe += 1
        else:
            dangerous += 1
    elapsed = time.time() - start_time
    if verbose:
        print(f"\n=== Analyzing modulus 2^{m} = {1<<m} ===")
        print(f"Found {len(cycles)} cycles in {elapsed:.2f}s:")
        print(f"  - {safe} safe cycles (avg_t >= {LOG2_3:.4f})")
        print(f"  - {dangerous} dangerous cycles (avg_t < {LOG2_3:.4f})")
        print(f"Min avg_t: {min(r['avg_t'] for r in results):.6f}")
        print(f"Max avg_t: {max(r['avg_t'] for r in results):.6f}")
        if dangerous > 0:
            print("Dangerous cycles (first 10 residues):")
            for i, cyc in enumerate(cycles):
                stats = results[i]
                if stats["avg_t"] < LOG2_3:
                    residues = [nodes[idx] for idx in cyc]
                    print(f"  Cycle {i+1}: {residues[:10]}{'...' if len(residues) > 10 else ''} (len={len(residues)}, avg_t={stats['avg_t']:.6f})")
    return results, nodes, cycles, tvals

def trace_cycle(r, m):
    """Trace the Syracuse sequence starting from r modulo 2^m until a cycle is found. 
    Returns the cycle list and the list of t-values for the cycle."""
    path = []
    t_list = []
    visited = {}
    current = r
    while current not in visited:
        visited[current] = len(path)
        path.append(current)
        s, t = syracuse_step(current, m)
        t_list.append(t)
        current = s
    start_index = visited[current]
    cycle_path = path[start_index:]
    cycle_t = t_list[start_index:]
    return cycle_path, cycle_t

def lift_and_analyze_trace(residues, m_from, m_to):
    """Lift residues from modulus m_from to m_to and analyze the resulting cycles using tracing without building graph."""
    lifted_residues = []
    for r in residues:
        for k in range(0, 1 << (m_to - m_from)):
            lifted_r = r + k * (1 << m_from)
            lifted_r %= (1 << m_to)
            if lifted_r % 2 == 1:
                lifted_residues.append(lifted_r)
    
    cycles_found = {}
    for r in lifted_residues:
        cycle_path, cycle_t = trace_cycle(r, m_to)
        cycle_tuple = tuple(sorted(cycle_path))
        if cycle_tuple not in cycles_found:
            avg_t = sum(cycle_t) / len(cycle_t)
            cycles_found[cycle_tuple] = avg_t
    
    return cycles_found

def lift_until_safe(residues, m_from, max_m=30):
    """Lift a cycle from m_from to higher moduli until it becomes safe or reaches max_m."""
    current_m = m_from
    current_residues = residues
    while current_m < max_m:
        next_m = current_m + 1
        cycles_found = lift_and_analyze_trace(current_residues, current_m, next_m)
        avg_ts = list(cycles_found.values())
        all_safe = all(avg_t >= LOG2_3 for avg_t in avg_ts)
        print(f"Lifted from m={current_m} to m={next_m}: found {len(cycles_found)} cycles with avg_t: {avg_ts}")
        print(f"  All safe: {all_safe}")
        if all_safe:
            print(f"Cycle healed at m={next_m}!")
            return
        else:
            # For the next lift, use the residues from the cycles found (but we need to get residues for each cycle)
            # Since cycles_found is a dict keyed by cycle tuples, we can take the first cycle that is not safe?
            # Actually, we need to lift all dangerous cycles, but for simplicity, assume one cycle
            dangerous_cycle = None
            for cycle_tuple, avg_t in cycles_found.items():
                if avg_t < LOG2_3:
                    dangerous_cycle = list(cycle_tuple)
                    break
            if dangerous_cycle is None:
                print("No dangerous cycle found?")
                return
            current_residues = dangerous_cycle
            current_m = next_m
    print(f"Reached max_m={max_m} without healing.")

def run_study(ms=(8,10,12,13,14,16,18,20,21,22,23,24,25,26,27,28,29,30)):
    print("=== COMPREHENSIVE SYRACUSE DYNAMICS STUDY ===")
    print(f"Threshold: log₂(3) = {LOG2_3:.6f}\n")
    summary = []
    for m in ms:
        results, nodes, cycles, tvals = analyze_modulus(m, verbose=True)
        min_avg = min(r['avg_t'] for r in results)
        summary.append((m, 1<<m, len(results),
                        sum(1 for r in results if r['avg_t'] < LOG2_3),
                        min_avg,
                        "SAFE" if min_avg >= LOG2_3 else "MIXED"))
    print("\n=== SUMMARY TABLE ===")
    print("m   Modulus  Cycles  Dangerous  Min avg_t  Status")
    print("-"*60)
    for row in summary:
        print(f"{row[0]:<3} {row[1]:<8} {row[2]:<7} {row[3]:<9} {row[4]:<10.6f} {row[5]}")

    # After analysis, for each dangerous cycle, lift it until safe
    for m in ms:
        results, nodes, cycles, tvals = analyze_modulus(m, verbose=False)
        dangerous_cycles = []
        for i, cyc in enumerate(cycles):
            stats = cycle_stats(cyc, tvals)
            if stats['avg_t'] < LOG2_3:
                residues = [nodes[idx] for idx in cyc]
                dangerous_cycles.append(residues)
        if dangerous_cycles:
            print(f"\nLifting dangerous cycles from m={m}:")
            for residues in dangerous_cycles:
                print(f"  Cycle of length {len(residues)}")
                lift_until_safe(residues, m, max_m=30)

if __name__ == "__main__":
    run_study()