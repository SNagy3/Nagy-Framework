#!/usr/bin/env python3
# reanalyze.py
# General reanalysis tool: scans for dangerous cycles across multiple moduli.

import math
import argparse

LOG2_3 = math.log(3, 2)

def v2(n: int) -> int:
    return (n & -n).bit_length() - 1

def syracuse_step(r: int, m: int):
    val = 3 * r + 1
    t = v2(val)
    succ = (val >> t) % (1 << m)
    return succ, t

def build_graph(m: int):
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
        if state[cur] == 1 and cur in stack:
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

def analyze_modulus(m: int):
    nodes, nxt, tvals = build_graph(m)
    cycles = find_cycles(nxt)
    dangerous = []
    for cyc in cycles:
        stats = cycle_stats(cyc, tvals)
        if stats["avg_t"] < LOG2_3:
            residues = [nodes[idx] for idx in cyc]
            dangerous.append((residues, stats))
    return dangerous

def lift_cycle(residues, m_from, m_to):
    lifted_residues = []
    for r in residues:
        for k in range(0, 1 << (m_to - m_from)):
            lift = r + k * (1 << m_from)
            if lift % 2 == 1:
                lifted_residues.append(lift % (1 << m_to))
    seen = {}
    for r in lifted_residues:
        cycle_path, cycle_t = trace_cycle(r, m_to)
        cycle_tuple = tuple(sorted(cycle_path))
        if cycle_tuple not in seen:
            avg_t = sum(cycle_t)/len(cycle_t)
            seen[cycle_tuple] = avg_t
    return seen

def trace_cycle(r, m):
    path, t_list, visited = [], [], {}
    cur = r
    while cur not in visited:
        visited[cur] = len(path)
        path.append(cur)
        s, t = syracuse_step(cur, m)
        t_list.append(t)
        cur = s
    start_idx = visited[cur]
    return path[start_idx:], t_list[start_idx:]

def main():
    parser = argparse.ArgumentParser(description="Reanalyze dangerous cycles across moduli")
    parser.add_argument("--m-list", nargs="+", type=int, help="List of moduli to analyze")
    parser.add_argument("--m-start", type=int, help="Start modulus")
    parser.add_argument("--m-end", type=int, help="End modulus")
    parser.add_argument("--lift-to", type=int, help="Lift dangerous cycles to this modulus")
    args = parser.parse_args()

    if args.m_list:
        moduli = args.m_list
    elif args.m_start and args.m_end:
        moduli = list(range(args.m_start, args.m_end+1))
    else:
        parser.error("Provide either --m-list or both --m-start and --m-end")

    for m in moduli:
        dangerous = analyze_modulus(m)
        if not dangerous:
            print(f"m={m}: no dangerous cycles")
            continue
        print(f"\n=== Dangerous cycles at m={m} ===")
        for residues, stats in dangerous:
            print(f"Cycle length {stats['length']}, avg_t={stats['avg_t']:.6f}, residues[:10]={residues[:10]}")
            if args.lift_to and args.lift_to > m:
                lifts = lift_cycle(residues, m, args.lift_to)
                avg_ts = list(lifts.values())
                print(f"  Lifted to m={args.lift_to}: {len(lifts)} unique cycles, avg_t values={avg_ts}")
                all_safe = all(a >= LOG2_3 for a in avg_ts)
                print(f"  Healing occurred: {all_safe}")

if __name__ == "__main__":
    main()
