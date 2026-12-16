#!/usr/bin/env python3
# syracuse_ultra_high_moduli.py

import math
import random
import time
import multiprocessing as mp
from typing import List, Tuple, Dict, Optional

LOG2_3 = math.log(3, 2)

def v2(n: int) -> int:
    """Return 2-adic valuation of n (number of trailing zeros in binary)."""
    return (n & -n).bit_length() - 1

def syracuse_step(r: int, m: int) -> Tuple[int, int]:
    """Compute successor of odd residue r modulo 2^m, with its t label."""
    val = 3 * r + 1
    t = v2(val)
    succ = (val >> t) % (1 << m)
    return succ, t

def floyd_cycle_find(start: int, m: int, max_iter: int = 1000000) -> Optional[Tuple[List[int], List[int]]]:
    """
    Find a cycle using Floyd's cycle-finding algorithm.
    Returns (cycle_residues, cycle_t_values) if a cycle is found, None otherwise.
    """
    tortoise = start
    hare = start
    found = False
    
    # Phase 1: Find a repetition point
    for _ in range(max_iter):
        tortoise, t_t = syracuse_step(tortoise, m)
        hare, t_h1 = syracuse_step(hare, m)
        hare, t_h2 = syracuse_step(hare, m)
        if tortoise == hare:
            found = True
            break
    if not found:
        return None
    
    # Phase 2: Find the start of the cycle
    mu = 0
    tortoise = start
    while tortoise != hare:
        tortoise, _ = syracuse_step(tortoise, m)
        hare, _ = syracuse_step(hare, m)
        mu += 1
    
    # Phase 3: Find the cycle length and contents
    lam = 1
    hare, t_val = syracuse_step(tortoise, m)
    cycle_residues = [tortoise]
    cycle_t_values = [t_val]
    
    while hare != tortoise:
        hare, t_val = syracuse_step(hare, m)
        cycle_residues.append(hare)
        cycle_t_values.append(t_val)
        lam += 1
    
    return cycle_residues, cycle_t_values

def analyze_cycle(cycle_residues: List[int], cycle_t_values: List[int]) -> Dict:
    """Analyze a cycle and return its statistics."""
    L = len(cycle_t_values)
    avg_t = sum(cycle_t_values) / L
    return {
        "length": L,
        "avg_t": avg_t,
        "min_t": min(cycle_t_values),
        "max_t": max(cycle_t_values),
        "is_dangerous": avg_t < LOG2_3,
    }

def sample_cycles_parallel(m: int, num_samples: int = 1000, max_iter: int = 100000, num_processes: int = None) -> List[Dict]:
    """
    Sample cycles in parallel using multiple processes.
    """
    if num_processes is None:
        num_processes = mp.cpu_count()
    
    modulus = 1 << m
    tasks = [(random.randrange(1, modulus, 2), m, max_iter) for _ in range(num_samples)]
    
    with mp.Pool(processes=num_processes) as pool:
        results = pool.starmap(floyd_cycle_find, tasks)
    
    cycles_found = {}
    cycle_stats_list = []
    for result in results:
        if result is None:
            continue
        cycle_residues, cycle_t_values = result
        cycle_tuple = tuple(sorted(cycle_residues))
        if cycle_tuple not in cycles_found:
            cycles_found[cycle_tuple] = True
            stats = analyze_cycle(cycle_residues, cycle_t_values)
            cycle_stats_list.append(stats)
            if stats["is_dangerous"]:
                break  # Stop early if dangerous cycle found
    return cycle_stats_list

def analyze_ultra_high_modulus(m: int, num_samples: int = 10000, max_iter: int = 100000, num_processes: int = None) -> Dict:
    """
    Analyze Syracuse dynamics for very high modulus 2^m using parallel sampling.
    """
    start_time = time.time()
    cycle_stats_list = sample_cycles_parallel(m, num_samples, max_iter, num_processes)
    
    safe = sum(1 for stats in cycle_stats_list if not stats["is_dangerous"])
    dangerous = len(cycle_stats_list) - safe
    avg_ts = [stats["avg_t"] for stats in cycle_stats_list]
    min_avg_t = min(avg_ts) if avg_ts else float('inf')
    max_avg_t = max(avg_ts) if avg_ts else 0.0
    elapsed = time.time() - start_time
    
    result = {
        "m": m,
        "modulus": 1 << m,
        "num_cycles_found": len(cycle_stats_list),
        "num_safe": safe,
        "num_dangerous": dangerous,
        "min_avg_t": min_avg_t,
        "max_avg_t": max_avg_t,
        "all_safe": dangerous == 0,
        "analysis_time": elapsed,
    }
    
    print(f"\n=== Analyzing modulus 2^{m} = {1<<m} ===")
    print(f"Found {len(cycle_stats_list)} cycles in {elapsed:.2f}s using {num_processes} processes:")
    print(f"  - {safe} safe cycles (avg_t >= {LOG2_3:.4f})")
    print(f"  - {dangerous} dangerous cycles (avg_t < {LOG2_3:.4f})")
    print(f"Min avg_t: {min_avg_t:.6f}")
    print(f"Max avg_t: {max_avg_t:.6f}")
    
    if dangerous > 0:
        print("Dangerous cycles found:")
        for i, stats in enumerate(cycle_stats_list):
            if stats["is_dangerous"]:
                print(f"  Cycle {i+1}: length={stats['length']}, avg_t={stats['avg_t']:.6f}")
    
    return result

def run_ultra_high_study(ms: List[int], num_samples: int = 10000, max_iter: int = 100000, num_processes: int = None):
    """Run analysis for very high moduli using parallel sampling."""
    print("=== SYRACUSE DYNAMICS STUDY FOR ULTRA HIGH MODULI ===")
    print(f"Threshold: log₂(3) = {LOG2_3:.6f}")
    print(f"Using parallel sampling with {num_samples} samples per modulus")
    print(f"Max iterations per sample: {max_iter}")
    print(f"Number of processes: {num_processes if num_processes else 'auto'}\n")
    
    results = []
    for m in ms:
        result = analyze_ultra_high_modulus(m, num_samples, max_iter, num_processes)
        results.append(result)
    
    print("\n=== SUMMARY TABLE ===")
    print("m   Modulus               CyclesFound  Dangerous  Min avg_t  Status")
    print("-" * 75)
    for res in results:
        status = "SAFE" if res["all_safe"] else "MIXED"
        print(f"{res['m']:<3} {res['modulus']:<20} {res['num_cycles_found']:<11} "
              f"{res['num_dangerous']:<9} {res['min_avg_t']:<10.6f} {status}")

if __name__ == "__main__":
    # Analyze moduli from 1 to 1000
    moduli = list(range(1, 1000))
    run_ultra_high_study(moduli, num_samples=10000, max_iter=100000, num_processes=mp.cpu_count())