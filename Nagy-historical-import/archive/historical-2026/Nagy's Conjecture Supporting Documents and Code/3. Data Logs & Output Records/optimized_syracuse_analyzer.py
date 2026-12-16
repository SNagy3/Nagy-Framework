#!/usr/bin/env python3
"""
Optimized Syracuse Dynamics Analyzer
Combines functionality from multiple scripts with performance improvements
"""

import math
import time
import argparse
import multiprocessing as mp
from typing import List, Tuple, Dict, Optional, Set
from collections import defaultdict

LOG2_3 = math.log(3, 2)

# Optimized valuation function using bit manipulation
def v2(n: int) -> int:
    """Compute 2-adic valuation efficiently using bit tricks."""
    return (n & -n).bit_length() - 1 if n else 0

def syracuse_step(r: int, m: int) -> Tuple[int, int]:
    """Compute successor with optimized bit operations."""
    val = 3 * r + 1
    t = v2(val)
    return (val >> t) & ((1 << m) - 1), t

class OptimizedCycleAnalyzer:
    """Optimized cycle analysis with caching and vectorization."""
    
    def __init__(self, m: int):
        self.m = m
        self.modulus = 1 << m
        self.mask = self.modulus - 1
        
        # Pre-compute lookup tables for small moduli
        if m <= 20:  # Memory threshold
            self._build_lookup_tables()
        else:
            self.next_table = None
            self.t_table = None
    
    def _build_lookup_tables(self):
        """Pre-compute all transitions for small moduli."""
        self.next_table = {}
        self.t_table = {}
        
        for r in range(1, self.modulus, 2):
            next_r, t = syracuse_step(r, self.m)
            self.next_table[r] = next_r
            self.t_table[r] = t
    
    def step(self, r: int) -> Tuple[int, int]:
        """Optimized step function using lookup tables when available."""
        if self.next_table is not None:
            return self.next_table[r], self.t_table[r]
        return syracuse_step(r, self.m)
    
    def find_all_cycles_exhaustive(self) -> List[Tuple[List[int], List[int]]]:
        """Find all cycles exhaustively for small moduli."""
        if self.m > 22:  # Too large for exhaustive search
            raise ValueError(f"Exhaustive search not feasible for m={self.m}")
        
        visited = set()
        cycles = []
        
        for start in range(1, self.modulus, 2):
            if start in visited:
                continue
            
            # Trace path from this starting point
            path = []
            t_values = []
            current = start
            positions = {}
            
            while current not in positions:
                if current in visited:
                    # This path leads to a previously found structure
                    visited.update(path)
                    break
                
                positions[current] = len(path)
                path.append(current)
                
                next_current, t = self.step(current)
                t_values.append(t)
                current = next_current
            
            if current in positions:
                # Found a cycle
                cycle_start = positions[current]
                cycle_residues = path[cycle_start:]
                cycle_t_values = t_values[cycle_start:]
                
                if cycle_residues:  # Non-empty cycle
                    cycles.append((cycle_residues, cycle_t_values))
                
                # Mark all elements in path as visited
                visited.update(path)
        
        return cycles
    
    def floyd_cycle_detection(self, start: int, max_iter: int = 1000000) -> Optional[Tuple[List[int], List[int]]]:
        """Optimized Floyd cycle detection."""
        tortoise = hare = start
        
        # Phase 1: Find meeting point
        for _ in range(max_iter):
            tortoise, _ = self.step(tortoise)
            hare, _ = self.step(hare)
            hare, _ = self.step(hare)
            
            if tortoise == hare:
                break
        else:
            return None  # No cycle found within iteration limit
        
        # Phase 2: Find cycle start
        tortoise = start
        while tortoise != hare:
            tortoise, _ = self.step(tortoise)
            hare, _ = self.step(hare)
        
        # Phase 3: Extract cycle
        cycle_residues = [tortoise]
        cycle_t_values = []
        
        current = tortoise
        while True:
            next_current, t = self.step(current)
            cycle_t_values.append(t)
            current = next_current
            
            if current == tortoise:
                break
            cycle_residues.append(current)
        
        return cycle_residues, cycle_t_values

def analyze_cycle_statistics(cycle_residues: List[int], cycle_t_values: List[int]) -> Dict:
    """Analyze cycle statistics using pure Python."""
    if not cycle_t_values:
        return {"length": 0, "avg_t": 0, "is_dangerous": False}
    
    # Pure Python statistics
    avg_t = sum(cycle_t_values) / len(cycle_t_values)
    min_t = min(cycle_t_values)
    max_t = max(cycle_t_values)
    
    return {
        "length": len(cycle_residues),
        "avg_t": avg_t,
        "min_t": min_t,
        "max_t": max_t,
        "is_dangerous": avg_t < LOG2_3,
        "residues_sample": cycle_residues[:10],  # First 10 for display
        "t_distribution": _compute_t_distribution(cycle_t_values)
    }

def _compute_t_distribution(t_values: List[int]) -> Dict[int, float]:
    """Compute empirical distribution of t-values."""
    counts = defaultdict(int)
    total = len(t_values)
    
    for t in t_values:
        counts[t] += 1
    
    return {t: count / total for t, count in counts.items()}

def parallel_cycle_search(args_tuple: Tuple) -> List[Dict]:
    """Worker function for parallel cycle detection."""
    m, start_seeds, max_iter = args_tuple
    analyzer = OptimizedCycleAnalyzer(m)
    
    found_cycles = {}
    results = []
    
    for seed in start_seeds:
        result = analyzer.floyd_cycle_detection(seed, max_iter)
        if result is None:
            continue
        
        cycle_residues, cycle_t_values = result
        # Use sorted tuple as unique identifier
        cycle_key = tuple(sorted(cycle_residues))
        
        if cycle_key not in found_cycles:
            found_cycles[cycle_key] = True
            stats = analyze_cycle_statistics(cycle_residues, cycle_t_values)
            results.append(stats)
    
    return results

def analyze_modulus_optimized(m: int, strategy: str = "auto", 
                            num_samples: int = 10000, 
                            max_iter: int = 100000,
                            num_processes: int = None) -> Dict:
    """
    Optimized modulus analysis with automatic strategy selection.
    
    Args:
        m: Modulus exponent (analyze 2^m)
        strategy: "exhaustive", "sampling", or "auto"
        num_samples: Number of samples for sampling strategy
        max_iter: Maximum iterations for cycle detection
        num_processes: Number of parallel processes
    """
    start_time = time.time()
    
    # Automatic strategy selection
    if strategy == "auto":
        strategy = "exhaustive" if m <= 22 else "sampling"
    
    analyzer = OptimizedCycleAnalyzer(m)
    
    if strategy == "exhaustive":
        # Exhaustive search for small moduli
        all_cycles = analyzer.find_all_cycles_exhaustive()
        cycle_stats = [
            analyze_cycle_statistics(residues, t_values) 
            for residues, t_values in all_cycles
        ]
    
    elif strategy == "sampling":
        # Parallel sampling for large moduli
        if num_processes is None:
            num_processes = min(mp.cpu_count(), 32)  # Cap at 32 processes
        
        # Generate random starting points
        import random
        random.seed(42)  # Reproducible results
        all_seeds = [random.randrange(1, 1 << m, 2) for _ in range(num_samples)]
        
        # Distribute work among processes
        chunk_size = max(1, len(all_seeds) // num_processes)
        chunks = [all_seeds[i:i + chunk_size] for i in range(0, len(all_seeds), chunk_size)]
        
        args_list = [(m, chunk, max_iter) for chunk in chunks if chunk]
        
        with mp.Pool(processes=num_processes) as pool:
            results = pool.map(parallel_cycle_search, args_list)
        
        # Flatten results and remove duplicates
        seen_cycles = set()
        cycle_stats = []
        for result_list in results:
            for stats in result_list:
                cycle_key = tuple(sorted(stats["residues_sample"]))
                if cycle_key not in seen_cycles:
                    seen_cycles.add(cycle_key)
                    cycle_stats.append(stats)
    
    else:
        raise ValueError(f"Unknown strategy: {strategy}")
    
    # Compute summary statistics
    dangerous_cycles = [s for s in cycle_stats if s["is_dangerous"]]
    safe_cycles = [s for s in cycle_stats if not s["is_dangerous"]]
    
    avg_ts = [s["avg_t"] for s in cycle_stats] if cycle_stats else [2.0]
    
    elapsed = time.time() - start_time
    
    result = {
        "m": m,
        "modulus": 1 << m,
        "strategy": strategy,
        "total_cycles": len(cycle_stats),
        "dangerous_cycles": len(dangerous_cycles),
        "safe_cycles": len(safe_cycles),
        "min_avg_t": min(avg_ts),
        "max_avg_t": max(avg_ts),
        "all_safe": len(dangerous_cycles) == 0,
        "analysis_time": elapsed,
        "dangerous_details": dangerous_cycles[:5],  # First 5 for details
    }
    
    # Display results
    print(f"\n=== Analyzing modulus 2^{m} = {1<<m} ===")
    print(f"Strategy: {strategy}, Time: {elapsed:.2f}s")
    print(f"Found {len(cycle_stats)} cycles:")
    print(f"  - {len(safe_cycles)} safe cycles (avg_t >= {LOG2_3:.4f})")
    print(f"  - {len(dangerous_cycles)} dangerous cycles (avg_t < {LOG2_3:.4f})")
    print(f"Min avg_t: {min(avg_ts):.6f}")
    print(f"Max avg_t: {max(avg_ts):.6f}")
    
    if dangerous_cycles:
        print("Dangerous cycle details:")
        for i, cycle in enumerate(dangerous_cycles[:3]):  # Show first 3
            print(f"  Length {cycle['length']}, avg_t={cycle['avg_t']:.6f}, "
                  f"residues[:5]={cycle['residues_sample'][:5]}")
    
    return result

def batch_analysis(m_list: List[int], **kwargs) -> List[Dict]:
    """Run batch analysis with progress reporting."""
    results = []
    total = len(m_list)
    
    print(f"=== OPTIMIZED SYRACUSE DYNAMICS ANALYSIS ===")
    print(f"Analyzing {total} moduli: {m_list}")
    print(f"Threshold: log₂(3) = {LOG2_3:.6f}\n")
    
    for i, m in enumerate(m_list, 1):
        print(f"Progress: {i}/{total}")
        result = analyze_modulus_optimized(m, **kwargs)
        results.append(result)
        
        # Early termination if dangerous cycles found at high m
        if result["dangerous_cycles"] > 0 and m > 25:
            print(f"WARNING: Dangerous cycles found at m={m}!")
    
    # Summary table
    print("\n=== SUMMARY TABLE ===")
    print("m   Modulus               Strategy    Cycles  Dangerous  Min avg_t  Time(s)  Status")
    print("-" * 85)
    
    for res in results:
        status = "SAFE" if res["all_safe"] else "MIXED"
        print(f"{res['m']:<3} {res['modulus']:<20} {res['strategy']:<10} "
              f"{res['total_cycles']:<6} {res['dangerous_cycles']:<9} "
              f"{res['min_avg_t']:<10.6f} {res['analysis_time']:<7.2f} {status}")
    
    return results

def main():
    parser = argparse.ArgumentParser(description="Optimized Syracuse Dynamics Analyzer")
    parser.add_argument("--m-list", nargs="+", type=int, 
                       help="List of moduli to analyze", default=[10, 11, 12, 20, 21, 22])
    parser.add_argument("--m-range", nargs=2, type=int, metavar=("START", "END"),
                       help="Range of moduli to analyze")
    parser.add_argument("--strategy", choices=["auto", "exhaustive", "sampling"], 
                       default="auto", help="Analysis strategy")
    parser.add_argument("--samples", type=int, default=10000,
                       help="Number of samples for sampling strategy")
    parser.add_argument("--max-iter", type=int, default=100000,
                       help="Maximum iterations for cycle detection")
    parser.add_argument("--processes", type=int, default=None,
                       help="Number of parallel processes")
    
    args = parser.parse_args()
    
    if args.m_range:
        m_list = list(range(args.m_range[0], args.m_range[1] + 1))
    else:
        m_list = args.m_list
    
    batch_analysis(
        m_list,
        strategy=args.strategy,
        num_samples=args.samples,
        max_iter=args.max_iter,
        num_processes=args.processes
    )

if __name__ == "__main__":
    main()
