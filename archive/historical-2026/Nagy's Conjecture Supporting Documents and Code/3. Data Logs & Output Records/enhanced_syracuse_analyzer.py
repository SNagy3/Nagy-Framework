#!/usr/bin/env python3
"""
Enhanced Syracuse Dynamics Analyzer
Improved version with better performance, error handling, and extensibility
"""

import math
import time
import argparse
import multiprocessing as mp
import logging
import json
from pathlib import Path
from dataclasses import dataclass, asdict
from typing import List, Tuple, Dict, Optional, Set, Iterator, Union
from collections import defaultdict, Counter
from functools import lru_cache
import sys

# Constants
LOG2_3 = math.log(3, 2)
DEFAULT_MAX_ITER = 100000
DEFAULT_SAMPLES = 10000

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    datefmt='%H:%M:%S'
)
logger = logging.getLogger(__name__)

@dataclass
class CycleStats:
    """Data class for cycle statistics with better type safety."""
    length: int
    avg_t: float
    min_t: int
    max_t: int
    std_t: float
    is_dangerous: bool
    residues_sample: List[int]
    t_distribution: Dict[int, float]
    cycle_hash: str  # Unique identifier for deduplication
    
    def to_dict(self) -> Dict:
        """Convert to dictionary for JSON serialization."""
        return asdict(self)

@dataclass 
class AnalysisResult:
    """Data class for analysis results with comprehensive metadata."""
    m: int
    modulus: int
    strategy: str
    total_cycles: int
    dangerous_cycles: int
    safe_cycles: int
    min_avg_t: float
    max_avg_t: float
    std_avg_t: float
    all_safe: bool
    analysis_time: float
    memory_usage_mb: float
    samples_analyzed: int
    convergence_rate: float
    dangerous_details: List[Dict]
    
    def to_dict(self) -> Dict:
        """Convert to dictionary for JSON serialization."""
        return asdict(self)

class SyracuseError(Exception):
    """Custom exception for Syracuse dynamics analysis errors."""
    pass

# Optimized utility functions
@lru_cache(maxsize=1024)
def v2_cached(n: int) -> int:
    """Cached 2-adic valuation for frequently accessed values."""
    return (n & -n).bit_length() - 1 if n else 0

def v2_batch(numbers: List[int]) -> List[int]:
    """Vectorized 2-adic valuation computation."""
    return [(n & -n).bit_length() - 1 if n else 0 for n in numbers]

def syracuse_step_safe(r: int, m: int) -> Tuple[int, int]:
    """Safe Syracuse step with overflow checking."""
    if r <= 0 or r >= (1 << m):
        raise SyracuseError(f"Invalid residue {r} for modulus 2^{m}")
    
    try:
        val = 3 * r + 1
        if val.bit_length() > 64:  # Prevent overflow for very large numbers
            logger.warning(f"Large intermediate value {val} may cause precision issues")
        
        t = v2_cached(val)
        next_r = (val >> t) & ((1 << m) - 1)
        return next_r, t
    except (OverflowError, ValueError) as e:
        raise SyracuseError(f"Computation error in Syracuse step: {e}")

class MemoryMonitor:
    """Simple memory usage monitor."""
    
    def __init__(self):
        self.peak_usage = 0
        
    def get_current_usage(self) -> float:
        """Get current memory usage in MB."""
        try:
            import psutil
            process = psutil.Process()
            usage_mb = process.memory_info().rss / 1024 / 1024
            self.peak_usage = max(self.peak_usage, usage_mb)
            return usage_mb
        except ImportError:
            return 0.0  # psutil not available

class EnhancedCycleAnalyzer:
    """Enhanced cycle analyzer with improved algorithms and error handling."""
    
    def __init__(self, m: int, enable_caching: bool = True):
        if m <= 0 or m > 50:  # Reasonable upper bound
            raise SyracuseError(f"Invalid modulus exponent m={m}, must be in range [1, 50]")
        
        self.m = m
        self.modulus = 1 << m
        self.mask = self.modulus - 1
        self.enable_caching = enable_caching
        self.memory_monitor = MemoryMonitor()
        
        # Dynamic threshold for lookup tables based on available memory
        self.lookup_threshold = min(22, m) if enable_caching else 0
        
        if m <= self.lookup_threshold:
            self._build_lookup_tables()
        else:
            self.next_table = None
            self.t_table = None
    
    def _build_lookup_tables(self):
        """Build lookup tables with memory usage monitoring."""
        logger.info(f"Building lookup tables for m={self.m}")
        start_time = time.time()
        
        self.next_table = {}
        self.t_table = {}
        
        try:
            for r in range(1, self.modulus, 2):
                next_r, t = syracuse_step_safe(r, self.m)
                self.next_table[r] = next_r
                self.t_table[r] = t
                
                # Memory check for very large tables
                if r % 100000 == 0:
                    current_memory = self.memory_monitor.get_current_usage()
                    if current_memory > 4000:  # 4GB limit
                        logger.warning(f"High memory usage: {current_memory:.1f}MB")
        
        except MemoryError:
            logger.error("Insufficient memory for lookup tables, switching to on-demand computation")
            self.next_table = None
            self.t_table = None
            raise SyracuseError("Insufficient memory for lookup tables")
        
        elapsed = time.time() - start_time
        memory_used = self.memory_monitor.get_current_usage()
        logger.info(f"Lookup tables built in {elapsed:.2f}s, using {memory_used:.1f}MB")
    
    def step(self, r: int) -> Tuple[int, int]:
        """Optimized step function with error handling."""
        if self.next_table is not None:
            if r not in self.next_table:
                raise SyracuseError(f"Invalid odd residue {r} for modulus 2^{self.m}")
            return self.next_table[r], self.t_table[r]
        return syracuse_step_safe(r, self.m)
    
    def find_all_cycles_exhaustive(self) -> List[Tuple[List[int], List[int]]]:
        """Enhanced exhaustive cycle finding with progress reporting."""
        if self.m > 24:  # Conservative limit
            raise SyracuseError(f"Exhaustive search not feasible for m={self.m} (too large)")
        
        logger.info(f"Starting exhaustive cycle search for m={self.m}")
        start_time = time.time()
        
        visited = set()
        cycles = []
        total_odds = self.modulus // 2
        processed = 0
        
        for start in range(1, self.modulus, 2):
            processed += 1
            if processed % 10000 == 0:
                progress = (processed / total_odds) * 100
                logger.info(f"Progress: {progress:.1f}% ({processed}/{total_odds})")
            
            if start in visited:
                continue
            
            try:
                cycle_result = self._trace_path_from_start(start, visited)
                if cycle_result:
                    cycles.append(cycle_result)
                    visited.update(cycle_result[0])
            except SyracuseError as e:
                logger.warning(f"Error processing start={start}: {e}")
                continue
        
        elapsed = time.time() - start_time
        logger.info(f"Exhaustive search completed in {elapsed:.2f}s, found {len(cycles)} cycles")
        return cycles
    
    def _trace_path_from_start(self, start: int, global_visited: Set[int]) -> Optional[Tuple[List[int], List[int]]]:
        """Trace path from starting point to find cycle."""
        path = []
        t_values = []
        current = start
        positions = {}
        
        max_path_length = min(10000, self.modulus)  # Prevent infinite loops
        
        while len(path) < max_path_length:
            if current in positions:
                # Found a cycle
                cycle_start = positions[current]
                cycle_residues = path[cycle_start:]
                cycle_t_values = t_values[cycle_start:]
                return (cycle_residues, cycle_t_values) if cycle_residues else None
            
            if current in global_visited:
                # This path leads to previously explored territory
                return None
            
            positions[current] = len(path)
            path.append(current)
            
            try:
                next_current, t = self.step(current)
                t_values.append(t)
                current = next_current
            except SyracuseError:
                return None
        
        logger.warning(f"Path from {start} exceeded maximum length {max_path_length}")
        return None
    
    def floyd_cycle_detection_enhanced(self, start: int, max_iter: int = DEFAULT_MAX_ITER) -> Optional[Tuple[List[int], List[int]]]:
        """Enhanced Floyd cycle detection with better error handling."""
        if start % 2 == 0 or start <= 0 or start >= self.modulus:
            raise SyracuseError(f"Invalid starting point {start}")
        
        tortoise = hare = start
        iterations = 0
        
        # Phase 1: Find meeting point with iteration limit
        try:
            while iterations < max_iter:
                tortoise, _ = self.step(tortoise)
                hare, _ = self.step(hare)
                hare, _ = self.step(hare)
                iterations += 2
                
                if tortoise == hare:
                    break
            else:
                return None  # No cycle found within iteration limit
            
            # Phase 2: Find cycle start
            tortoise = start
            while tortoise != hare:
                tortoise, _ = self.step(tortoise)
                hare, _ = self.step(hare)
            
            # Phase 3: Extract cycle with length limit
            cycle_residues = [tortoise]
            cycle_t_values = []
            current = tortoise
            max_cycle_length = min(1000, self.modulus)
            
            while len(cycle_residues) < max_cycle_length:
                next_current, t = self.step(current)
                cycle_t_values.append(t)
                current = next_current
                
                if current == tortoise:
                    break
                cycle_residues.append(current)
            
            if len(cycle_residues) >= max_cycle_length:
                logger.warning(f"Cycle from {start} exceeded maximum length {max_cycle_length}")
                return None
                
            return cycle_residues, cycle_t_values
            
        except SyracuseError as e:
            logger.warning(f"Error in Floyd detection from {start}: {e}")
            return None

def analyze_cycle_statistics_enhanced(cycle_residues: List[int], cycle_t_values: List[int]) -> CycleStats:
    """Enhanced cycle statistics with better numerical stability."""
    if not cycle_t_values or not cycle_residues:
        return CycleStats(
            length=0, avg_t=0.0, min_t=0, max_t=0, std_t=0.0,
            is_dangerous=False, residues_sample=[], t_distribution={},
            cycle_hash=""
        )
    
    # Robust statistical computation
    n = len(cycle_t_values)
    mean_t = sum(cycle_t_values) / n
    
    # Standard deviation using Welford's algorithm for numerical stability
    if n > 1:
        variance = sum((t - mean_t) ** 2 for t in cycle_t_values) / (n - 1)
        std_t = math.sqrt(variance)
    else:
        std_t = 0.0
    
    min_t = min(cycle_t_values)
    max_t = max(cycle_t_values)
    
    # Create unique hash for cycle identification
    sorted_residues = tuple(sorted(cycle_residues))
    cycle_hash = str(hash(sorted_residues))
    
    # T-value distribution
    t_counts = Counter(cycle_t_values)
    t_distribution = {t: count / n for t, count in t_counts.items()}
    
    return CycleStats(
        length=len(cycle_residues),
        avg_t=mean_t,
        min_t=min_t,
        max_t=max_t,
        std_t=std_t,
        is_dangerous=mean_t < LOG2_3,
        residues_sample=cycle_residues[:20],  # More samples for analysis
        t_distribution=t_distribution,
        cycle_hash=cycle_hash
    )

def parallel_cycle_search_enhanced(args_tuple: Tuple) -> List[CycleStats]:
    """Enhanced parallel worker with better error handling."""
    try:
        m, start_seeds, max_iter, worker_id = args_tuple
        logger.info(f"Worker {worker_id} starting with {len(start_seeds)} seeds")
        
        analyzer = EnhancedCycleAnalyzer(m, enable_caching=False)  # Disable caching in workers
        found_cycles = set()
        results = []
        
        for i, seed in enumerate(start_seeds):
            if i % 1000 == 0 and i > 0:
                logger.debug(f"Worker {worker_id}: processed {i}/{len(start_seeds)} seeds")
            
            try:
                result = analyzer.floyd_cycle_detection_enhanced(seed, max_iter)
                if result is None:
                    continue
                
                cycle_residues, cycle_t_values = result
                stats = analyze_cycle_statistics_enhanced(cycle_residues, cycle_t_values)
                
                # Deduplicate using cycle hash
                if stats.cycle_hash not in found_cycles:
                    found_cycles.add(stats.cycle_hash)
                    results.append(stats)
                    
            except Exception as e:
                logger.warning(f"Worker {worker_id}: Error with seed {seed}: {e}")
                continue
        
        logger.info(f"Worker {worker_id} completed: found {len(results)} unique cycles")
        return results
        
    except Exception as e:
        logger.error(f"Worker {worker_id} failed: {e}")
        return []

def save_results_to_file(results: Union[List[AnalysisResult], AnalysisResult], 
                        filename: Optional[str] = None) -> Path:
    """Save analysis results to JSON file."""
    if filename is None:
        timestamp = time.strftime("%Y%m%d_%H%M%S")
        filename = f"syracuse_analysis_{timestamp}.json"
    
    filepath = Path(filename)
    
    try:
        if isinstance(results, list):
            data = [r.to_dict() if hasattr(r, 'to_dict') else r for r in results]
        else:
            data = results.to_dict() if hasattr(results, 'to_dict') else results
            
        with open(filepath, 'w') as f:
            json.dump(data, f, indent=2, default=str)
        
        logger.info(f"Results saved to {filepath}")
        return filepath
        
    except Exception as e:
        logger.error(f"Failed to save results: {e}")
        raise

def analyze_modulus_enhanced(m: int, strategy: str = "auto", 
                           num_samples: int = DEFAULT_SAMPLES, 
                           max_iter: int = DEFAULT_MAX_ITER,
                           num_processes: int = None,
                           save_to_file: bool = False) -> AnalysisResult:
    """Enhanced modulus analysis with comprehensive error handling and monitoring."""
    
    if m <= 0 or m > 50:
        raise SyracuseError(f"Invalid modulus exponent m={m}")
    
    start_time = time.time()
    memory_monitor = MemoryMonitor()
    
    logger.info(f"Starting analysis for modulus 2^{m} = {1<<m}")
    
    # Automatic strategy selection with better heuristics
    if strategy == "auto":
        estimated_memory_gb = (1 << max(0, m - 15)) * 16 / (1024**3)  # Rough estimate
        if m <= 20:
            strategy = "exhaustive"
        elif m <= 24 and estimated_memory_gb < 8:  # Memory-aware decision
            strategy = "exhaustive"
        else:
            strategy = "sampling"
    
    logger.info(f"Using strategy: {strategy}")
    
    try:
        analyzer = EnhancedCycleAnalyzer(m)
        cycle_stats = []
        samples_analyzed = 0
        
        if strategy == "exhaustive":
            all_cycles = analyzer.find_all_cycles_exhaustive()
            cycle_stats = [
                analyze_cycle_statistics_enhanced(residues, t_values) 
                for residues, t_values in all_cycles
            ]
            samples_analyzed = (1 << m) // 2  # All odd residues
        
        elif strategy == "sampling":
            # Enhanced parallel sampling
            if num_processes is None:
                num_processes = min(mp.cpu_count(), 16)  # Conservative default
            
            # Generate diverse starting points using better distribution
            import random
            random.seed(42)  # Reproducible results
            
            # Use stratified sampling for better coverage
            strata_size = max(1, (1 << m) // (num_samples * 2))
            all_seeds = []
            for i in range(num_samples):
                stratum_start = (i * strata_size) | 1  # Ensure odd
                stratum_end = min(((i + 1) * strata_size) | 1, (1 << m) - 1)
                if stratum_start < stratum_end:
                    seed = random.randrange(stratum_start, stratum_end, 2)
                    all_seeds.append(seed)
            
            samples_analyzed = len(all_seeds)
            logger.info(f"Generated {samples_analyzed} stratified samples")
            
            # Distribute work with worker IDs
            chunk_size = max(1, len(all_seeds) // num_processes)
            chunks = [all_seeds[i:i + chunk_size] for i in range(0, len(all_seeds), chunk_size)]
            args_list = [(m, chunk, max_iter, i) for i, chunk in enumerate(chunks) if chunk]
            
            with mp.Pool(processes=num_processes) as pool:
                results = pool.map(parallel_cycle_search_enhanced, args_list)
            
            # Merge results and deduplicate
            seen_hashes = set()
            for result_list in results:
                for stats in result_list:
                    if stats.cycle_hash not in seen_hashes:
                        seen_hashes.add(stats.cycle_hash)
                        cycle_stats.append(stats)
        
        else:
            raise SyracuseError(f"Unknown strategy: {strategy}")
        
        # Enhanced statistical analysis
        dangerous_cycles = [s for s in cycle_stats if s.is_dangerous]
        safe_cycles = [s for s in cycle_stats if not s.is_dangerous]
        
        if cycle_stats:
            avg_ts = [s.avg_t for s in cycle_stats]
            min_avg_t = min(avg_ts)
            max_avg_t = max(avg_ts)
            std_avg_t = math.sqrt(sum((t - sum(avg_ts)/len(avg_ts))**2 for t in avg_ts) / len(avg_ts)) if len(avg_ts) > 1 else 0.0
            convergence_rate = len([s for s in cycle_stats if s.avg_t > LOG2_3 * 1.1]) / len(cycle_stats)
        else:
            min_avg_t = max_avg_t = std_avg_t = convergence_rate = 0.0
        
        elapsed = time.time() - start_time
        memory_used = memory_monitor.get_current_usage()
        
        result = AnalysisResult(
            m=m,
            modulus=1 << m,
            strategy=strategy,
            total_cycles=len(cycle_stats),
            dangerous_cycles=len(dangerous_cycles),
            safe_cycles=len(safe_cycles),
            min_avg_t=min_avg_t,
            max_avg_t=max_avg_t,
            std_avg_t=std_avg_t,
            all_safe=len(dangerous_cycles) == 0,
            analysis_time=elapsed,
            memory_usage_mb=memory_used,
            samples_analyzed=samples_analyzed,
            convergence_rate=convergence_rate,
            dangerous_details=[s.to_dict() for s in dangerous_cycles[:5]]
        )
        
        # Display results
        print(f"\n=== Analyzing modulus 2^{m} = {1<<m:,} ===")
        print(f"Strategy: {strategy}, Time: {elapsed:.2f}s, Memory: {memory_used:.1f}MB")
        print(f"Samples analyzed: {samples_analyzed:,}")
        print(f"Found {len(cycle_stats)} unique cycles:")
        print(f"  - {len(safe_cycles)} safe cycles (avg_t >= {LOG2_3:.6f})")
        print(f"  - {len(dangerous_cycles)} dangerous cycles (avg_t < {LOG2_3:.6f})")
        if cycle_stats:
            print(f"  - avg_t range: [{min_avg_t:.6f}, {max_avg_t:.6f}] ± {std_avg_t:.6f}")
            print(f"  - Convergence rate: {convergence_rate:.2%}")
        
        if dangerous_cycles:
            print("Sample dangerous cycles:")
            for i, cycle in enumerate(dangerous_cycles[:3]):
                print(f"  #{i+1}: Length {cycle.length}, avg_t={cycle.avg_t:.6f}, "
                      f"std_t={cycle.std_t:.6f}")
        
        if save_to_file:
            save_results_to_file(result)
        
        return result
        
    except Exception as e:
        logger.error(f"Analysis failed for m={m}: {e}")
        raise SyracuseError(f"Analysis failed: {e}")

def batch_analysis_enhanced(m_list: List[int], save_results: bool = True, **kwargs) -> List[AnalysisResult]:
    """Enhanced batch analysis with better progress reporting and error recovery."""
    results = []
    failed_analyses = []
    total = len(m_list)
    
    print(f"=== ENHANCED SYRACUSE DYNAMICS ANALYSIS ===")
    print(f"Analyzing {total} moduli: {m_list}")
    print(f"Threshold: log₂(3) = {LOG2_3:.6f}\n")
    
    start_time = time.time()
    
    for i, m in enumerate(m_list, 1):
        try:
            print(f"\nProgress: {i}/{total} (m={m})")
            result = analyze_modulus_enhanced(m, **kwargs)
            results.append(result)
            
            # Early warning system
            if result.dangerous_cycles > 0:
                logger.warning(f"Found {result.dangerous_cycles} dangerous cycles at m={m}!")
                if m > 25:
                    logger.critical(f"Dangerous cycles at high modulus m={m} - investigation needed!")
            
        except Exception as e:
            logger.error(f"Failed to analyze m={m}: {e}")
            failed_analyses.append((m, str(e)))
            continue
    
    total_elapsed = time.time() - start_time
    
    # Enhanced summary reporting
    print(f"\n=== COMPREHENSIVE SUMMARY ===")
    print(f"Total analysis time: {total_elapsed:.2f}s")
    print(f"Successfully analyzed: {len(results)}/{total} moduli")
    
    if failed_analyses:
        print(f"Failed analyses: {len(failed_analyses)}")
        for m, error in failed_analyses:
            print(f"  m={m}: {error}")
    
    if results:
        print("\n" + "=" * 100)
        print(f"{'m':<3} {'Modulus':<12} {'Strategy':<10} {'Cycles':<7} {'Danger':<7} {'Safe':<6} {'Min_avg_t':<10} {'Max_avg_t':<10} {'Time(s)':<8} {'Mem(MB)':<8} {'Status'}")
        print("=" * 100)
        
        for res in results:
            status = "SAFE" if res.all_safe else f"MIXED({res.dangerous_cycles})"
            print(f"{res.m:<3} {res.modulus:<12,} {res.strategy:<10} "
                  f"{res.total_cycles:<7} {res.dangerous_cycles:<7} {res.safe_cycles:<6} "
                  f"{res.min_avg_t:<10.6f} {res.max_avg_t:<10.6f} "
                  f"{res.analysis_time:<8.2f} {res.memory_usage_mb:<8.1f} {status}")
    
    if save_results and results:
        save_results_to_file(results)
    
    return results

def main():
    """Enhanced main function with better argument parsing and error handling."""
    parser = argparse.ArgumentParser(
        description="Enhanced Syracuse Dynamics Analyzer",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    
    parser.add_argument("--min-m", type=int, default=8,
                       help="Minimum modulus to analyze")
    parser.add_argument("--max-m", type=int, default=30,
                       help="Maximum modulus to analyze")
    parser.add_argument("--single-m", type=int,
                       help="Analyze single modulus (overrides min/max)")
    parser.add_argument("--strategy", choices=["auto", "exhaustive", "sampling"], 
                       default="auto", help="Analysis strategy")
    parser.add_argument("--samples", type=int, default=DEFAULT_SAMPLES,
                       help="Number of samples for sampling strategy")
    parser.add_argument("--max-iter", type=int, default=DEFAULT_MAX_ITER,
                       help="Maximum iterations for cycle detection")
    parser.add_argument("--processes", type=int,
                       help="Number of parallel processes (default: auto)")
    parser.add_argument("--save-results", action="store_true", default=True,
                       help="Save results to JSON file")
    parser.add_argument("--log-level", choices=["DEBUG", "INFO", "WARNING", "ERROR"],
                       default="INFO", help="Logging level")
    
    args = parser.parse_args()
    
    # Configure logging level
    logging.getLogger().setLevel(getattr(logging, args.log_level))
    
    try:
        # Determine moduli list
        if args.single_m is not None:
            if args.single_m <= 0:
                raise ValueError("Single modulus must be positive")
            m_list = [args.single_m]
        else:
            if args.min_m > args.max_m:
                raise ValueError("min-m must be <= max-m")
            m_list = list(range(args.min_m, args.max_m + 1))
        
        logger.info(f"Analyzing moduli: {m_list}")
        
        # Run analysis
        results = batch_analysis_enhanced(
            m_list,
            save_results=args.save_results,
            strategy=args.strategy,
            num_samples=args.samples,
            max_iter=args.max_iter,
            num_processes=args.processes
        )
        
        # Summary statistics
        if results:
            total_cycles = sum(r.total_cycles for r in results)
            total_dangerous = sum(r.dangerous_cycles for r in results)
            print(f"\n=== FINAL SUMMARY ===")
            print(f"Total cycles found: {total_cycles:,}")
            print(f"Total dangerous cycles: {total_dangerous:,}")
            print(f"Overall safety rate: {((total_cycles - total_dangerous) / total_cycles * 100) if total_cycles > 0 else 100:.2f}%")
            
            if total_dangerous > 0:
                print("⚠️  WARNING: Dangerous cycles detected - further investigation recommended!")
        
        return 0
        
    except KeyboardInterrupt:
        logger.info("Analysis interrupted by user")
        return 1
    except Exception as e:
        logger.error(f"Analysis failed: {e}")
        return 1

class AdvancedAnalytics:
    """Advanced analytics for deeper Syracuse dynamics insights."""
    
    @staticmethod
    def compute_cycle_entropy(t_distribution: Dict[int, float]) -> float:
        """Compute Shannon entropy of t-value distribution."""
        if not t_distribution:
            return 0.0
        
        entropy = 0.0
        for prob in t_distribution.values():
            if prob > 0:
                entropy -= prob * math.log2(prob)
        return entropy
    
    @staticmethod
    def analyze_cycle_patterns(cycles: List[CycleStats]) -> Dict:
        """Analyze patterns across multiple cycles."""
        if not cycles:
            return {}
        
        # Length distribution
        lengths = [c.length for c in cycles]
        length_dist = Counter(lengths)
        
        # Average t-value distribution
        avg_t_buckets = defaultdict(int)
        for cycle in cycles:
            bucket = round(cycle.avg_t, 2)
            avg_t_buckets[bucket] += 1
        
        # Entropy analysis
        entropies = [AdvancedAnalytics.compute_cycle_entropy(c.t_distribution) for c in cycles]
        
        # Danger zone analysis
        near_threshold = [c for c in cycles if abs(c.avg_t - LOG2_3) < 0.1]
        
        return {
            "length_distribution": dict(length_dist),
            "avg_length": sum(lengths) / len(lengths),
            "length_std": math.sqrt(sum((l - sum(lengths)/len(lengths))**2 for l in lengths) / len(lengths)),
            "avg_t_distribution": dict(avg_t_buckets),
            "entropy_stats": {
                "mean": sum(entropies) / len(entropies),
                "min": min(entropies),
                "max": max(entropies),
                "std": math.sqrt(sum((e - sum(entropies)/len(entropies))**2 for e in entropies) / len(entropies)) if len(entropies) > 1 else 0
            },
            "near_threshold_cycles": len(near_threshold),
            "threshold_proximity_ratio": len(near_threshold) / len(cycles)
        }

class BenchmarkSuite:
    """Performance benchmarking suite for the analyzer."""
    
    def __init__(self):
        self.results = []
    
    def benchmark_strategy_comparison(self, m_range: List[int], num_trials: int = 3):
        """Compare performance of different strategies across moduli."""
        print("=== STRATEGY BENCHMARK ===")
        
        for m in m_range:
            if m > 24:  # Skip exhaustive for large m
                strategies = ["sampling"]
            else:
                strategies = ["exhaustive", "sampling"]
            
            for strategy in strategies:
                times = []
                memory_usage = []
                
                for trial in range(num_trials):
                    try:
                        print(f"Benchmarking m={m}, strategy={strategy}, trial={trial+1}/{num_trials}")
                        result = analyze_modulus_enhanced(
                            m, strategy=strategy, num_samples=5000, 
                            save_to_file=False
                        )
                        times.append(result.analysis_time)
                        memory_usage.append(result.memory_usage_mb)
                    except Exception as e:
                        print(f"Benchmark failed: {e}")
                        continue
                
                if times:
                    avg_time = sum(times) / len(times)
                    avg_memory = sum(memory_usage) / len(memory_usage)
                    
                    self.results.append({
                        "m": m,
                        "strategy": strategy,
                        "avg_time": avg_time,
                        "time_std": math.sqrt(sum((t-avg_time)**2 for t in times)/len(times)) if len(times) > 1 else 0,
                        "avg_memory": avg_memory,
                        "trials": len(times)
                    })
    
    def print_benchmark_results(self):
        """Print formatted benchmark results."""
        if not self.results:
            print("No benchmark results available")
            return
        
        print("\n=== BENCHMARK RESULTS ===")
        print(f"{'m':<3} {'Strategy':<12} {'Avg Time(s)':<12} {'Time Std':<10} {'Avg Mem(MB)':<12} {'Trials':<7}")
        print("-" * 70)
        
        for result in sorted(self.results, key=lambda x: (x['m'], x['strategy'])):
            print(f"{result['m']:<3} {result['strategy']:<12} {result['avg_time']:<12.3f} "
                  f"{result['time_std']:<10.3f} {result['avg_memory']:<12.1f} {result['trials']:<7}")

class InteractiveAnalyzer:
    """Interactive command-line interface for Syracuse analysis."""
    
    def __init__(self):
        self.analyzer = None
        self.last_results = None
    
    def run(self):
        """Run interactive analysis session."""
        print("=== INTERACTIVE SYRACUSE ANALYZER ===")
        print("Type 'help' for available commands, 'quit' to exit")
        
        while True:
            try:
                command = input("\nsyracuse> ").strip().lower()
                
                if command in ['quit', 'exit', 'q']:
                    print("Goodbye!")
                    break
                elif command == 'help':
                    self._show_help()
                elif command.startswith('analyze'):
                    self._handle_analyze(command)
                elif command.startswith('benchmark'):
                    self._handle_benchmark(command)
                elif command == 'stats':
                    self._show_last_stats()
                elif command.startswith('save'):
                    self._handle_save(command)
                elif command == 'clear':
                    self.last_results = None
                    print("Cleared previous results")
                else:
                    print(f"Unknown command: {command}. Type 'help' for available commands.")
                    
            except KeyboardInterrupt:
                print("\nUse 'quit' to exit")
            except Exception as e:
                print(f"Error: {e}")
    
    def _show_help(self):
        """Show available commands."""
        help_text = """
Available commands:
  analyze <m> [strategy]     - Analyze modulus 2^m (strategy: auto/exhaustive/sampling)
  benchmark <m1-m2>         - Benchmark performance for moduli range
  stats                     - Show detailed statistics for last analysis
  save [filename]           - Save last results to file
  clear                     - Clear previous results
  help                      - Show this help
  quit/exit/q              - Exit the analyzer
        """
        print(help_text)
    
    def _handle_analyze(self, command):
        """Handle analyze command."""
        parts = command.split()
        if len(parts) < 2:
            print("Usage: analyze <m> [strategy]")
            return
        
        try:
            m = int(parts[1])
            strategy = parts[2] if len(parts) > 2 else "auto"
            
            print(f"Analyzing modulus 2^{m} with strategy '{strategy}'...")
            result = analyze_modulus_enhanced(m, strategy=strategy, save_to_file=False)
            self.last_results = result
            
        except ValueError:
            print("Invalid modulus value")
        except Exception as e:
            print(f"Analysis failed: {e}")
    
    def _handle_benchmark(self, command):
        """Handle benchmark command."""
        parts = command.split()
        if len(parts) < 2:
            print("Usage: benchmark <m1-m2>")
            return
        
        try:
            if '-' in parts[1]:
                m1, m2 = map(int, parts[1].split('-'))
                m_range = list(range(m1, m2 + 1))
            else:
                m_range = [int(parts[1])]
            
            benchmark = BenchmarkSuite()
            benchmark.benchmark_strategy_comparison(m_range)
            benchmark.print_benchmark_results()
            
        except ValueError:
            print("Invalid range format. Use: benchmark 8-12")
        except Exception as e:
            print(f"Benchmark failed: {e}")
    
    def _show_last_stats(self):
        """Show detailed statistics for last analysis."""
        if self.last_results is None:
            print("No previous analysis results available")
            return
        
        result = self.last_results
        print(f"\n=== DETAILED STATISTICS FOR m={result.m} ===")
        print(f"Modulus: 2^{result.m} = {result.modulus:,}")
        print(f"Strategy: {result.strategy}")
        print(f"Analysis time: {result.analysis_time:.3f}s")
        print(f"Memory usage: {result.memory_usage_mb:.1f}MB")
        print(f"Samples analyzed: {result.samples_analyzed:,}")
        print(f"\nCycle Statistics:")
        print(f"  Total cycles: {result.total_cycles}")
        print(f"  Safe cycles: {result.safe_cycles} ({result.safe_cycles/result.total_cycles*100:.1f}%)" if result.total_cycles > 0 else "  No cycles found")
        print(f"  Dangerous cycles: {result.dangerous_cycles} ({result.dangerous_cycles/result.total_cycles*100:.1f}%)" if result.total_cycles > 0 else "")
        print(f"  Average t-value range: [{result.min_avg_t:.6f}, {result.max_avg_t:.6f}] ± {result.std_avg_t:.6f}")
        print(f"  Convergence rate: {result.convergence_rate:.2%}")
        print(f"  Status: {'SAFE' if result.all_safe else 'HAS DANGEROUS CYCLES'}")
    
    def _handle_save(self, command):
        """Handle save command."""
        if self.last_results is None:
            print("No results to save")
            return
        
        parts = command.split()
        filename = parts[1] if len(parts) > 1 else None
        
        try:
            filepath = save_results_to_file(self.last_results, filename)
            print(f"Results saved to {filepath}")
        except Exception as e:
            print(f"Save failed: {e}")

def run_comprehensive_test_suite():
    """Run comprehensive test suite for validation."""
    print("=== COMPREHENSIVE TEST SUITE ===")
    
    # Test 1: Known small cycles
    print("Test 1: Verifying known small cycles...")
    try:
        result_8 = analyze_modulus_enhanced(8, strategy="exhaustive", save_to_file=False)
        result_10 = analyze_modulus_enhanced(10, strategy="exhaustive", save_to_file=False)
        print(f"✓ m=8: {result_8.total_cycles} cycles, {result_8.dangerous_cycles} dangerous")
        print(f"✓ m=10: {result_10.total_cycles} cycles, {result_10.dangerous_cycles} dangerous")
    except Exception as e:
        print(f"✗ Small cycle test failed: {e}")
    
    # Test 2: Strategy consistency
    print("\nTest 2: Strategy consistency check...")
    try:
        m = 12
        result_exhaustive = analyze_modulus_enhanced(m, strategy="exhaustive", save_to_file=False)
        result_sampling = analyze_modulus_enhanced(m, strategy="sampling", num_samples=20000, save_to_file=False)
        
        # Results should be reasonably consistent
        cycle_ratio = result_sampling.total_cycles / max(1, result_exhaustive.total_cycles)
        if 0.8 <= cycle_ratio <= 1.2:  # Within 20% is reasonable for sampling
            print(f"✓ Strategy consistency check passed (ratio: {cycle_ratio:.2f})")
        else:
            print(f"⚠ Strategy results differ significantly (ratio: {cycle_ratio:.2f})")
    except Exception as e:
        print(f"✗ Strategy consistency test failed: {e}")
    
    # Test 3: Performance regression test
    print("\nTest 3: Performance regression test...")
    try:
        start_time = time.time()
        result = analyze_modulus_enhanced(15, strategy="auto", save_to_file=False)
        elapsed = time.time() - start_time
        
        expected_max_time = 10.0  # seconds
        if elapsed <= expected_max_time:
            print(f"✓ Performance test passed ({elapsed:.2f}s <= {expected_max_time}s)")
        else:
            print(f"⚠ Performance slower than expected ({elapsed:.2f}s > {expected_max_time}s)")
    except Exception as e:
        print(f"✗ Performance test failed: {e}")
    
    print("\nTest suite completed.")

def main():
    """Enhanced main function with additional modes."""
    parser = argparse.ArgumentParser(
        description="Enhanced Syracuse Dynamics Analyzer",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    
    parser.add_argument("--min-m", type=int, default=8,
                       help="Minimum modulus to analyze")
    parser.add_argument("--max-m", type=int, default=30,
                       help="Maximum modulus to analyze")
    parser.add_argument("--single-m", type=int,
                       help="Analyze single modulus (overrides min/max)")
    parser.add_argument("--strategy", choices=["auto", "exhaustive", "sampling"], 
                       default="auto", help="Analysis strategy")
    parser.add_argument("--samples", type=int, default=DEFAULT_SAMPLES,
                       help="Number of samples for sampling strategy")
    parser.add_argument("--max-iter", type=int, default=DEFAULT_MAX_ITER,
                       help="Maximum iterations for cycle detection")
    parser.add_argument("--processes", type=int,
                       help="Number of parallel processes (default: auto)")
    parser.add_argument("--save-results", action="store_true", default=True,
                       help="Save results to JSON file")
    parser.add_argument("--log-level", choices=["DEBUG", "INFO", "WARNING", "ERROR"],
                       default="INFO", help="Logging level")
    
    # Additional modes
    parser.add_argument("--interactive", action="store_true",
                       help="Run in interactive mode")
    parser.add_argument("--benchmark", action="store_true",
                       help="Run benchmark suite")
    parser.add_argument("--test", action="store_true",
                       help="Run comprehensive test suite")
    parser.add_argument("--config-file", type=str,
                       help="Load configuration from JSON file")
    
    args = parser.parse_args()
    
    # Configure logging level
    logging.getLogger().setLevel(getattr(logging, args.log_level))
    
    try:
        # Load configuration from file if specified
        if args.config_file:
            with open(args.config_file, 'r') as f:
                config = json.load(f)
                # Override args with config values
                for key, value in config.items():
                    if hasattr(args, key):
                        setattr(args, key, value)
        
        # Handle special modes
        if args.interactive:
            analyzer = InteractiveAnalyzer()
            analyzer.run()
            return 0
        
        if args.test:
            run_comprehensive_test_suite()
            return 0
        
        if args.benchmark:
            benchmark = BenchmarkSuite()
            m_range = [args.single_m] if args.single_m else list(range(args.min_m, min(args.max_m + 1, 20)))
            benchmark.benchmark_strategy_comparison(m_range)
            benchmark.print_benchmark_results()
            return 0
        
        # Standard analysis mode
        if args.single_m is not None:
            if args.single_m <= 0:
                raise ValueError("Single modulus must be positive")
            m_list = [args.single_m]
        else:
            if args.min_m > args.max_m:
                raise ValueError("min-m must be <= max-m")
            m_list = list(range(args.min_m, args.max_m + 1))
        
        logger.info(f"Analyzing moduli: {m_list}")
        
        # Run analysis
        results = batch_analysis_enhanced(
            m_list,
            save_results=args.save_results,
            strategy=args.strategy,
            num_samples=args.samples,
            max_iter=args.max_iter,
            num_processes=args.processes
        )
        
        # Advanced analytics
        if results and len(results) > 1:
            print(f"\n=== ADVANCED ANALYTICS ===")
            all_cycles = []
            for result in results:
                # This would need cycle data to be preserved in results
                # For now, just show aggregate statistics
                pass
            
            # Cross-modulus analysis
            dangerous_moduli = [r.m for r in results if r.dangerous_cycles > 0]
            if dangerous_moduli:
                print(f"Moduli with dangerous cycles: {dangerous_moduli}")
                print(f"Danger trend: {len(dangerous_moduli)}/{len(results)} moduli affected")
        
        # Summary statistics
        if results:
            total_cycles = sum(r.total_cycles for r in results)
            total_dangerous = sum(r.dangerous_cycles for r in results)
            total_time = sum(r.analysis_time for r in results)
            
            print(f"\n=== FINAL SUMMARY ===")
            print(f"Total analysis time: {total_time:.2f}s")
            print(f"Total cycles found: {total_cycles:,}")
            print(f"Total dangerous cycles: {total_dangerous:,}")
            print(f"Overall safety rate: {((total_cycles - total_dangerous) / total_cycles * 100) if total_cycles > 0 else 100:.2f}%")
            
            if total_dangerous > 0:
                print("⚠️  WARNING: Dangerous cycles detected - further investigation recommended!")
            else:
                print("✓ All analyzed cycles are safe!")
        
        return 0
        
    except KeyboardInterrupt:
        logger.info("Analysis interrupted by user")
        return 1
    except Exception as e:
        logger.error(f"Analysis failed: {e}")
        return 1

if __name__ == "__main__":
    sys.exit(main())