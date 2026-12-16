#!/usr/bin/env python3
"""
Pure Python Ultra-Fast Syracuse Dynamics Analyzer
No external dependencies required - works with standard Python 3.6+
Optimized for large moduli analysis
"""

import math
import time
import random
import argparse
import multiprocessing as mp
from typing import List, Tuple, Dict, Optional, Set
from dataclasses import dataclass
from collections import defaultdict
import sys
import os
import gc
import tempfile
import struct

# Constants
LOG2_3 = math.log(3, 2)
MAX_CYCLE_LENGTH = 10000
MAX_PATH_LENGTH = 100000

@dataclass
class FastCycleResult:
    """Lightweight result structure for fast processing."""
    cycle_hash: int
    length: int
    avg_t: float
    is_dangerous: bool

class CompactBitSet:
    """Memory-efficient bit set using Python integers for tracking visited residues."""
    
    def __init__(self, m: int):
        self.m = m
        # Use chunks of integers to represent bits
        # Each integer can hold 63 bits (avoiding sign bit issues)
        self.chunk_bits = 62
        self.num_chunks = ((1 << (m - 1)) + self.chunk_bits - 1) // self.chunk_bits
        self.chunks = [0] * min(self.num_chunks, 1000000)  # Limit memory usage
        self.max_chunks = len(self.chunks)
    
    def set_bit(self, residue: int):
        """Set bit for odd residue."""
        if residue % 2 == 0:
            return
        
        bit_index = (residue - 1) // 2
        chunk_index = bit_index // self.chunk_bits
        bit_offset = bit_index % self.chunk_bits
        
        if chunk_index < self.max_chunks:
            self.chunks[chunk_index] |= (1 << bit_offset)
    
    def get_bit(self, residue: int) -> bool:
        """Check if bit is set for odd residue."""
        if residue % 2 == 0:
            return False
        
        bit_index = (residue - 1) // 2
        chunk_index = bit_index // self.chunk_bits
        bit_offset = bit_index % self.chunk_bits
        
        if chunk_index >= self.max_chunks:
            return False
        
        return bool(self.chunks[chunk_index] & (1 << bit_offset))

def fast_v2(n: int) -> int:
    """Fast 2-adic valuation using bit manipulation."""
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1

def fast_syracuse_step(r: int, m: int) -> Tuple[int, int]:
    """Fast Syracuse step computation."""
    val = 3 * r + 1
    t = fast_v2(val)
    mask = (1 << m) - 1
    return (val >> t) & mask, t

class PurePythonAnalyzer:
    """Pure Python analyzer optimized for speed without external dependencies."""
    
    def __init__(self, m: int):
        if m <= 0:
            raise ValueError("Modulus exponent must be positive")
        
        self.m = m
        self.modulus = 1 << m
        self.mask = self.modulus - 1
        
        print(f"Initializing pure Python analyzer for m={m}")
        print(f"Modulus: 2^{m} = {self.modulus:,}")
        
        # Initialize high-quality random number generator
        self.rng = random.Random(42)
    
    def generate_smart_samples(self, num_samples: int) -> List[int]:
        """Generate stratified samples with good coverage."""
        samples = []
        
        # Use multiple strategies for better coverage
        strategies = [
            self._uniform_random_samples,
            self._power_of_2_biased_samples,
            self._arithmetic_sequence_samples,
            self._fibonacci_like_samples
        ]
        
        samples_per_strategy = num_samples // len(strategies)
        remaining_samples = num_samples % len(strategies)
        
        for i, strategy in enumerate(strategies):
            count = samples_per_strategy + (1 if i < remaining_samples else 0)
            if count > 0:
                strategy_samples = strategy(count)
                samples.extend(strategy_samples)
        
        # Remove duplicates and ensure all are odd
        unique_samples = list(set(s for s in samples if s % 2 == 1 and 0 < s < self.modulus))
        
        # If we don't have enough unique samples, fill with random
        while len(unique_samples) < num_samples:
            candidate = self.rng.randrange(1, self.modulus, 2)
            if candidate not in unique_samples:
                unique_samples.append(candidate)
        
        return unique_samples[:num_samples]
    
    def _uniform_random_samples(self, count: int) -> List[int]:
        """Generate uniform random odd samples."""
        return [self.rng.randrange(1, self.modulus, 2) for _ in range(count)]
    
    def _power_of_2_biased_samples(self, count: int) -> List[int]:
        """Generate samples biased toward powers of 2 (often interesting)."""
        samples = []
        for _ in range(count):
            # Choose a power of 2 and add small random offset
            power = self.rng.randint(1, min(self.m, 20))
            base = (1 << power) | 1  # Make odd
            offset = self.rng.randint(-100, 100) * 2  # Keep odd
            sample = (base + offset) % self.modulus
            if sample > 0 and sample % 2 == 1:
                samples.append(sample)
        return samples
    
    def _arithmetic_sequence_samples(self, count: int) -> List[int]:
        """Generate samples from arithmetic sequences."""
        samples = []
        for _ in range(count // 3):  # Multiple sequences
            start = self.rng.randrange(1, min(10000, self.modulus), 2)
            step = self.rng.randrange(2, min(1000, self.modulus // 100), 2)
            
            for i in range(3):  # 3 elements per sequence
                if len(samples) >= count:
                    break
                sample = (start + i * step) % self.modulus
                if sample > 0 and sample % 2 == 1:
                    samples.append(sample)
        return samples
    
    def _fibonacci_like_samples(self, count: int) -> List[int]:
        """Generate samples using Fibonacci-like sequences."""
        samples = []
        
        # Multiple starting pairs
        for _ in range(max(1, count // 20)):
            a, b = self.rng.randrange(1, 1000, 2), self.rng.randrange(1, 1000, 2)
            
            for _ in range(min(20, count - len(samples))):
                c = (a + b) % self.modulus
                if c > 0 and c % 2 == 1:
                    samples.append(c)
                a, b = b, c
                
                if len(samples) >= count:
                    break
        
        return samples
    
    def brent_cycle_detection(self, start: int, max_iter: int = 100000) -> Optional[Tuple[int, float]]:
        """Brent's cycle detection algorithm - often faster than Floyd."""
        power = 1
        lam = 1  # Lambda (cycle length)
        tortoise = start
        hare, _ = fast_syracuse_step(start, self.m)
        
        total_t = 0
        iterations = 0
        
        # Phase 1: Find cycle length
        while tortoise != hare and iterations < max_iter:
            if power == lam:
                tortoise = hare
                power *= 2
                lam = 0
            
            try:
                hare, t = fast_syracuse_step(hare, self.m)
                total_t += t
                lam += 1
                iterations += 1
            except (OverflowError, ValueError):
                return None  # Computation error
        
        if iterations >= max_iter or lam <= 0 or lam > MAX_CYCLE_LENGTH:
            return None
        
        # Compute average t-value for the cycle
        avg_t = total_t / lam
        return lam, avg_t
    
    def optimized_floyd_detection(self, start: int, max_iter: int = 100000) -> Optional[Tuple[int, float]]:
        """Optimized Floyd cycle detection with early termination."""
        tortoise = hare = start
        total_t = 0
        iterations = 0
        
        # Phase 1: Find meeting point
        try:
            while iterations < max_iter:
                tortoise, t1 = fast_syracuse_step(tortoise, self.m)
                hare, t2 = fast_syracuse_step(hare, self.m)
                hare, t3 = fast_syracuse_step(hare, self.m)
                
                total_t += t1 + t2 + t3
                iterations += 3
                
                if tortoise == hare:
                    break
            else:
                return None
            
            # Phase 2: Find cycle start and length
            mu = 0  # Start of cycle
            tortoise = start
            while tortoise != hare:
                tortoise, _ = fast_syracuse_step(tortoise, self.m)
                hare, _ = fast_syracuse_step(hare, self.m)
                mu += 1
            
            # Phase 3: Find cycle length
            lam = 1  # Cycle length
            hare, cycle_t = fast_syracuse_step(tortoise, self.m)
            while tortoise != hare:
                hare, t = fast_syracuse_step(hare, self.m)
                cycle_t += t
                lam += 1
                
                if lam > MAX_CYCLE_LENGTH:
                    return None
            
            if lam > 0:
                avg_t = cycle_t / lam
                return lam, avg_t
            
        except (OverflowError, ValueError):
            return None
        
        return None
    
    def parallel_worker(self, args: Tuple) -> List[FastCycleResult]:
        """Worker function for parallel processing."""
        worker_id, samples, max_iter, algorithm = args
        
        print(f"Worker {worker_id}: Starting with {len(samples)} samples")
        
        results = []
        local_cache = set()
        
        # Choose detection algorithm
        detect_func = self.brent_cycle_detection if algorithm == 'brent' else self.optimized_floyd_detection
        
        for i, sample in enumerate(samples):
            if i % 10000 == 0 and i > 0:
                print(f"Worker {worker_id}: {i}/{len(samples)} samples processed ({len(results)} cycles found)")
            
            result = detect_func(sample, max_iter)
            
            if result is not None:
                cycle_length, avg_t = result
                
                # Simple deduplication using rounded avg_t
                cycle_signature = (cycle_length, round(avg_t * 1000000))  # 6 decimal places
                
                if cycle_signature not in local_cache:
                    local_cache.add(cycle_signature)
                    
                    cycle_hash = hash(cycle_signature)
                    fast_result = FastCycleResult(
                        cycle_hash=cycle_hash,
                        length=cycle_length,
                        avg_t=avg_t,
                        is_dangerous=avg_t < LOG2_3
                    )
                    results.append(fast_result)
        
        print(f"Worker {worker_id}: Completed - found {len(results)} unique cycles")
        return results
    
    def analyze(self, num_samples: int = 1000000, 
                max_iter: int = 50000,
                algorithm: str = 'brent',
                num_processes: int = None) -> Dict:
        """Main analysis function."""
        
        print(f"Starting analysis with {num_samples:,} samples")
        print(f"Algorithm: {algorithm}")
        print(f"Max iterations: {max_iter:,}")
        
        start_time = time.time()
        
        # Generate samples
        print("Generating stratified samples...")
        samples = self.generate_smart_samples(num_samples)
        sample_gen_time = time.time() - start_time
        print(f"Sample generation completed in {sample_gen_time:.2f}s")
        
        # Parallel processing
        if num_processes is None:
            num_processes = min(mp.cpu_count(), 16)  # Reasonable limit
        
        print(f"Starting parallel analysis with {num_processes} processes...")
        
        # Split samples among workers
        chunk_size = max(1000, len(samples) // num_processes)
        chunks = [samples[i:i + chunk_size] for i in range(0, len(samples), chunk_size)]
        
        # Prepare arguments for workers
        args_list = [
            (i, chunk, max_iter, algorithm)
            for i, chunk in enumerate(chunks) if chunk
        ]
        
        # Run parallel analysis
        with mp.Pool(processes=num_processes) as pool:
            parallel_results = pool.map(self.parallel_worker, args_list)
        
        # Merge and deduplicate results
        print("Merging results...")
        all_results = []
        global_signatures = set()
        
        for worker_results in parallel_results:
            for result in worker_results:
                signature = (result.length, round(result.avg_t * 1000000))
                if signature not in global_signatures:
                    global_signatures.add(signature)
                    all_results.append(result)
        
        elapsed = time.time() - start_time
        
        # Statistical analysis
        dangerous_results = [r for r in all_results if r.is_dangerous]
        safe_results = [r for r in all_results if not r.is_dangerous]
        
        if all_results:
            avg_t_values = [r.avg_t for r in all_results]
            min_avg_t = min(avg_t_values)
            max_avg_t = max(avg_t_values)
            mean_avg_t = sum(avg_t_values) / len(avg_t_values)
            
            # Simple standard deviation
            variance = sum((t - mean_avg_t) ** 2 for t in avg_t_values) / len(avg_t_values)
            std_avg_t = math.sqrt(variance)
            
            danger_rate = len(dangerous_results) / len(all_results)
            
            # Rough confidence interval (normal approximation)
            if len(all_results) > 30:  # Large sample assumption
                std_error = math.sqrt(danger_rate * (1 - danger_rate) / len(all_results))
                margin_error = 1.96 * std_error  # 95% confidence
                confidence_interval = (
                    max(0, danger_rate - margin_error),
                    min(1, danger_rate + margin_error)
                )
            else:
                confidence_interval = (0.0, 1.0)  # Very wide for small samples
        else:
            min_avg_t = max_avg_t = mean_avg_t = std_avg_t = 0.0
            danger_rate = 0.0
            confidence_interval = (0.0, 0.0)
        
        result = {
            "m": self.m,
            "modulus": self.modulus,
            "samples_analyzed": len(samples),
            "analysis_time": elapsed,
            "sample_generation_time": sample_gen_time,
            "cycles_found": len(all_results),
            "dangerous_cycles": len(dangerous_results),
            "safe_cycles": len(safe_results),
            "danger_rate": danger_rate,
            "confidence_interval": confidence_interval,
            "min_avg_t": min_avg_t,
            "max_avg_t": max_avg_t,
            "mean_avg_t": mean_avg_t,
            "std_avg_t": std_avg_t,
            "throughput_samples_per_sec": len(samples) / elapsed,
            "algorithm": algorithm,
            "processes_used": num_processes
        }
        
        self.print_results(result)
        
        if dangerous_results:
            print(f"\nDangerous cycles details:")
            for i, dr in enumerate(dangerous_results[:10]):  # Show first 10
                print(f"  #{i+1}: Length={dr.length}, avg_t={dr.avg_t:.6f}")
        
        return result
    
    def print_results(self, result: Dict):
        """Print formatted analysis results."""
        print(f"\n{'='*80}")
        print(f"PURE PYTHON ANALYSIS RESULTS FOR m={result['m']}")
        print(f"{'='*80}")
        print(f"Modulus: 2^{result['m']} = {result['modulus']:,}")
        print(f"Algorithm: {result['algorithm']}")
        print(f"Processes: {result['processes_used']}")
        
        print(f"\nTiming:")
        print(f"- Total time: {result['analysis_time']:.2f}s")
        print(f"- Sample generation: {result['sample_generation_time']:.2f}s")
        print(f"- Analysis time: {result['analysis_time'] - result['sample_generation_time']:.2f}s")
        print(f"- Throughput: {result['throughput_samples_per_sec']:,.0f} samples/second")
        
        print(f"\nResults:")
        print(f"- Samples analyzed: {result['samples_analyzed']:,}")
        print(f"- Unique cycles found: {result['cycles_found']:,}")
        print(f"- Dangerous cycles: {result['dangerous_cycles']:,}")
        print(f"- Safe cycles: {result['safe_cycles']:,}")
        
        if result['cycles_found'] > 0:
            print(f"\nStatistics:")
            print(f"- Danger rate: {result['danger_rate']:.6f} ({result['danger_rate']*100:.4f}%)")
            print(f"- 95% CI: [{result['confidence_interval'][0]:.6f}, {result['confidence_interval'][1]:.6f}]")
            print(f"- avg_t range: [{result['min_avg_t']:.6f}, {result['max_avg_t']:.6f}]")
            print(f"- Mean avg_t: {result['mean_avg_t']:.6f} ± {result['std_avg_t']:.6f}")
            print(f"- Threshold: {LOG2_3:.6f}")
            
            if result['dangerous_cycles'] > 0:
                print(f"\n⚠️  WARNING: Found {result['dangerous_cycles']} dangerous cycles!")
                print(f"   Danger rate: {result['danger_rate']:.6f}")
            else:
                print(f"\n✅ No dangerous cycles found.")
                print(f"   All cycles satisfy avg_t >= {LOG2_3:.6f}")

def batch_analysis(m_range: List[int], **kwargs) -> List[Dict]:
    """Batch analysis for multiple moduli."""
    
    print(f"PURE PYTHON BATCH ANALYSIS")
    print(f"Moduli range: {m_range}")
    print(f"Python version: {sys.version}")
    
    results = []
    total_start = time.time()
    
    for i, m in enumerate(m_range, 1):
        print(f"\n{'-'*60}")
        print(f"Progress: {i}/{len(m_range)} - Analyzing m={m}")
        print(f"{'-'*60}")
        
        try:
            analyzer = PurePythonAnalyzer(m)
            result = analyzer.analyze(**kwargs)
            results.append(result)
            
            # Cleanup
            del analyzer
            gc.collect()
            
            # Early warning
            if result['dangerous_cycles'] > 0:
                print(f"\n🚨 ALERT: Found dangerous cycles at m={m}!")
        
        except Exception as e:
            print(f"❌ Analysis failed for m={m}: {e}")
            import traceback
            traceback.print_exc()
            continue
    
    total_time = time.time() - total_start
    
    if results:
        print(f"\n{'='*80}")
        print(f"BATCH SUMMARY")
        print(f"{'='*80}")
        print(f"Total time: {total_time:.2f}s")
        print(f"Analyzed: {len(results)}/{len(m_range)} moduli")
        
        print(f"\n{'m':<3} {'Samples':<10} {'Cycles':<8} {'Dangerous':<10} {'Rate':<12} {'Time':<8} {'Speed':<12}")
        print(f"{'-'*75}")
        
        total_dangerous = 0
        for r in results:
            rate_str = f"{r['danger_rate']:.8f}" if r['cycles_found'] > 0 else "N/A"
            speed_str = f"{r['throughput_samples_per_sec']:,.0f}/s"
            total_dangerous += r['dangerous_cycles']
            
            print(f"{r['m']:<3} {r['samples_analyzed']:<10,} {r['cycles_found']:<8,} "
                  f"{r['dangerous_cycles']:<10,} {rate_str:<12} {r['analysis_time']:<8.1f} {speed_str:<12}")
        
        if total_dangerous > 0:
            print(f"\n⚠️  TOTAL DANGEROUS CYCLES FOUND: {total_dangerous}")
        else:
            print(f"\n✅ NO DANGEROUS CYCLES FOUND IN ANY MODULUS")
    
    return results

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description="Pure Python Ultra-Fast Syracuse Analyzer",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    
    parser.add_argument("--min-m", type=int, default=8,
                       help="Minimum modulus")
    parser.add_argument("--max-m", type=int, default=30,
                       help="Maximum modulus")
    parser.add_argument("--single-m", type=int,
                       help="Analyze single modulus")
    parser.add_argument("--samples", type=int, default=1000000,
                       help="Number of samples")
    parser.add_argument("--max-iter", type=int, default=50000,
                       help="Maximum iterations per detection")
    parser.add_argument("--algorithm", choices=['brent', 'floyd'], default='brent',
                       help="Cycle detection algorithm")
    parser.add_argument("--processes", type=int,
                       help="Number of processes (default: auto)")
    
    args = parser.parse_args()
    
    print("System Information:")
    print(f"- Python: {sys.version}")
    print(f"- CPU cores: {mp.cpu_count()}")
    print(f"- Platform: {sys.platform}")
    
    try:
        if args.single_m:
            m_list = [args.single_m]
        else:
            m_list = list(range(args.min_m, args.max_m + 1))
        
        analysis_kwargs = {
            'num_samples': args.samples,
            'max_iter': args.max_iter,
            'algorithm': args.algorithm,
            'num_processes': args.processes
        }
        
        results = batch_analysis(m_list, **analysis_kwargs)
        
        return 0 if results else 1
        
    except KeyboardInterrupt:
        print("\nAnalysis interrupted by user")
        return 1
    except Exception as e:
        print(f"Analysis failed: {e}")
        import traceback
        traceback.print_exc()
        return 1

if __name__ == "__main__":
    sys.exit(main())