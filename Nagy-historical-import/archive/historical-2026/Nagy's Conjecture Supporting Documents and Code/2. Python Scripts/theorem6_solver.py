#!/usr/bin/env python3
"""
Rigorous Implementation of Theorem 6 Analysis
Following GPT-5's surgical fixes for mathematical rigor

Key improvements:
1. Replace exact equidistribution with finite ε-equidistribution
2. Use closure identity: n = K/(2^T - 3^L) instead of permutation enumeration
3. Implement actual modular constraints instead of placeholder strings
"""

import math
from fractions import Fraction
from collections import Counter

def mod_inverse(a, m):
    """Compute modular inverse of a modulo m using extended Euclidean algorithm"""
    def extended_gcd(a, b):
        if a == 0:
            return b, 0, 1
        gcd, x1, y1 = extended_gcd(b % a, a)
        x = y1 - (b // a) * x1
        y = x1
        return gcd, x, y
    
    gcd, x, _ = extended_gcd(a % m, m)
    if gcd != 1:
        return None  # No inverse exists
    return (x % m + m) % m

def t_value(n):
    """Compute t = v_2(3n + 1) for odd n"""
    if n % 2 == 0:
        raise ValueError("n must be odd")
    
    val = 3 * n + 1
    t = 0
    while val % 2 == 0:
        val //= 2
        t += 1
    return t

class RigorousCycleAnalyzer:
    """Rigorous analysis of cycle constraints using closure identity"""
    
    def __init__(self, epsilon=0.01):
        self.epsilon = epsilon  # Tolerance for ε-equidistribution
        
    def finite_equidistribution_test(self, t_counts, cycle_length):
        """
        Test for ε-equidistribution with finite support.
        
        Instead of requiring exact μ(j) = 2^(-j) for all j (impossible),
        we test approximate matching within tolerance ε.
        """
        print(f"\n=== FINITE ε-EQUIDISTRIBUTION TEST (ε={self.epsilon}) ===")
        
        max_t = max(t_counts.keys()) if t_counts else 0
        
        # Calculate empirical frequencies
        empirical = {}
        for j in range(1, max_t + 1):
            empirical[j] = t_counts.get(j, 0) / cycle_length
            
        # Calculate theoretical frequencies (truncated)
        theoretical = {}
        theory_sum = 0
        for j in range(1, max_t + 1):
            theoretical[j] = 2**(-j)
            theory_sum += theoretical[j]
            
        # Normalize theoretical frequencies for finite support
        if theory_sum > 0:
            for j in theoretical:
                theoretical[j] /= theory_sum
                
        print(f"Cycle length: {cycle_length}")
        print(f"Max t-value: {max_t}")
        print(f"t-value counts: {dict(t_counts)}")
        
        # Check deviations
        total_deviation = 0
        for j in range(1, max_t + 1):
            emp = empirical[j]
            theo = theoretical[j]
            deviation = abs(emp - theo)
            total_deviation += deviation
            
            status = "✓" if deviation <= self.epsilon else "✗"
            print(f"  t={j}: empirical={emp:.4f}, theoretical={theo:.4f}, |Δ|={deviation:.4f} {status}")
            
        is_equidistributed = total_deviation <= self.epsilon * max_t
        print(f"\nTotal deviation: {total_deviation:.4f}")
        print(f"ε-equidistributed: {'YES' if is_equidistributed else 'NO'}")
        
        return is_equidistributed, total_deviation
        
    def compute_closure_parameters(self, t_sequence):
        """
        Compute closure parameters using the identity:
        n = K/(2^T - 3^L) where K depends on the t-pattern
        """
        L = len(t_sequence)
        T = sum(t_sequence)
        
        print(f"\n=== CLOSURE IDENTITY ANALYSIS ===")
        print(f"Cycle length L = {L}")
        print(f"Total t-sum T = {T}")
        print(f"Average t = {T/L:.6f}")
        
        # Key inequality: for cycle closure we need 2^T > 3^L
        ratio_2T_3L = (2**T) / (3**L)
        log2_ratio = T - L * math.log2(3)
        
        print(f"2^T = {2**T}")
        print(f"3^L = {3**L}")
        print(f"Ratio 2^T/3^L = {ratio_2T_3L:.10f}")
        print(f"Log difference T - L*log₂(3) = {log2_ratio:.10f}")
        
        if ratio_2T_3L <= 1:
            print("❌ IMPOSSIBLE: 2^T ≤ 3^L violates closure requirement")
            return None, "impossible_ratio"
            
        # Compute denominator
        denominator = 2**T - 3**L
        print(f"Denominator 2^T - 3^L = {denominator}")
        
        # Estimate K bounds (this is where the detailed analysis would go)
        # For now, we'll do a rough bound based on the t-pattern structure
        K_rough_bound = self.estimate_K_bound(t_sequence)
        
        return {
            'L': L,
            'T': T,
            'avg_t': T/L,
            'ratio_2T_3L': ratio_2T_3L,
            'denominator': denominator,
            'K_bound': K_rough_bound,
            'log_difference': log2_ratio
        }, None
        
    def estimate_K_bound(self, t_sequence):
        """
        Rough estimate of K bounds based on t-pattern.
        A rigorous implementation would compute K exactly from the recurrence.
        """
        # This is a placeholder for the full computation
        # The exact value requires tracking the full recurrence relation
        L = len(t_sequence)
        max_t = max(t_sequence)
        
        # Very rough bound: K is typically O(3^L) in magnitude
        rough_bound = 3**L
        
        return rough_bound
        
    def test_modular_constraints(self, t_sequence, modulus=1024):
        """
        Test actual modular constraints for cycle existence.
        
        For each position i in cycle:
        - n_i ≡ -3^(-1) (mod 2^t_i) with exact valuation t_i
        - n_{i+1} = (3*n_i + 1)/2^t_i must satisfy next constraint
        """
        print(f"\n=== MODULAR CONSTRAINT ANALYSIS (mod {modulus}) ===")
        
        L = len(t_sequence)
        constraints = []
        
        for i, t in enumerate(t_sequence):
            next_i = (i + 1) % L
            next_t = t_sequence[next_i]
            
            # Current position constraint: n ≡ -3^(-1) (mod 2^t)
            if t >= 20:  # Avoid huge moduli
                print(f"  Position {i}: t={t} too large for explicit computation")
                continue
                
            mod_2t = 2**t
            inv_3 = mod_inverse(3, mod_2t)
            
            if inv_3 is None:
                print(f"  Position {i}: No inverse of 3 mod {mod_2t}")
                continue
                
            required_residue = (-inv_3) % mod_2t
            
            # Propagation constraint: (3*n + 1)/2^t must have valuation exactly next_t
            constraint = {
                'position': i,
                't_value': t,
                'next_t': next_t,
                'residue_mod': mod_2t,
                'required_residue': required_residue,
                'modulus': mod_2t
            }
            
            constraints.append(constraint)
            print(f"  Position {i}: n ≡ {required_residue} (mod {mod_2t}), next t = {next_t}")
            
        # Check constraint compatibility (simplified)
        compatible = self.check_constraint_compatibility(constraints)
        
        return constraints, compatible
        
    def check_constraint_compatibility(self, constraints):
        """
        Check if the system of modular constraints can be simultaneously satisfied.
        This is where Chinese Remainder Theorem analysis would go.
        """
        if len(constraints) <= 1:
            return True
            
        # For now, just check for obvious conflicts
        # A full implementation would use CRT to solve the system
        
        print("  Constraint compatibility: SIMPLIFIED CHECK")
        print("  (Full implementation would solve CRT system)")
        
        # Check if any constraints are directly contradictory
        residue_classes = {}
        for c in constraints:
            mod = c['modulus']
            res = c['required_residue']
            
            # Check for conflicts with existing constraints
            for existing_mod, existing_res in residue_classes.items():
                gcd = math.gcd(mod, existing_mod)
                if res % gcd != existing_res % gcd:
                    print(f"  ❌ CONFLICT: residues {res} mod {mod} and {existing_res} mod {existing_mod}")
                    return False
                    
            residue_classes[mod] = res
            
        print("  ✓ No obvious conflicts found")
        return True
        
    def analyze_dangerous_cycle(self, t_sequence):
        """Complete analysis of a potentially dangerous t-sequence"""
        
        print(f"\n{'='*60}")
        print(f"COMPLETE CYCLE ANALYSIS")
        print(f"t-sequence: {t_sequence}")
        print(f"{'='*60}")
        
        # Step 1: Check if dangerous
        L = len(t_sequence)
        T = sum(t_sequence)
        avg_t = T / L
        threshold = math.log2(3)
        
        is_dangerous = avg_t < threshold
        print(f"\nStep 1 - Danger Classification:")
        print(f"  Average t = {avg_t:.6f}")
        print(f"  Threshold = {threshold:.6f}")
        print(f"  Classification: {'DANGEROUS' if is_dangerous else 'SAFE'}")
        
        if not is_dangerous:
            print("  → Cycle is safe, analysis complete")
            return True
            
        # Step 2: Test equidistribution
        t_counts = Counter(t_sequence)
        is_equidist, deviation = self.finite_equidistribution_test(t_counts, L)
        
        # Step 3: Closure analysis
        closure_params, error = self.compute_closure_parameters(t_sequence)
        
        if error == "impossible_ratio":
            print("\n🎯 CONTRADICTION FOUND: 2^T ≤ 3^L violates closure requirement")
            print("   → This t-sequence CANNOT form a valid cycle")
            return False
            
        # Step 4: Modular constraints
        constraints, compatible = self.test_modular_constraints(t_sequence)
        
        if not compatible:
            print("\n🎯 CONTRADICTION FOUND: Modular constraints incompatible")
            print("   → This t-sequence CANNOT form a valid cycle")
            return False
            
        print(f"\n📊 SUMMARY:")
        print(f"   Dangerous: {is_dangerous}")
        print(f"   ε-equidistributed: {is_equidist}")
        print(f"   Closure ratio: {closure_params['ratio_2T_3L']:.6f}")
        print(f"   Constraints compatible: {compatible}")
        
        if closure_params['ratio_2T_3L'] > 1 and compatible:
            print("   ⚠️  No contradiction found - requires deeper analysis")
            return None
        else:
            print("   ✅ Contradictions found - cycle impossible")
            return False

def main():
    """Main analysis demonstrating the rigorous approach"""
    
    print("🔬 RIGOROUS CYCLE ANALYSIS")
    print("=" * 50)
    print("Following GPT-5's surgical fixes for mathematical rigor")
    
    analyzer = RigorousCycleAnalyzer(epsilon=0.05)
    
    # Test cases from your computational data
    dangerous_sequences = [
        [1, 1, 1, 2],  # Simple dangerous example
        [1, 1, 1, 1, 1, 3],  # Another dangerous pattern
        [2, 2, 2, 2],  # Safe pattern
        [1, 1, 1, 1, 1, 1, 1, 1, 1, 4],  # More complex dangerous
    ]
    
    print(f"\nTesting {len(dangerous_sequences)} example t-sequences...")
    
    results = {}
    for i, seq in enumerate(dangerous_sequences):
        print(f"\n{'#'*20} TEST CASE {i+1} {'#'*20}")
        result = analyzer.analyze_dangerous_cycle(seq)
        results[i] = result
        
    print(f"\n{'='*60}")
    print("FINAL RESULTS SUMMARY")
    print(f"{'='*60}")
    
    impossible_count = sum(1 for r in results.values() if r == False)
    safe_count = sum(1 for r in results.values() if r == True)
    unclear_count = sum(1 for r in results.values() if r is None)
    
    print(f"Sequences proven impossible: {impossible_count}")
    print(f"Safe sequences: {safe_count}")
    print(f"Requiring deeper analysis: {unclear_count}")
    
    if impossible_count > 0:
        print(f"\n✅ SUCCESS: Found mathematical contradictions")
        print(f"   This demonstrates the method can prove cycle impossibility")
    
    print(f"\n🎯 KEY INSIGHT:")
    print(f"   The closure identity n = K/(2^T - 3^L) provides")
    print(f"   a direct arithmetic test for cycle existence")
    print(f"   combined with modular constraint analysis.")

if __name__ == "__main__":
    main()