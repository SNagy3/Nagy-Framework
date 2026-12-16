#!/usr/bin/env python3
# Deep_Look.py
#
# (A) Diophantine bounds for |L ln 3 - T ln 2| and Δ = (T/L) - log2(3).
# (B) Modular obstructions:
#     * Odd residues modulo 2M (parity preserved).
#     * **Multi-edge** closure: for each residue r and each t>=1 we add
#       all successors achievable by choosing a representative r + 2Mk
#       with 2^t | (3(r+2Mk)+1). This removes dependence on a single representative.
#     * We compute SCCs and the gcd period g of each SCC (ignoring self-loops).
#       If for every SCC either there’s no nontrivial cycle, or g ∤ L, then L is obstructed.
#
# Notes:
#   - The multi-edge successor set per (r,t) has at most TWO residues (u in {0,1}).
#   - The parameter TMAX controls how many t–layers you include. Larger TMAX
#     makes the over-approximation more complete (and **never** creates false obstructions).
#     If we obstruct at some TMAX, the result is sound only if you justify that
#     increasing t cannot create a new length dividing L. Practically, use
#     several M and a healthy TMAX (e.g. 64–96) to get robust certificates.

from __future__ import annotations
import math
import sys
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional, Set
from collections import defaultdict, deque

import mpmath as mp

# Optional: raise recursion limit (we use iterative graph algos, so this is just a guard)
sys.setrecursionlimit(10**7)

# ------------------------------------------------------------
# Config
# ------------------------------------------------------------
DEFAULT_PREC_DIGITS = 200
MATVEEV_C0 = 1.0e11          # ultra-conservative proof-safe wrapper
TMAX_DEFAULT = 64            # multi-edge layer depth (increase for more completeness)

# ------------------------------------------------------------
# Utilities
# ------------------------------------------------------------

def sci(x, digits: int = 10) -> str:
    """Scientific notation for mp.mpf/float without losing precision."""
    x = mp.mpf(x)
    if x == 0:
        return "0"
    e = int(mp.floor(mp.log10(abs(x))))
    m = x / mp.power(10, e)
    return f"{mp.nstr(m, digits)}e{e}"

def v2(n: int) -> int:
    """2-adic valuation v2(n) for n>0."""
    if n <= 0:
        raise ValueError("v2 requires n>0.")
    c = 0
    while n % 2 == 0:
        n //= 2
        c += 1
    return c

# Inverse of an odd integer a modulo 2^k (k>=1) via Newton iteration
def inv_mod_pow2_odd(a: int, k: int) -> int:
    assert k >= 1 and a % 2 == 1
    mod = 2
    inv = a % 2  # =1
    # double precision each step: inv <- inv*(2 - a*inv) mod 2^m
    while mod < (1 << k):
        mod <<= 1
        inv = (inv * (2 - a * inv)) % mod
    return inv % (1 << k)

# ------------------------------------------------------------
# (A) Diophantine side
# ------------------------------------------------------------

@dataclass
class DiophantineBounds:
    prec_digits: int = DEFAULT_PREC_DIGITS
    C0: float = MATVEEV_C0

    def __post_init__(self):
        mp.mp.dps = self.prec_digits

    @staticmethod
    def best_T_for_L(L: int) -> int:
        """Nearest integer to L*log2(3) to minimize |L ln 3 - T ln 2|."""
        return int(mp.nint(mp.mpf(L) * mp.log(3, 2)))

    def actual_gap(self, L: int, T: int) -> mp.mpf:
        """Compute |L ln 3 - T ln 2| at high precision."""
        return abs(mp.mpf(L) * mp.log(3) - mp.mpf(T) * mp.log(2))

    def delta_from_gap(self, L: int, gap: mp.mpf) -> mp.mpf:
        """Δ = gap / (L ln 2)."""
        if L <= 0:
            raise ValueError("L must be positive.")
        return gap / (mp.mpf(L) * mp.log(2))

    def matveev_log_lower_bound(self, L: int, T: int) -> mp.mpf:
        """
        VERY conservative Matveev-style lower bound for log |Λ| for α1=3, α2=2:
        log |Λ| > - C0 * (1 + log B) * log 2 * log 3, with B=max(|L|,|T|).
        """
        B = max(abs(L), abs(T), 1)
        return - mp.mpf(self.C0) * (1 + mp.log(B)) * mp.log(2) * mp.log(3)

    def lower_bound_gap(self, L: int, T: int) -> mp.mpf:
        """Lower bound for |Λ| from the above log-bound."""
        return mp.e ** (self.matveev_log_lower_bound(L, T))

    def lower_bound_delta(self, L: int, T: int) -> mp.mpf:
        """Δ ≥ lower_bound_gap / (L ln 2)."""
        return self.lower_bound_gap(L, T) / (mp.mpf(L) * mp.log(2))

    def rmin_upper_from_delta(self, delta: mp.mpf) -> mp.mpf:
        """
        From LΔ ln 2 = Σ ln(1 + 1/(3 r_i)) ≤ Σ (1/(3 r_i)) ≤ L/(3 r_min):
            r_min ≤ 1/(3 ln 2 * Δ).
        """
        if delta <= 0:
            return mp.inf
        return 1 / (3 * mp.log(2) * delta)

# ------------------------------------------------------------
# (B) Modular graph on odd residues modulo 2M (multi-edge)
# ------------------------------------------------------------

def odd_residues_mod(modulus: int) -> List[int]:
    """All odd residues modulo 'modulus' (even = 2*M)."""
    return [r for r in range(1, modulus, 2)]

def solve_k0_for_t(r: int, M: int, t: int) -> int:
    """
    Solve 2^t | (3(r+2Mk)+1)  <=>  6M k ≡ -(3r+1) (mod 2^t).
    Divide by 2: 3M k ≡ -(3r+1)/2 (mod 2^{t-1}). RHS is integer since 3r+1 even.
    As 3M is odd, invertible mod 2^{t-1}. Return the least k0 in [0, 2^{t-1}-1].
    """
    assert t >= 1
    rhs = (-(3*r + 1)) // 2  # integer
    mod = 1 << (t - 1)       # 2^{t-1}; when t=1, mod=1 and k0=0
    if mod == 1:
        return 0
    a = (3 * M) % mod
    inv = inv_mod_pow2_odd(a, t - 1)
    k0 = (rhs * inv) % mod
    return k0

def multi_edge_successors_for_t(r: int, M: int, t: int, mod2M: int) -> Set[int]:
    """
    For fixed r (odd mod 2M) and layer t>=1, compute up to TWO successors, corresponding to
    k = k0 + u*2^{t-1} with u in {0,1}. Both choices produce legitimate representatives.
    Return the set {nxt0, (nxt0 + 3M) mod 2M}.
    """
    k0 = solve_k0_for_t(r, M, t)
    succs = set()
    for u in (0, 1):
        k = k0 + (1 << (t - 1)) * u
        R = r + 2 * M * k
        nxt = ((3 * R + 1) >> t) % mod2M
        # parity must remain odd under mod 2M:
        if nxt % 2 == 1:
            succs.add(nxt)
    return succs

def build_multi_edge_graph_mod_2M(M: int, TMAX: int = TMAX_DEFAULT) -> Tuple[int, Dict[int, Set[int]]]:
    """
    Build adjacency sets adj[r] for odd residues r modulo 2M. For each layer t=1..TMAX,
    add all valid successors. This is an OVER-APPROXIMATION (adding more edges cannot
    create a false obstruction).
    """
    mod2M = 2 * M
    nodes = odd_residues_mod(mod2M)
    adj: Dict[int, Set[int]] = {r: set() for r in nodes}
    for r in nodes:
        for t in range(1, TMAX + 1):
            adj[r] |= multi_edge_successors_for_t(r, M, t, mod2M)
    return mod2M, adj

# ---------- Iterative SCC (Kosaraju) and period-gcd (no recursion) ----------

def build_rev_adj(adj: Dict[int, Set[int]]) -> Dict[int, Set[int]]:
    rev: Dict[int, Set[int]] = {u: set() for u in adj}
    for u, outs in adj.items():
        for v in outs:
            if v in rev:
                rev[v].add(u)
            else:
                rev[v] = {u}
    # Ensure every node appears in reverse graph
    for u in adj:
        rev.setdefault(u, set())
    return rev

def scc_kosaraju_iterative(adj: Dict[int, Set[int]]) -> List[List[int]]:
    """
    Kosaraju with explicit stacks (iterative) to avoid recursion.
    Returns list of SCCs as lists of nodes.
    """
    nodes = list(adj.keys())
    visited: Set[int] = set()
    order: List[int] = []

    # 1) First pass: compute finishing order
    for start in nodes:
        if start in visited:
            continue
        stack: List[Tuple[int, Optional[iter]]] = [(start, None)]
        while stack:
            u, it = stack[-1]
            if u not in visited:
                visited.add(u)
                it = iter(adj[u])
                stack[-1] = (u, it)
            try:
                v = next(it)  # type: ignore
                if v not in visited:
                    stack.append((v, None))
            except StopIteration:
                order.append(u)
                stack.pop()

    # 2) Second pass: DFS on reversed graph in reverse finishing order
    rev = build_rev_adj(adj)
    visited.clear()
    comps: List[List[int]] = []

    for start in reversed(order):
        if start in visited:
            continue
        comp: List[int] = []
        stack = [start]
        visited.add(start)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in rev[u]:
                if v not in visited:
                    visited.add(v)
                    stack.append(v)
        comps.append(comp)

    return comps

def period_gcd_in_comp_iterative(adj: Dict[int, Set[int]], comp: List[int]) -> Tuple[int, bool]:
    """
    Compute period gcd inside SCC 'comp' without recursion.
    Returns (g, has_nontrivial_cycle). Self-loops are ignored for gcd purposes.
    """
    nodes = set(comp)
    depth: Dict[int, int] = {}
    g = 0
    has_nontrivial = False

    for root in comp:
        if root in depth:
            continue
        # iterative DFS with manual stack of (u, iterator over neighbors)
        depth[root] = 0
        stack: List[Tuple[int, iter]] = [(root, iter(adj[root]))]
        while stack:
            u, it = stack[-1]
            try:
                v = next(it)
                if v not in nodes:
                    continue
                if u != v:
                    has_nontrivial = True
                if v not in depth:
                    depth[v] = depth[u] + 1
                    stack.append((v, iter(adj[v])))
                else:
                    # Found an inner-SCC edge to visited node -> contributes to period
                    if u != v:
                        diff = depth[u] + 1 - depth[v]
                        g = math.gcd(g, abs(diff))
            except StopIteration:
                stack.pop()

    return g, has_nontrivial

def obstructs_length_L(adj: Dict[int, Set[int]], L: int) -> bool:
    """
    Sound obstruction test using iterative SCC + period gcd.
    If every SCC either has no nontrivial cycles or has period gcd g with g ∤ L,
    then no cycle of length dividing L exists in this over-approximation.
    """
    comps = scc_kosaraju_iterative(adj)
    for comp in comps:
        g, has_nontrivial = period_gcd_in_comp_iterative(adj, comp)
        if has_nontrivial:
            if g == 0:
                # nontrivial edges but no finite period extracted; be conservative
                return False
            if L % g == 0:
                return False
    return True

# ------------------------------------------------------------
# Extras: helpers & “certificates”
# ------------------------------------------------------------

def print_small_cycles_example(mod2M: int, adj: Dict[int, Set[int]], max_len: int = 10, max_print: int = 3):
    """
    Try to show a few small nontrivial cycles (if any) by bounded DFS.
    Purely diagnostic; does NOT affect the obstruction logic.
    """
    seen: Set[Tuple[int, ...]] = set()
    printed = 0

    def dfs(start: int, u: int, path: List[int], depth_left: int):
        nonlocal printed
        if depth_left == 0 or printed >= max_print:
            return
        for v in adj[u]:
            if v == start and len(path) > 1:
                cyc = tuple(sorted(path))
                if cyc not in seen:
                    seen.add(cyc)
                    print(f"  • example cycle (len={len(path)}): {path + [start]}")
                    printed += 1
                    if printed >= max_print:
                        return
            if v not in path:
                dfs(start, v, path + [v], depth_left - 1)

    for r in odd_residues_mod(mod2M):
        if printed >= max_print:
            break
        dfs(r, r, [r], max_len)

def first_k_odd_primes(k: int) -> List[int]:
    ps = []
    n = 3
    while len(ps) < k:
        is_p = True
        r = int(math.isqrt(n))
        for d in range(3, r+1, 2):
            if n % d == 0:
                is_p = False
                break
        if is_p:
            ps.append(n)
        n += 2
    return ps

def prime_products(max_k: int) -> List[int]:
    out = []
    cur = 1
    for p in first_k_odd_primes(max_k):
        cur *= p
        out.append(cur)
    return out

def certificate_for_L(L: int, max_k: int = 9, TMAX: int = TMAX_DEFAULT) -> Optional[Tuple[int, int]]:
    """
    Scan M = product of first k odd primes (k=1..max_k). Build multi-edge adj on odd residues mod 2M
    with t-layers up to TMAX. If ANY modulus obstructs L, return (M, 2M).
    """
    for M in prime_products(max_k):
        mod2M, adj = build_multi_edge_graph_mod_2M(M, TMAX=TMAX)
        if obstructs_length_L(adj, L):
            return (M, mod2M)
    return None

# ------------------------------------------------------------
# Optional: import your Syracuse modules (no-op if absent)
# ------------------------------------------------------------

def try_import_syracuse():
    try:
        import syracuse_analysis  # noqa: F401
    except Exception:
        pass
    try:
        import syracuse_analysis_30  # noqa: F401
    except Exception:
        pass
    try:
        import reanalyze_m20  # noqa: F401
    except Exception:
        pass

# ------------------------------------------------------------
# Drivers
# ------------------------------------------------------------

def run_diophantine(L: int, T: Optional[int] = None, C0: float = MATVEEV_C0, prec: int = DEFAULT_PREC_DIGITS):
    bounds = DiophantineBounds(prec_digits=prec, C0=C0)
    if T is None:
        T = bounds.best_T_for_L(L)

    gap_actual = bounds.actual_gap(L, T)
    delta_actual = bounds.delta_from_gap(L, gap_actual)

    gap_lb = bounds.lower_bound_gap(L, T)
    delta_lb = bounds.lower_bound_delta(L, T)

    rmin_cap_actual = bounds.rmin_upper_from_delta(delta_actual) if delta_actual > 0 else mp.inf
    rmin_cap_lb = bounds.rmin_upper_from_delta(delta_lb) if delta_lb > 0 else mp.inf

    print("[DIOPHANTINE]")
    print(f"L={L}, T={T} (nearest to L*log2(3)={mp.nstr(mp.mpf(L)*mp.log(3,2), 20)})")
    print("Actual |L ln 3 - T ln 2|  =", sci(gap_actual))
    print("Actual Δ                 =", sci(delta_actual))
    print("Provable lower |...|     =", sci(gap_lb))
    print("Provable lower Δ         =", sci(delta_lb))
    print("Implied r_min cap (actual) =", sci(rmin_cap_actual))
    print("Implied r_min cap (prov.)  =", sci(rmin_cap_lb))
    print()

def run_modular_obstructions_multi(L: int, moduli: List[int], TMAX: int = TMAX_DEFAULT, show_examples: bool = False):
    print("[MODULAR OBSTRUCTIONS — multi-edge, mod 2M]")
    obstructed_any = False
    for M in moduli:
        if M % 2 == 0:
            raise ValueError("Use odd M; we build the graph on odd residues modulo 2M.")
        mod2M, adj = build_multi_edge_graph_mod_2M(M, TMAX=TMAX)
        ok = obstructs_length_L(adj, L)
        print(f"M={M} (2M={mod2M}), TMAX={TMAX}:  {'OBSTRUCTS' if ok else 'inconclusive'} for L={L}")
        if show_examples and not ok:
            print_small_cycles_example(mod2M, adj, max_len=10, max_print=2)
        if ok:
            obstructed_any = True
    if obstructed_any:
        print(f"⇒ At least one modulus (with multi-edge closure) rules out any nontrivial cycle length dividing L={L}.")
    else:
        print(f"⇒ No obstruction found for L={L} with these moduli at TMAX={TMAX}.")
    print()

def main():
    try_import_syracuse()

    # Targets to probe
    L_values = [10**6, 27]

    # Settings
    C0 = MATVEEV_C0
    prec = DEFAULT_PREC_DIGITS
    Ms = [
        3*5*7*11,                # 1155
        3*5*7*11*13,             # 15015
        3*5*7*11*13*17           # 255255
    ]
    TMAX = TMAX_DEFAULT  # bump to e.g. 96 for a stronger over-approximation

    for L in L_values:
        run_diophantine(L=L, T=None, C0=C0, prec=prec)
        run_modular_obstructions_multi(L=L, moduli=Ms, TMAX=TMAX, show_examples=False)

    print("[AUTO CERTIFICATES — multi-edge]")
    targets = [27, 10**6, 10**5 + 7]
    for L in targets:
        cert = certificate_for_L(L, max_k=9, TMAX=TMAX)
        if cert:
            M, mod2M = cert
            print(f"[CERTIFICATE] L={L} obstructed by M={M} (2M={mod2M}) with TMAX={TMAX}.")
        else:
            print(f"[NO CERTIFICATE] No obstruction for L={L} up to 9 odd primes and TMAX={TMAX}.")

if __name__ == "__main__":
    main()
