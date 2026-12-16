#!/usr/bin/env python3
"""
lift_tree_explorer.py

Lift-tree explorer for Syracuse/Collatz odd-residue dynamics modulo 2^m,
now with tail-length (mu) data for each lifted seed.

Core definitions (odd residues mod 2^m):
  t(r)   = v2(3r+1)
  f_m(r) = (3r+1) / 2^{t(r)}   (reduced mod 2^m)

What this script does:
1) Enumerate all directed cycles in the odd-residue functional graph mod 2^m (for moderate m).
2) Compute per-cycle metrics: length, mean t, min/max t, dangerous flag (mean t < log2(3)),
   and defect measures (chi2, KL, TV) vs p(t=j)=2^{-j}.
3) For each selected base cycle at level m, build a lift-tree to depth d:
     - For each residue r in the parent cycle, seed two lifts at level m+1: r and r+2^m.
     - For each seed, run Floyd cycle-finding on f_{m+1} to obtain:
         mu  = tail length (steps before entering the terminal cycle)
         cycle = the terminal directed cycle
     - Group seeds by (parent cycle -> child terminal cycle), aggregating:
         weight      = number of lift-seeds mapping to that child cycle (<= 2*|C|)
         mu_samples  = list of all mu values for those seeds
         mu_min/max/mean/median

Outputs:
- <prefix>_nodes.csv : cycle nodes with metrics (unchanged schema from earlier versions)
- <prefix>_edges.csv : edges with weight + tail stats (NEW columns)
- <prefix>_tree.json : nodes + edges, including tail stats (NEW fields)

Examples (PowerShell):
  # Dangerous cycles at m=12 lifted to m=22
  python .\lift_tree_explorer.py --base-m 12 --depth 10 --mode dangerous --out-prefix m12_dangerous

  # Specific cycle at m=12
  python .\lift_tree_explorer.py --base-m 12 --depth 10 --mode cycle --cycle 871,1307,1961,1471,2207,3311 --out-prefix m12_example

Notes:
- Exact cycle enumeration is practical up to ~m=22 on typical machines (2^22 = 4,194,304 residues).
- For very large m, use a sampling script instead of full enumeration.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, deque
from dataclasses import dataclass, asdict
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple


LOG2_3 = math.log2(3.0)


# -----------------------------
# Core arithmetic / Syracuse map
# -----------------------------

def v2(n: int) -> int:
    """2-adic valuation v2(n) for n>0."""
    if n <= 0:
        raise ValueError("v2 expects positive integer")
    return (n & -n).bit_length() - 1


def t_of(r: int) -> int:
    """t(r) = v2(3r+1) for odd r."""
    return v2(3 * r + 1)


def step_mod_pow2(r: int, m: int) -> int:
    """
    Syracuse odd-residue step modulo 2^m:
      f_m(r) = (3r+1)/2^{v2(3r+1)}  (then reduced mod 2^m)
    """
    mask = (1 << m) - 1
    x = 3 * r + 1
    t = v2(x)
    y = x >> t  # y is odd
    return y & mask


# -----------------------------
# Cycle handling
# -----------------------------

def canonical_cycle(cyc: Sequence[int]) -> Tuple[int, ...]:
    """
    Canonical rotation of a directed cycle: rotate so the minimum value is first.
    Orientation is preserved.
    """
    if not cyc:
        return tuple()
    min_val = min(cyc)
    k = cyc.index(min_val)
    return tuple(list(cyc[k:]) + list(cyc[:k]))


def floyd_cycle_find(f: Callable[[int], int], x0: int) -> Tuple[int, int, List[int]]:
    """
    Floyd's cycle-finding algorithm.
    Returns (mu, lam, cycle_list) where:
      mu  = tail length (steps before entering cycle)
      lam = cycle length
      cycle_list = the directed cycle residues [c0, c1, ..., c_{lam-1}]
    """
    tortoise = f(x0)
    hare = f(f(x0))
    while tortoise != hare:
        tortoise = f(tortoise)
        hare = f(f(hare))

    mu = 0
    tortoise = x0
    while tortoise != hare:
        tortoise = f(tortoise)
        hare = f(hare)
        mu += 1

    lam = 1
    hare = f(tortoise)
    while tortoise != hare:
        hare = f(hare)
        lam += 1

    cycle = []
    x = tortoise
    for _ in range(lam):
        cycle.append(x)
        x = f(x)
    return mu, lam, cycle


def enumerate_cycles_pow2(m: int) -> List[Tuple[int, ...]]:
    """
    Enumerate all directed cycles in the odd-residue functional graph modulo 2^m.
    Returns list of canonical cycles (tuples).
    """
    mod = 1 << m
    f = lambda r: step_mod_pow2(r, m)

    visited = bytearray(mod)  # indexed by residue; we iterate only odd starts
    cycles: Dict[Tuple[int, ...], None] = {}

    for start in range(1, mod, 2):
        if visited[start]:
            continue

        path: List[int] = []
        idx: Dict[int, int] = {}
        x = start

        while True:
            if visited[x]:
                break
            if x in idx:
                c = path[idx[x]:]
                cycles[canonical_cycle(c)] = None
                break
            idx[x] = len(path)
            path.append(x)
            x = f(x)

        for node in path:
            visited[node] = 1

    return list(cycles.keys())


# -----------------------------
# Metrics / defects
# -----------------------------

@dataclass
class CycleMetrics:
    m: int
    length: int
    mean_t: float
    min_t: int
    max_t: int
    dangerous: bool
    healed: bool
    chi2: float
    kl: float
    tv: float
    hist: Dict[str, int]  # stringify keys for stable CSV/JSON


def cycle_metrics(cycle: Sequence[int], m: int, eps: float = 1e-12) -> CycleMetrics:
    """
    Compute metrics for a cycle at modulus 2^m.

    Defects compare empirical mu_C(j) to p(j)=2^{-j}, using a tail bucket:
      p_tail = sum_{j>J} 2^{-j} = 2^{-J}, with J = max observed t on the cycle.
    """
    L = len(cycle)
    if L == 0:
        raise ValueError("Empty cycle")

    ts = [t_of(r) for r in cycle]
    mean_t = sum(ts) / L
    min_t = min(ts)
    max_t = max(ts)

    J = max_t
    counts = Counter(ts)

    # empirical q_j for 1..J, plus tail (should be 0 with J=max_t)
    q = {j: counts.get(j, 0) / L for j in range(1, J + 1)}
    q_tail = 1.0 - sum(q.values())

    # target p_j, plus tail
    p = {j: 2.0 ** (-j) for j in range(1, J + 1)}
    p_tail = 2.0 ** (-J)

    # chi^2
    chi2 = 0.0
    for j in range(1, J + 1):
        pj = p[j]
        qj = q[j]
        chi2 += (qj - pj) ** 2 / pj
    chi2 += (q_tail - p_tail) ** 2 / p_tail

    # total variation
    tv = 0.0
    for j in range(1, J + 1):
        tv += abs(q[j] - p[j])
    tv += abs(q_tail - p_tail)
    tv *= 0.5

    # KL divergence (skip q=0 terms)
    kl = 0.0
    for j in range(1, J + 1):
        qj = q[j]
        if qj > 0:
            kl += qj * math.log(qj / (p[j] + eps))
    if q_tail > 0:
        kl += q_tail * math.log(q_tail / (p_tail + eps))

    dangerous = mean_t < LOG2_3
    healed = not dangerous

    hist_json = {str(k): int(v) for k, v in sorted(counts.items())}

    return CycleMetrics(
        m=m,
        length=L,
        mean_t=float(mean_t),
        min_t=int(min_t),
        max_t=int(max_t),
        dangerous=bool(dangerous),
        healed=bool(healed),
        chi2=float(chi2),
        kl=float(kl),
        tv=float(tv),
        hist=hist_json,
    )


# -----------------------------
# Lift tree construction + tail stats
# -----------------------------

@dataclass
class CycleNode:
    id: str
    m: int
    cycle: List[int]
    metrics: CycleMetrics


@dataclass
class Edge:
    parent_id: str
    child_id: str
    weight: int
    mu_min: Optional[int]
    mu_max: Optional[int]
    mu_mean: Optional[float]
    mu_median: Optional[float]
    mu_samples: List[int]  # raw tail lengths for full reproducibility


def node_id(m: int, cycle: Tuple[int, ...]) -> str:
    """Readable stable node id based on modulus exponent and canonical cycle."""
    L = len(cycle)
    head = ",".join(map(str, cycle[:3]))
    tail = ",".join(map(str, cycle[-3:])) if L > 3 else ""
    return f"m{m}:L{L}:min{cycle[0]}:{head}:{tail}"


def _median(xs: List[int]) -> Optional[float]:
    if not xs:
        return None
    ys = sorted(xs)
    n = len(ys)
    mid = n // 2
    if n % 2 == 1:
        return float(ys[mid])
    return 0.5 * (ys[mid - 1] + ys[mid])


def direct_lifts_with_tails(parent_cycle: Tuple[int, ...], m_parent: int) -> Dict[Tuple[int, ...], List[int]]:
    """
    Return mapping: child_cycle -> list of tail lengths (mu) for lift seeds that land in that child.

    For each r in parent_cycle, seed r and r+2^m_parent at level m_parent+1,
    run Floyd to obtain (mu, cycle).
    """
    m_child = m_parent + 1
    f_child = lambda r: step_mod_pow2(r, m_child)
    lift_add = 1 << m_parent

    child_to_mus: Dict[Tuple[int, ...], List[int]] = {}

    for r in parent_cycle:
        for seed in (r, r + lift_add):
            mu, _lam, cyc = floyd_cycle_find(f_child, seed)
            cc = canonical_cycle(cyc)
            child_to_mus.setdefault(cc, []).append(int(mu))

    return child_to_mus


def aggregate_edges(edges: List[Edge]) -> List[Edge]:
    """
    Aggregate duplicate edges (same parent_id, child_id) by concatenating mu_samples and summing weight.
    Then recompute mu stats.
    """
    agg: Dict[Tuple[str, str], List[int]] = {}
    for e in edges:
        key = (e.parent_id, e.child_id)
        agg.setdefault(key, []).extend(e.mu_samples)

    out: List[Edge] = []
    for (p, c), mus in agg.items():
        mus2 = list(mus)
        w = len(mus2)
        out.append(
            Edge(
                parent_id=p,
                child_id=c,
                weight=w,
                mu_min=min(mus2) if w else None,
                mu_max=max(mus2) if w else None,
                mu_mean=(sum(mus2) / w) if w else None,
                mu_median=_median(mus2) if w else None,
                mu_samples=sorted(mus2),
            )
        )
    return out


def build_lift_tree(base_cycle: Tuple[int, ...], base_m: int, depth: int) -> Tuple[List[CycleNode], List[Edge]]:
    """
    BFS from the base cycle through direct lifts for 'depth' levels.

    Queue stores (cycle_tuple, m_level) consistently.
    """
    if depth < 0:
        raise ValueError("depth must be >= 0")

    nodes: Dict[str, CycleNode] = {}
    edges: List[Edge] = []

    def ensure_node(m: int, cyc: Tuple[int, ...]) -> CycleNode:
        cid = node_id(m, cyc)
        if cid not in nodes:
            met = cycle_metrics(cyc, m)
            nodes[cid] = CycleNode(
                id=cid,
                m=m,
                cycle=list(cyc),
                metrics=met,
            )
        return nodes[cid]

    # Ensure base exists
    ensure_node(base_m, base_cycle)

    q = deque([(base_cycle, base_m)])          # (cycle, m)
    seen_pairs = {(base_cycle, base_m)}        # same ordering

    while q:
        cyc, m = q.popleft()
        if (m - base_m) >= depth:
            continue

        parent = ensure_node(m, cyc)

        child_map = direct_lifts_with_tails(cyc, m)  # child_cycle -> [mu,...]
        for child_cyc, mus in child_map.items():
            child = ensure_node(m + 1, child_cyc)

            mus2 = list(mus)
            w = len(mus2)
            e = Edge(
                parent_id=parent.id,
                child_id=child.id,
                weight=w,
                mu_min=min(mus2) if w else None,
                mu_max=max(mus2) if w else None,
                mu_mean=(sum(mus2) / w) if w else None,
                mu_median=_median(mus2) if w else None,
                mu_samples=sorted(mus2),
            )
            edges.append(e)

            pair = (child_cyc, m + 1)
            if pair not in seen_pairs:
                seen_pairs.add(pair)
                q.append(pair)

    # Aggregate duplicates within this tree
    edges = aggregate_edges(edges)

    return list(nodes.values()), edges


# -----------------------------
# Export
# -----------------------------

def export_nodes_csv(nodes: List[CycleNode], path: str) -> None:
    """
    Nodes CSV schema intentionally unchanged (so your existing merges keep working):
      id,m,length,mean_t,min_t,max_t,dangerous,healed,chi2,kl,tv,cycle,hist
    """
    fields = [
        "id", "m", "length", "mean_t", "min_t", "max_t",
        "dangerous", "healed", "chi2", "kl", "tv", "cycle", "hist"
    ]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for n in nodes:
            met = n.metrics
            w.writerow({
                "id": n.id,
                "m": n.m,
                "length": met.length,
                "mean_t": met.mean_t,
                "min_t": met.min_t,
                "max_t": met.max_t,
                "dangerous": met.dangerous,
                "healed": met.healed,
                "chi2": met.chi2,
                "kl": met.kl,
                "tv": met.tv,
                "cycle": ",".join(map(str, n.cycle)),
                "hist": json.dumps(met.hist, sort_keys=True),
            })


def export_edges_csv(edges: List[Edge], path: str) -> None:
    """
    Edges CSV schema (NEW columns):
      parent_id,child_id,weight,mu_min,mu_max,mu_mean,mu_median,mu_samples
    """
    fields = ["parent_id", "child_id", "weight", "mu_min", "mu_max", "mu_mean", "mu_median", "mu_samples"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for e in edges:
            w.writerow({
                "parent_id": e.parent_id,
                "child_id": e.child_id,
                "weight": e.weight,
                "mu_min": e.mu_min,
                "mu_max": e.mu_max,
                "mu_mean": e.mu_mean,
                "mu_median": e.mu_median,
                "mu_samples": "|".join(map(str, e.mu_samples)),
            })


def export_tree_json(nodes: List[CycleNode], edges: List[Edge], path: str) -> None:
    payload = {
        "log2_3": LOG2_3,
        "nodes": [
            {
                "id": n.id,
                "m": n.m,
                "cycle": n.cycle,
                "metrics": asdict(n.metrics),
            }
            for n in nodes
        ],
        "edges": [asdict(e) for e in edges],
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)


# -----------------------------
# CLI / Orchestration
# -----------------------------

def parse_cycle_arg(s: str) -> Tuple[int, ...]:
    parts = [p.strip() for p in s.split(",") if p.strip()]
    if not parts:
        raise ValueError("Empty --cycle")
    cyc = tuple(int(p) for p in parts)
    if any((x % 2 == 0) for x in cyc):
        raise ValueError("Cycle residues must be odd")
    return canonical_cycle(cyc)


def summarize_cycles(cycles: List[Tuple[int, ...]], m: int) -> None:
    if not cycles:
        print(f"[m={m}] No cycles found.")
        return
    mets = [cycle_metrics(c, m) for c in cycles]
    dangerous = [x for x in mets if x.dangerous]
    safe = [x for x in mets if not x.dangerous]
    min_mean = min(x.mean_t for x in mets)
    print(f"[m={m}] cycles={len(cycles)} safe={len(safe)} dangerous={len(dangerous)} min_mean_t={min_mean:.6f}")


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lift Tree Explorer for Syracuse dynamics mod 2^m (with tail-length stats).")
    ap.add_argument("--base-m", type=int, required=True, help="Base modulus exponent m (mod 2^m).")
    ap.add_argument("--depth", type=int, default=10, help="Number of lift levels to explore (m+1..m+depth).")
    ap.add_argument("--mode", choices=["cycle", "dangerous", "all"], default="dangerous",
                    help="How to choose base cycles: explicit --cycle, dangerous cycles at base-m, or all cycles at base-m.")
    ap.add_argument("--cycle", type=str, default=None, help="Comma-separated odd residues defining a base cycle.")
    ap.add_argument("--out-prefix", type=str, default="lift_tree", help="Output file prefix.")
    ap.add_argument("--max-base-cycles", type=int, default=50,
                    help="Safety cap on number of base cycles expanded (for mode dangerous/all).")

    args = ap.parse_args(argv)

    base_m = args.base_m
    depth = args.depth
    outp = args.out_prefix

    if base_m < 1:
        print("base-m must be >= 1", file=sys.stderr)
        return 2

    # Select base cycles
    base_cycles: List[Tuple[int, ...]] = []
    if args.mode == "cycle":
        if not args.cycle:
            print("mode=cycle requires --cycle", file=sys.stderr)
            return 2
        base_cycles = [parse_cycle_arg(args.cycle)]
        summarize_cycles(base_cycles, base_m)
    else:
        print(f"Enumerating cycles at m={base_m} (mod 2^{base_m}) ...")
        cycles = enumerate_cycles_pow2(base_m)
        summarize_cycles(cycles, base_m)

        if args.mode == "dangerous":
            base_cycles = [c for c in cycles if cycle_metrics(c, base_m).dangerous]
            print(f"Selected dangerous base cycles: {len(base_cycles)}")
        else:
            base_cycles = cycles
            print(f"Selected all base cycles: {len(base_cycles)}")

        if len(base_cycles) > args.max_base_cycles:
            base_cycles = base_cycles[: args.max_base_cycles]
            print(f"NOTE: capped base cycles to first {len(base_cycles)} via --max-base-cycles.")

        if not base_cycles:
            print("No base cycles selected; nothing to do.")
            return 0

    all_nodes: Dict[str, CycleNode] = {}
    all_edges: List[Edge] = []

    # Build lift trees for each selected base cycle
    for i, bc in enumerate(base_cycles, start=1):
        print(f"\n=== Base cycle {i}/{len(base_cycles)} at m={base_m} ===")
        met0 = cycle_metrics(bc, base_m)
        print(f"len={met0.length} mean_t={met0.mean_t:.6f} dangerous={met0.dangerous} chi2={met0.chi2:.6f} kl={met0.kl:.6f}")

        nodes, edges = build_lift_tree(bc, base_m, depth)

        # Level summary for this tree
        by_level: Dict[int, List[CycleMetrics]] = {}
        for n in nodes:
            by_level.setdefault(n.m, []).append(n.metrics)

        for mm in range(base_m, base_m + depth + 1):
            if mm not in by_level:
                continue
            mets = by_level[mm]
            dcount = sum(1 for x in mets if x.dangerous)
            min_mean = min(x.mean_t for x in mets)
            print(f"  [m={mm}] nodes={len(mets)} dangerous={dcount} min_mean_t={min_mean:.6f}")

        # Merge nodes by id
        for n in nodes:
            all_nodes[n.id] = n

        # Collect edges; we will aggregate globally later
        all_edges.extend(edges)

    # Global edge aggregation across multiple base cycles (so duplicates merge cleanly)
    all_edges = aggregate_edges(all_edges)

    nodes_csv = f"{outp}_nodes.csv"
    edges_csv = f"{outp}_edges.csv"
    tree_json = f"{outp}_tree.json"

    export_nodes_csv(list(all_nodes.values()), nodes_csv)
    export_edges_csv(all_edges, edges_csv)
    export_tree_json(list(all_nodes.values()), all_edges, tree_json)

    print("\n=== Export complete ===")
    print(f"Nodes CSV: {nodes_csv}")
    print(f"Edges CSV: {edges_csv}")
    print(f"Tree JSON: {tree_json}")
    print("NOTE: edges.csv now includes tail-length stats (mu_* and mu_samples).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())