#!/usr/bin/env python3
import math, json, argparse
from typing import List, Dict

def v2(x: int) -> int:
    c = 0
    while x % 2 == 0:
        x //= 2
        c += 1
    return c

def t_value(n: int) -> int:
    assert n % 2 == 1 and n > 0
    return v2(3*n + 1)

def next_odd(n: int) -> int:
    t = t_value(n)
    return (3*n + 1) // (2**t)

def compute_K_exact(t_sequence: List[int]) -> int:
    L = len(t_sequence)
    S = 0
    K = 0
    for k,t in enumerate(t_sequence):
        K += (3**(L-1-k)) * (2**S)
        S += t
    return K

def closure_check(t_sequence: List[int]) -> Dict:
    L = len(t_sequence)
    T = sum(t_sequence)
    D = (2**T) - (3**L)
    ratio = (2**T) / (3**L)
    logdiff = T - L*math.log2(3)
    res = {"L": L, "T": T, "denominator": D, "ratio": ratio, "logdiff": logdiff}
    if D <= 0:
        res["status"] = "impossible_ratio"
        return res
    K = compute_K_exact(t_sequence)
    res["K"] = K
    if K % D != 0:
        res["status"] = "impossible_divisibility"
        return res
    n = K // D
    res["n_candidate"] = n
    if n % 2 == 0 or n <= 0:
        res["status"] = "candidate_not_odd_positive"
        return res
    seq = []
    x = n
    ok = True
    for t_req in t_sequence:
        t_act = t_value(x)
        seq.append(t_act)
        if t_act != t_req:
            ok = False
            break
        x = next_odd(x)
    if ok and x == n:
        res["status"] = "cycle_found"
        res["cycle_type"] = "trivial" if n == 1 else "nontrivial"
        res["verified_t_seq"] = seq
        return res
    else:
        res["status"] = "verification_failed"
        res["verified_t_seq"] = seq
        res["x_end"] = x
        return res

def invert_mod_pow2(a: int, k: int) -> int:
    m = 1 << (k if k>0 else 1)
    return pow(a, -1, m)

def crt_valuation_constraints(t_sequence: List[int]) -> Dict:
    L = len(t_sequence)
    alpha = 1
    beta = 0
    q = 0
    have = False
    r = 0
    mexp = 0
    history = []
    for idx, t in enumerate(t_sequence, start=1):
        kexp = q + t
        A = 3 * alpha
        B_full = 3 * beta + (1 << q)
        invA = invert_mod_pow2(A, kexp)
        base = ((-B_full) * invA) % (1 << (kexp if kexp>0 else 1))
        s0 = base
        s1 = base + (1 << kexp) if kexp >= 1 else base
        def good(s):
            Numer = A*s + B_full
            return ((Numer >> kexp) & 1) == 1
        chosen = s0 if good(s0) else s1
        chosen_modexp = kexp + 1
        if not have:
            r = chosen % (1 << chosen_modexp)
            mexp = chosen_modexp
            have = True
        else:
            minexp = min(mexp, chosen_modexp)
            if (r % (1<<minexp)) != (chosen % (1<<minexp)):
                return {
                    "status": "crt_inconsistent",
                    "step": idx,
                    "conflict_mod_power": minexp
                }
            if chosen_modexp >= mexp:
                r = chosen % (1<<chosen_modexp)
                mexp = chosen_modexp
        history.append({
            "i": idx, "alpha": alpha, "beta": beta, "q": q,
            "kexp": kexp, "A": A, "B": B_full,
            "residue_mod_2^k": base, "chosen_lift_mod_2^(k+1)": chosen
        })
        alpha = 3 * alpha
        beta = 3 * beta + (1 << q)
        q += t
    return {"status": "crt_feasible", "n1_congruence": (r, mexp), "history": history}

def eps_equidistribution_report(t_sequence: List[int], eps: float = 0.05) -> Dict:
    L = len(t_sequence)
    counts = {}
    for t in t_sequence:
        counts[t] = counts.get(t, 0) + 1
    J = max(t_sequence) if L>0 else 0
    total_dev = 0.0
    rows = []
    if J>0:
        denom = 1 - 2**(-J)
        for j in range(1, J+1):
            empirical = counts.get(j,0)/L
            theo = (2**(-j))/denom
            dev = abs(empirical - theo)
            rows.append((j, empirical, theo, dev))
            total_dev += dev
    ok = total_dev <= eps
    return {"L": L, "J": J, "eps": eps, "total_deviation": total_dev, "ok": ok, "rows": rows}

def analyze(t_sequence: List[int], eps: float = 0.05) -> Dict:
    out = {"t_sequence": t_sequence, "avg_t": sum(t_sequence)/max(1,len(t_sequence))}
    # CRT layer
    crt = crt_valuation_constraints(t_sequence)
    out["crt"] = crt
    # Closure identity layer
    clo = closure_check(t_sequence)
    out["closure"] = clo
    # eps-equidistribution (diagnostic only)
    out["eps_equidist"] = eps_equidistribution_report(t_sequence, eps)
    return out

def main():
    ap = argparse.ArgumentParser(description="Final theorem6 solver with CRT + closure + ε-equidistribution")
    ap.add_argument("--seq", nargs="+", type=int, help="t-sequence, e.g. --seq 1 1 1 2")
    ap.add_argument("--eps", type=float, default=0.05, help="epsilon for equidistribution report")
    ap.add_argument("--demo", action="store_true", help="run built-in demos if no --seq is given")
    args = ap.parse_args()
    if args.seq:
        result = analyze(args.seq, eps=args.eps)
        print(json.dumps(result, indent=2))
    else:
        demos = [
            [1,1,1,2],
            [1,1,1,1,1,3],
            [2,2,2,2],
            [1,1,1,1,1,1,1,1,1,4]
        ]
        for s in demos:
            print("=== Demo:", s, "===")
            print(json.dumps(analyze(s, eps=args.eps), indent=2))

if __name__ == "__main__":
    main()
