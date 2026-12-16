#!/usr/bin/env python3
import math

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

def compute_K_exact(t_sequence):
    L = len(t_sequence)
    S = 0
    K = 0
    for k, t in enumerate(t_sequence):
        K += (3**(L-1-k)) * (2**S)
        S += t
    return K

def closure_check(t_sequence):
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

def main():
    import argparse, json
    ap = argparse.ArgumentParser(description="Exact closure test for Collatz odd-step cycles via t-sequences.")
    ap.add_argument("--seq", nargs="+", type=int, help="t-sequence, e.g. --seq 1 1 1 2", required=True)
    args = ap.parse_args()
    res = closure_check(args.seq)
    print(json.dumps(res, indent=2))

if __name__ == "__main__":
    main()
