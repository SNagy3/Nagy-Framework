import argparse
import json
from src.syracuse import step

def census(m):
    if m < 1:
        raise ValueError("positive exponent required")
    modulus = 1 << m
    seen = bytearray(modulus//2)
    cycles = []
    for i in range(len(seen)):
        if seen[i]:
            continue
        path = {}
        r = 2*i+1
        while not seen[r//2] and r not in path:
            s,t = step(r)
            path[r] = t
            r = s % modulus
        if r in path:
            a = list(path)
            c = a[a.index(r):]
            T = sum(path[x] for x in c)
            cycles.append(dict(minimum=min(c),length=len(c),T=T,dangerous=(1<<T)<3**len(c)))
        for x in path:
            seen[x//2] = 1
    return sorted(cycles,key=lambda c:c["minimum"])

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--max-m",type=int,default=22)
    args=p.parse_args()
    for m in range(1,args.max_m+1):
        print(json.dumps(dict(m=m,cycles=census(m))))
