import json
from src.syracuse import step, closure

def census(m):
    M=1<<m
    seen=bytearray(M//2)
    cycles=[]
    for i in range(len(seen)):
        if seen[i]: continue
        path={}; r=2*i+1
        while not seen[r//2] and r not in path:
            s,t=step(r); path[r]=t; r=s%M
        if r in path:
            a=list(path); c=a[a.index(r):]; k=c.index(min(c)); c=c[k:]+c[:k]
            w=[path[x] for x in c]; T=sum(w); q=closure(w)
            cycles.append(dict(m=m,residues=c,word=w,T=T,dangerous=2**T<3**len(w),closure=str(q),wraps=[(step(x)[0]-c[(j+1)%len(c)])//M for j,x in enumerate(c)]))
        for x in path: seen[x//2]=1
    return cycles

def cylinder(w):
    w=tuple(w); closure(w); N=T=0
    for t in w: N=3*N+2**T; T+=t
    return ((2**T-N)*pow(3**len(w),-1,2**(T+1)))%2**(T+1),T+1

if __name__=='__main__':
    import sys
    for m in range(1,int(sys.argv[1])+1):
        print(json.dumps(census(m)))
