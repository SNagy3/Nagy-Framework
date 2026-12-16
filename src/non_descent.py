"""Exact non-descent cylinders for positive odd starts >= lower."""
from fractions import Fraction

def levels(depth, lower=3):
    if lower<3: raise ValueError("lower must be >=3")
    states=[(1,1,0,None,())]
    for _ in range(depth):
        nxt=[]
        for A,B,N,U,w in states:
            C=3*N+B; a=3*A; b=2*B; t=1
            while b*lower<=a*lower+C:
                u=U
                if b>a:
                    v=C//(b-a); u=v if u is None else min(u,v)
                q=2*b; r=(b-C)*pow(a,-1,q)%q
                first=r+max(0,(lower-r+q-1)//q)*q
                if u is None or first<=u:
                    nxt.append((a,b,C,u,w+(t,)))
                b*=2;t+=1
        states=nxt
        yield states

def verify(depth=8):
    for j,states in enumerate(levels(depth),1):
        for A,B,N,U,w in states:
            q=2*B;r=(B-N)*pow(A,-1,q)%q
            n=r+max(0,(3-r+q-1)//q)*q
            assert U is None or n<=U
            x=n
            for t in w:
                y=3*x+1;assert y%(2**(t+1))==2**t
                x=y//2**t;assert x>=n
        print(j,len(states),sum(s[3] is None for s in states),sum((Fraction(1,s[1]) for s in states if s[3] is None),Fraction()))
if __name__=='__main__':verify()
