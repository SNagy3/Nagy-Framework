from itertools import product
from src.syracuse import step

def weights(t,k):
    N=W=P=0
    for a,b in zip(t,k):
        N=3*N+2**P; P+=a; W=3*W+2**P*b
    return N,W

def patterns(K):
    for L in range(1,K+1):
        maxT=(3**L-1).bit_length()-1
        alphabet=((1,0),(1,1))+tuple((t,0) for t in range(2,maxT-L+2))
        for p in product(alphabet,repeat=L):
            t,k=zip(*p)
            if 2**sum(t)>=3**L or not any(k) or p!=min(p[i:]+p[:i] for i in range(L)): continue
            if any(L%d==0 and p==p[:d]*(L//d) for d in range(1,L)): continue
            yield t,k

def classify(t,k):
    D=3**len(t)-2**sum(t)
    nw=[weights(t[i:]+t[:i],k[i:]+k[:i]) for i in range(len(t))]
    if any(not 0<W<=D for N,W in nw) or len(set(nw))!=len(t): return None
    h=1+max(t); Q=2**h
    for (N,W),a in zip(nw,t):
        r=-N*pow(D,-1,Q)%Q
        if r%2!=1 or (3*r+1)%2**(a+1)!=2**a:return None
    h=max(h,2,max(N for N,W in nw).bit_length()+1)
    residues=[]; x=1%D; j=0
    while True:
        if all((x*W-N)%D==0 for N,W in nw):residues.append(j)
        x=2*x%D;j+=1
        if x==1%D:break
    if not residues:return None
    for a in residues:
        m=h+(a-h)%j; M=2**m
        rr=[(M*W-N)//D for N,W in nw]
        assert len(set(rr))==len(t)
        for i,r in enumerate(rr):
            s,v=step(r);assert 0<r<M and v==t[i] and s==rr[(i+1)%len(t)]+M*k[i]
    return dict(t=t,k=k,D=D,period=j,classes=residues,threshold=h)

if __name__=='__main__':
    import json
    print(json.dumps([r for t,k in patterns(6) if (r:=classify(t,k))],indent=2))
