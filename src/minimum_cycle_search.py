"""Exhaustive minimum-rotated positive primitive cycle search."""
def search(L):
    if L<2: raise ValueError("L must be >=2")
    A=3**L
    for T in range(A.bit_length(),(10**L//A).bit_length()):
        D=2**T-A
        def walk(j,P,N,w):
            if j==L:
                if P==T: yield N,w,N%D==0
                return
            for t in range(1,T-P-(L-j-1)+1):
                if (j==0 and t!=1) or (j==L-1 and t<2): continue
                p=P+t;c=3*N+2**P
                if j+1<L and (2**p-3**(j+1))*3>=c: continue
                yield from walk(j+1,p,c,w+(t,))
        for N,w,closed in walk(0,0,0,()):
            yield T,N,w,closed

if __name__=="__main__":
    for L in range(2,13):
        count=hits=0
        for T,N,w,closed in search(L):
            count+=1;hits+=closed
        print(L,count,hits)
