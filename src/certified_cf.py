from fractions import Fraction as F

def log_bounds(x, terms):
    z=F(x-1,x+1)
    s=2*sum((z**(2*k+1)/(2*k+1) for k in range(terms)),F(0))
    return s,s+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))

def coefficients(depth=20,terms=128):
    a,b=log_bounds(3,terms); c,d=log_bounds(2,terms)
    lo,hi=a/d,b/c
    out=[]
    for _ in range(depth):
        k=lo.numerator//lo.denominator
        if k!=hi.numerator//hi.denominator or lo==k: break
        out.append(k); lo,hi=1/(hi-k),1/(lo-k)
    return out

if __name__=='__main__': print(coefficients())
