from src.syracuse import closure

def word_cylinder(word):
    """Return residue and exponent of exact valuation-word cylinder."""
    word=tuple(word)
    closure(word)
    N,T=0,0
    for t in word:
        N=3*N+(1<<T)
        T+=t
    modulus=1<<(T+1)
    return ((1<<T)-N)*pow(3**len(word),-1,modulus)%modulus,T+1

def image_cylinder(r,m,t):
    if m<1 or not 0<r<1<<m or r%2==0 or not 1<=t<m:
        raise ValueError("invalid or unresolved cylinder")
    a=3*r+1
    if a%(1<<(t+1)) != 1<<t:
        raise ValueError("incompatible valuation")
    return (a>>t)%(1<<(m-t)),m-t
