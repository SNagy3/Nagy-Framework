"""Independent finite arithmetic certificates for the density theorem."""
from fractions import Fraction
from math import gcd
ROWS=[
(179,178,71,(1,1,1,1,2),(0,0,0,1,0),[(211,48),(227,72),(251,108),(287,162),(341,64)]),
(179,178,142,(1,1,1,1,2),(0,0,1,0,0),[(211,72),(227,108),(251,162),(287,64),(341,96)]),
(179,178,35,(1,1,2,1,1),(0,0,0,0,1),[(251,64),(287,96),(341,144),(211,108),(227,162)]),
(601,25,12,(1,1,1,1,1,2),(0,0,1,0,0,0),[(665,216),(697,324),(745,486),(817,128),(925,192),(1087,288)])]
def verify():
    for D,p,a,t,k,nw in ROWS:
        assert D==3**len(t)-2**sum(t)>0 and D%2
        assert pow(2,p,D)==1
        assert len({W for N,W in nw})==len(t)
        for i,(N,W) in enumerate(nw):
            n,w=nw[(i+1)%len(t)]
            assert N>0 and N%2 and 0<W<D
            assert (pow(2,a,D)*W-N)%D==0
            assert 3*W==2**t[i]*(w+D*k[i])
            assert 3*N-D==2**t[i]*n
    assert gcd(178,25)==1
    assert Fraction(3,178)+Fraction(1,25)-Fraction(3,4450)==Fraction(5,89)
if __name__=="__main__":
    verify()
    print("Four symbolic certificates verified.")
