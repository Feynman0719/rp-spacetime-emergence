"""Integer-only sign certificate for the eight transverse tests. Python standard library."""
from fractions import Fraction as F
from math import comb
import json,sys
from pathlib import Path
S=10**184
OUT=10**148
GUARD=S//OUT
def ceildiv(a,b):return -(-a//b)
class I:
    # exact midpoint and upper error, both integer multiples of 1/S
    def __init__(self,m,e=0):
        self.m=m;self.e=e
        assert type(m)==int and type(e)==int and e>=0
    def __add__(x,y):
        if not isinstance(y,I):y=rat(y)
        return I(x.m+y.m,x.e+y.e)
    __radd__=__add__
    def __neg__(x):return I(-x.m,x.e)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        if isinstance(y,int):return I(y*x.m,abs(y)*x.e)
        if isinstance(y,F):return (x*y.numerator)/y.denominator
        assert isinstance(y,I)
        b=abs(x.m)*y.e+abs(y.m)*x.e+x.e*y.e
        return I(x.m*y.m//S,1+ceildiv(b,S))
    __rmul__=__mul__
    def __truediv__(x,y):
        assert type(y)==int and y>0
        return I(x.m//y,1+ceildiv(x.e,y))
    def pad(x,power):return I(x.m,x.e+S//10**power)
def rat(x):
    x=F(x)
    return I(x.numerator*S//x.denominator,1)
def logpos(x):
    t=(x-1)/(x+1)
    assert 0<=t<=F(1,3)
    # 174 terms of 2 atanh(t)
    return (sum((rat(t**j)/j for j in range(1,348,2)),I(0))*2).pad(160)
ln2=logpos(F(2))
N=558
weights=[(-1)**m*sum(comb(j,m)*2**(N-j-1) for j in range(m,N)) for m in range(N)]
assert sum(abs(w) for w in weights)==N*2**(N-1)
def zeta(k):
    # Euler acceleration of the eta series. Every exact forward difference is in [0,1].
    s=sum(w*(S//(m+1)**k) for m,w in enumerate(weights))
    eta=I(s//(2**N),N//2+1+ceildiv(S,2**N))
    return eta*F(2**(k-1),2**(k-1)-1)
zetas=[(k,zeta(k)) for k in range(2,161)]
def g0(a):
    # gamma(3-2a)/(2^(2-2a) gamma(2-a)^2)
    t=ln2*(2*a)
    for k,u in zetas:t=t+u*((2**k-2)*a**k/k)
    t=t.pad(160) # zeta(k)<2, 2a<=1/10
    assert t.m-t.e>=0 and t.m+t.e<S//5
    out=I(S)
    for j in range(128,0,-1):out=out*t/j+1
    return out.pad(160)*((2-2*a)*(1-2*a)/(4*(1-a)**2))
def coeffs(r,n):
    a=1/(20*r);A=(1+1/r)/2;B=(1+r)/2;b=(r-1)/(r+1)
    assert 1<r<=F(7,5) and b<=F(1,6)
    M=2*n-1;J=218
    def ell(k):return ln2*2 if not k else rat(F((-1)**abs(k),abs(k)))
    R=[rat(F(1,2)),rat(F(1,4))]+[I(0)]*(M+J-1)
    L=[(ell(i-1)+ell(i)*2+ell(i+1))/4 for i in range(len(R))]
    g=g0(a);p=[g]
    for j in range(1,M+1):p.append(p[-1]*((2-a-j)/(1-a+j)))
    X=[p[i]-R[i]-L[i]*a for i in range(M+1)]
    def update(x):return [(x[i]*2-x[abs(i-2)]-x[i+2])/4 for i in range(len(x)-2)]
    coef=lambda j:(-1)**j*(2*j+1)
    lb=logpos(B)
    for j in range(0,J+1,2):
        c=coef(j)
        d=-sum(F(coef(j-k),k) for k in range(1,j+1))
        s=rat(b**j/A)+(lb*c+d)*(b**j*a*B/A**2)
        t=b**j*c*a*B/A**2
        for k in range(1,M+1):X[k]=X[k]+R[k]*s+L[k]*t
        R,L=update(R),update(L)
    # for degree l>=219: bound 1000(l+1)^2 b^l, successive ratio < 1/2
    assert 2000*(J+2)**2*10**160<6**(J+1)
    return [u.pad(160) for u in X]
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('witnesses.json')
data=json.loads(path.read_text())
assert len(data)==8
for j,row in enumerate(data):
    r=F(row['r']);v=row['vector'];n=len(v)
    assert r==1+F(2,5*2**j) and all(type(x)==int for x in v)
    X=coeffs(r,n)
    Q=sum((X[1+i+l]*(v[i]*v[l]) for i in range(n) for l in range(n)),I(0))/sum(x*x for x in v)
    lo=(Q.m-Q.e)//GUARD
    hi=ceildiv(Q.m+Q.e,GUARD)
    assert lo*GUARD<=Q.m-Q.e<=Q.m+Q.e<=hi*GUARD<0
    if r==F(41,40):
        assert F('-4.598372e-14')<=F(lo,OUT) and F(hi,OUT)<=F('-4.598371e-14')
    print('PASS r',r,'N',n,'Rayleigh interval [',lo,',',hi,'] x 10^-148')
print('VERIFIED by integer interval arithmetic: 8 strictly negative trials')
