"""F5 and G2 controls. Exact transfer computation, then a continuous-time
non-Gaussian model with two channels and a slow UV covariance. These
one-dimensional controls check steps in a proof in four dimensions.
"""
from bench import *
from math import exp,log,expm1,sqrt
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
R=Run('N4-vieta',518690)
# Two independent stationary symmetric sign chains, sampled at integer times.
# The random variable at site t has values +/-1 +/-1/2.  Its p=2 polynomial
# is not constant. One-step correlations are rational and positive.
states=list(product([-1,1],repeat=2))
values=[F(a)+F(b,2) for a,b in states]
@lru_cache(None)
def P(r,n):
    return tuple(tuple((1+r[0]**n*s*u)*(1+r[1]**n*t*v)/4
                   for u,v in states) for s,t in states)
@lru_cache(None)
def expect(r,slots):
    z=tuple(F(1,4) for i in states); t0=None
    for t,p in slots:
        if t0!=None and t!=t0:
            K=P(r,t-t0)
            z=tuple(sum(z[i]*K[i][j] for i in range(4)) for j in range(4))
        z=tuple(a*b**p for a,b in zip(z,values))
        t0=t
    return sum(z)
def witness(r,f,p,L):
    # X=sum f_i xi_i; fixed Y=xi_L**p; R_t=xi_{2t-L}**p.
    def v(i): return ((i,1),)
    def y(i): return ((L,p),)
    def q(i): return ((2*i-L,p),)
    w={k:F(0) for k in ('xx','xy2','aa','bb','xya','xb','xar','yyr')}
    for i,fi in f.items():
        for j,fj in f.items():
            def E(*a):return fi*fj*expect(r,tuple(sorted(sum((v(i),v(j),*a),()))))
            w['xx']+=E()
            w['xy2']+=E(y(i),y(j))
            w['aa']+=sum(E(a,b) for a in [y(i),q(i)] for b in [y(j),q(j)])
            w['bb']+=E(y(i),q(i),y(j),q(j))
            w['xya']+=E(y(i),y(j))+E(y(i),q(j))
            w['xb']+=E(y(j),q(j))
            w['xar']+=E(q(j))
            w['yyr']+=E(q(i),q(j))
    t,u,a,b=[w[k] for k in ['xx','xy2','aa','bb']]
    assert u==w['xya']-w['xb']
    assert w['xya']**2<=u*a and w['xb']**2<=t*b
    assert w['xar']**2<=t*w['yyr']
    bound=(sqrt(a)+sqrt(float(a)+4*sqrt(t*b)))/2
    return [str(k) for k in w.values()]+[sqrt(u),bound,sqrt(u)/bound]
def harmonic(r,L,p,v,h,b):
    # Exact covariance of a real translated product H(t), u=h.
    terms=[]
    for t in (0,h):
        e=[(t,1)]
        for m in [L+v,-L-v]:
            e.append((t+m,p))
        terms.append(e)
    z=F(0)
    for m in product([0,1],repeat=4):
        if b==0 and sum(m)<4:continue
        slots=tuple(sorted([terms[d][0] for d in range(2)]+
                   [terms[j//2][1+j%2] for j in range(4) if m[j]]))
        z+=b**(4-sum(m))*expect(r,slots)
    return z
fi=[{t:int(x) for t,x in zip(range(-2,3),v)} for v in
     [(1,1,1,1,1),(1,-1,1,-1,1),(1,0,-2,0,1),(1,-4,6,-4,1),(3,2,-1,-1,2)]]
T=[];H=[]
for a,b in [(F(1,3),F(2,3)),(F(3,4),F(5,6)),(F(10,11),F(20,21))]:
    r=(a,b)
    for L,p in product([18,30],[1,2]):
        for j,f in enumerate(fi):
            T.append([str(a),str(b),L,p,j,*witness(r,f,p,L)])
        for v,x in product([-2,0,2],[-1,0,1]):
            kernels=[harmonic(r,L,p,v,h,x) for h in range(13)]
            assert min(kernels)>=0
            # normalized Young inequality on [-2,2] vs fixed [-6,6] average
            # whose overlap on all h in [-4,4] is at least 9.
            left=kernels[0]+2*sum(kernels[1:5])
            right=(13*kernels[0]+2*sum((13-j)*kernels[j] for j in range(1,13)))/9
            H.append([str(a),str(b),L,p,v,x,str(left),str(right),float(left/right),
                     min(map(float,kernels)),*map(float,kernels)])
R.save('identity','u v L p profile xx xy2 aa bb xya xb xar yyr norm upper ratio',T)
R.save('kernel','u v L p offset bias mass upper ratio min '+' '.join('k%d'%i for i in range(13)),H)
R.metric('vieta_ratio',max(x[-1] for x in T))
R.metric('young_ratio',max(x[8] for x in H))
R.check('vieta_transfer',len(T)==60 and all(0<e[-1]<=1 for e in T))
R.check('mark_transfer',len(H)==108 and all(e[8]<=1 and e[9]>=0 for e in H))

# Independent continuous time processes Xi=telegraph sign+Li, i=0,1.
# Li are independent, KL d lambda/log(lambda)^2 for lambda>=e^2.
# The integral of the covariance over [-r,r] is
# (1/2) int_1^inf (1-exp(-r*exp(x))) dx/x^2.
def area(r):
    L=-log(r);t=L+5
    a=.5*(quad(lambda x:-expm1(-exp(x-L))/x**2,1,t,points=[L] if L>1 else [],
                epsabs=4e-15,epsrel=2e-13)[0]+1/t)
    # Integrate by parts and put y=exp(x-L).
    b=.5*(-expm1(-r*exp(1))+quad(lambda y:exp(-y)/(L+log(y)),r*exp(1),60,
                points=[1] if r*exp(1)<1 else [],epsabs=4e-15,epsrel=2e-13)[0])
    return a,b
def geom(r,c):
    d=abs(2*c)
    def zz(x):
        lo,hi=sorted([abs(d-x),d+x])
        return quad(lambda v:exp(-max(abs(v-x),min(d,x+v))),0,1,
                    points=[a for a in [lo,hi,x] if 0<a<1],epsabs=3e-14)[0]
    direct=4*r*quad(lambda t:zz(t*r),0,1,points=[v/r for v in (d,1-d,d-1) if 0<v<r],
                epsabs=3e-14,epsrel=3e-13)[0]
    # Opposite integration order. Complement of the intersection has
    # length t+u-2*overlap. Evaluate via conditional two-state transitions.
    def tran(u):
        def value(v):
            t=v*r
            x=sorted([-t,t,2*c-u,2*c+u])
            return exp(-.5*(x[3]-x[2]+x[1]-x[0]))
        return quad(value,0,1,points=[a/r for a in [abs(d-u),d+u,u] if 0<a<r],
                    epsabs=3e-14)[0]
    flip=4*r*quad(tran,0,1,points=[v for v in [d,r,d+r,d-r,r-d] if 0<v<1],
                      epsabs=5e-14,epsrel=3e-12)[0]
    return direct,flip
T=[];G=[];b1=area(1)[0];a1=-2*expm1(-1)
for j in [1,2,3,4,6,8,12,16,24,32,40,48]:
    r=2.**(-j);a,b=area(r)
    T.append([j,r,a,b,abs(a-b)/a])
    for c in [0.,.01,.1,.23,.45,.5,.7]:
        z,w=geom(r,c)
        q=z+a*(a1+b1)-2*expm1(-r)*b1
        if c==0:q0=q;z0=z
        G.append([j,r,c,z,w,abs(z-w)/z,q,abs(z-z0),16*r*abs(c),2*j*log(2)*q/(a1+b1)])
R.save('slow','j r area other error',T)
R.save('centers','j r c integral sort error sum diff upper scaled',G)
R.metric('area_error',max(e[-1] for e in T))
R.metric('center_error',max(e[5] for e in G))
R.metric('last_scaled',G[-1][-1])
R.check('two_areas',max(e[-1] for e in T)<1e-11)
R.check('two_orders',max(e[5] for e in G)<1e-11)
R.check('center_bound',all(e[7]<=e[8]+1e-15 for e in G))
R.done()
