"""One compact cyclic smearing and a 1D heavy-tailed reversible positive control.
Translation inverse tests are on Fourier multipliers, not a fit for an interacting 4D law.
"""
from bench import *
from scipy.special import roots_legendre
from math import pi,log,exp,sqrt,e
from scipy.optimize import brentq
R=Run('N4-cyclic',614429)
mp.mp.dps=60
# 1D heavy-tailed lifetime process. The amplitude at a jump is a fresh
# symmetric sign times Z*log(e+Z), Z exponential with mean 1.
def normY(p,panels):
    # Saddle in the rescaled original exponential variate, then log-sum-exp.
    y=brentq(lambda x:1/x+1/((x+e)*log(x+e))-1/p,p,2*p)
    m=p*log(y*log(e+y))-y
    def f(t):
        z=y+sqrt(p)*t
        if z<=0:return 0.
        return exp(p*log(z*log(e+z))-z-m)
    # No tail omission in the first method. The second uses finite panels.
    lhs=-y/sqrt(p)
    if panels:
        z,w=roots_legendre(56)
        b=[max(lhs,-26)]
        b.extend(x for x in (-16,-12,-8,-4,-2,-1,0,1,2,4,8,12,16,26,42,60,90) if x>b[0])
        s=sum((r-l)/2*sum(float(q)*f(l+(r-l)*(a+1)/2) for a,q in zip(z,w))
                  for l,r in zip(b,b[1:]))
    else:
        def den(t):return f(t)
        # Split the negative axis so the center remains visible for high powers.
        limits=sorted(x for x in [lhs,-24,-12,-6,-3,-1,0,1,3,6,12,24,float('inf')] if x>=lhs)
        s=sum(quad(den,l,r,epsabs=3.e-12,epsrel=5.e-11,limit=150)[0] for l,r in zip(limits,limits[1:]) if r>l)
    return exp((m+log(s*sqrt(p)))/p)
mom=[];nj=exp(-1)-exp(-2)
for j in range(1,19):
    p=2**j;a=normY(p,False);b=normY(p,True)
    mom.append([j,p,a,b,abs(b/a-1),p*log(e+p)/e,p*(log(e+p)+4),a*nj**(1/p),a/(p*log(p)),p/a])
R.save('moments','j p norm mesh rel lower upper smeared_lower ratio dyadic',mom)
R.check('two_moment_methods',R.metric('max_moment',max(x[4] for x in mom))<5e-12)
R.check('analytic_bounds',all(x[5]<=x[2]<=x[6] for x in mom))
R.check('lower_bracket_event',all(0<x[7]<x[2] for x in mom))
b2=mom[0][2]**2;b4=mom[1][2]**4
R.check('fourth_cumulant',R.metric('k4',b4-3*b2**2)>0)
R.metric('variance',b2)
rows=[]
for m in range(11):
    p=2.**m
    exact=b2*np.log1p(3/(1+p*p))
    integ=quad(lambda x:2*x*b2/(p*p+x*x),1.,2.,epsabs=1.e-15,epsrel=1.e-13)[0]
    t=1/p
    a=quad(lambda x:exp(-x*t)*b2,1,2,epsabs=1e-13)[0]
    c=b2*exp(-t)*(-np.expm1(-t))/t
    rows.append([m,p,exact,integ,a,c,max(abs(a/c-1),abs(exact/integ-1))])
R.save('spectral','j momentum log kernel time exact maxerr',rows)
R.check('kl',max(r[-1] for r in rows)<2e-14)
# m_a(xi) Fourier transform of e^(-t) on (0,a), normalized.
def symbol(a,p):
    d=1+1j*p
    return np.expm1(-a*d)/(d*np.expm1(-a))
def test1(p,a):
    z,w=roots_legendre(60)
    u=a*(1+z)/2
    return np.sum(w*np.exp(-(1+1j*p)*u))*(a/2)/(-np.expm1(-a))
def inv(p,j,raw=True):
    dh=4.**(-j)
    d=1+1j*p
    diff=1-np.expm1(-1j*dh*p)/dh
    z=np.ones(p.shape,dtype=complex)
    for k in range(1,58):
        a=2.**(-k)
        if k>j or raw:z*=symbol(a,p)
        if k<=j:
            L=3*j*2**k
            if raw:z*=diff*np.expm1(-a)*np.expm1(-L*a*d)/(-np.expm1(-a*d))
            else:z*=diff/d*(-np.expm1(-L*a*d))
    return np.prod(z,axis=1)
def test2(q,k,j):
    a=mp.mpf(2)**(-k);u=1+1j*mp.mpf(str(q))
    stop=3*j*2**k
    x=mp.exp(-a*u)
    c=mp.mpc(1)
    for _ in range(stop-1):c=1+x*c
    return complex(c)
# q order: sign-flipped to point along a direction not leaving D_n.
def norm1(q):return np.max(np.abs(q))
Q=np.vstack([np.zeros((1,4)),np.eye(4)*8,np.full((1,4),8.),R.rng.uniform(-8,8,size=(42,4))])
t=[];p0=[]
for i,n in enumerate(directions()['fin']):
    s=np.where(n<0,-1,1)
    q=Q*s
    for k in range(4):p0.append([i,k,s[k],n[k]*s[k]])
    for j in (1,2,3,4,5,6,8,10,12,16,20,24):
        A=inv(q,j);B=inv(q,j,False)
        # elementary product bound evaluated with log1p
        x=2.**(-j)
        b=np.expm1(4*j*np.log1p(32*x*x)+4*j*np.log1p(exp(-3*j))+32*x)
        l1=4*j*(np.log10(1+2*4.**j)+np.log1p(-exp(-3*j))/log(10))
        t.append([i,j,norm1(A-1),norm1(B-1),norm1(B-A),b,l1])
R.save('inverse','normal j raw simplified disagreement upper log10_l1',t)
R.save('support','normal axis sign projection',p0)
R.save('probes','index t x y z',[[k,*v] for k,v in enumerate(Q)])
R.check('positive_shifts',min(p[-1] for p in p0)>=0)
R.check('identity',R.metric('max_inverse',max(z[4] for z in t))<8e-13)
R.check('analytic_bound',all(z[2]<=z[5] for z in t))
R.check('tends_to_identity',max(z[2] for z in t if z[1]==24)<2e-6)
quadrows=[]
for p in [0.,1.,-3.,8.]:
    for j in range(1,7):
        for k in [1,j]:
            a=2.**-k
            sr=test1(p,a);sy=symbol(a,p)
            diff=test2(p,k,j)
            direct=np.expm1(-3*j*(1+1j*p))/np.expm1(-a*(1+1j*p))
            quadrows.append([p,j,k,abs(sy-sr),abs(diff/direct-1)])
R.save('direct','p j k transform series',quadrows)
R.check('direct_recursion',max(y for z in quadrows for y in z[3:])<2.e-14)
# Wrong exponential tilt. On R+ the L2 mode exp(-t+2pi i t/a)
# annihilates all forward translates of exp(t)1_(0,a).
controls=[]
z,w=roots_legendre(66)
for a in [.5,.25,.125]:
    u=(z+1)*a/2
    for y in [0.,.1,.6,2.]:
        vals=[]
        for s in [1,-1]:
            v=np.sum(w*np.exp(s*u+(-1+2j*pi/a)*(u+y)))/np.sum(w*np.exp(s*u))
            vals.append(float(abs(v)))
        controls.append([a,y,*vals])
R.save('tilt','a origin wrong right',controls)
R.check('wrong_support_inverse_fails',max(x[2] for x in controls)<1.e-13<min(x[3] for x in controls))
R.done()
