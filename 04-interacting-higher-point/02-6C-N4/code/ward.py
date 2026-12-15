"""Cross-checks for theorem C: angular interpolation and two time cutoffs.
No claims of probabilistic existence for formal angular polynomials.
Frequencies and moment estimates are in Euclidean units.
"""
from bench import *
from scipy.special import gamma,kv,roots_legendre
from fractions import Fraction as F
from math import pi,log,exp,comb,sqrt,factorial,expm1,fsum
from functools import lru_cache
import sympy as sy
R=Run('N4-ward',614429)
# Real rational interpolation of Q_j(L)=i^j P_j(iL).
@lru_cache(None)
def rat(j):
    # L=-j+2a. i^j *(-i)^L = (-1)^(j-a)
    x=sy.Symbol('x')
    pol=sy.Poly(sy.interpolate([(2*a-j,(-1)**(j-a)) for a in range(j+1)],x),x)
    return [F(pol.nth(k)) for k in range(j+1)]
interp=[];poly=[]
for j in range(21):
    P=rat(j)
    for k,v in enumerate(P):poly.append([j,k,str(v)])
    for a in range(j+1):
        L=2*a-j
        y=sum(t*L**k for k,t in enumerate(P))
        interp.append([j,a,L,str(y),(-1)**(j-a)])
R.save('coefficients','order power exact',poly)
R.save('interpolate','order a frequency value expected',interp)
R.check('interpolation',all(F(t[-2])==t[-1] for t in interp))
# Exact round trip using the adjoint angular operator after T=r*t.
# Translate z=t*r+i*x to z=t*r+X with X=i*x. L=i*(X*d_t/r+r*t*d_X).
# In Gaussian pairing the measure is exp(-(t^2+x^2)/2) dt dx/(2pi).
def pair(a,b):
    if a%2 or b%2:return 0
    return ((-1)**(b//2)*factorial(a)*factorial(b)
        // (2**((a+b)//2)*factorial(a//2)*factorial(b//2)))
def Astar(p,r,weight):
    # r*(iM+L)/i on the test INCLUDING the Gaussian weight.
    ans={}
    def add(a,b,v):
        if v:ans[(a,b)]=ans.get((a,b),0)+v
    for (a,b),v in p.items():
        add(a,b,weight*r*v)
        add(a-1,b+1,a*v)
        add(a+1,b-1,r*r*b*v)
        add(a+1,b+1,(r*r-1)*v)
    return ans
def integrate(p,r,ell):
    # (r*t+X)^ell, optionally with one t from the odd test.
    return sum(co*comb(ell,k)*r**k*pair(a+k,b+ell-k) for k in range(ell+1)
               for (a,b),co in p.items())
adjoint=[]
for j in range(9):
 for a in range(j+1):
    h=2*a-j;M=8;ell=M-h
    for r in (F(1,2),F(1,8),F(1,64)):
        p={(j%2,0):F(1)}
        want=r**j*integrate(p,r,ell)
        got=F(0)
        for l,v in enumerate(rat(j)):
            # i^h i^{-j}=(-1)^(j-a) from the central x derivative.
            got+=(-1)**(j-a)*v*r**(j-l)*integrate(p,r,ell)
            p=Astar(p,r,M)
        adjoint.append([j,a,ell,str(r),str(want),str(got),str(got-want)])
R.save('adjoint','order a ell scale direct moved difference',adjoint)
R.check('scaled_adjoint',all(F(z[-1])==0 and F(z[-3])!=0 for z in adjoint))
# Check simultaneous phases and the powers in (1.94).
powers=[]
for m in range(8,81,8):
 for a in range(m//4):
    for b in [0,1,3,6,10,18,45]:
        l=m-2*a+2*b
        exponent=8+2*(a+b)-l
        powers.append([m,a,b,l,exponent,4-exponent])
R.save('powers','M a b ell exponent gap',powers)
R.check('jet_lower',all(0<=z[-1] and z[3]>0 and z[4]==8+4*z[1]-z[0] for z in powers))
# Continuous KL law multiplier (p^2+1)^(-z). At spatial momentum zero
# the exact temporal inverse is (t/2)^(z-1/2) K_(z-1/2)(t)/(sqrt(pi)*Gamma(z)).
# m(t) integrated over |t|<r. The second method integrates the mass.
def area(z,r):
    u=min(1.,2*z)
    def kernel(w):
        t=r*w**(1/u)
        return 2*r*w**(1/u-1)*(t*.5)**(z-.5)*kv(z-.5,t)/(u*sqrt(pi)*gamma(z))
    return quad(kernel,0,1,epsabs=1.e-60,epsrel=6.e-12,limit=200)[0]
def massarea(z,r):
    # s=log(lambda)/2. Resolve threshold and logarithmic transition separately.
    if z==1:return -expm1(-r)
    fac=2*np.sin(pi*z)/pi
    def H(s):
        return fac*exp(-2*z*s)*(-expm1(-2*s))**(-z)*(-expm1(-r*exp(s)))
    def first(t):
        p=1/(1-z)
        return H(t**p)*p*t**(p-1)
    L=-log(r)
    cuts=sorted(set([1.,max(L-8.,1.),max(L,1.),max(L+6,1.),L+24.]))
    return (quad(first,0,1,epsabs=1.e-60,epsrel=1.e-11)[0]+
            sum(quad(H,b,c,epsabs=1.e-60,epsrel=1.e-11)[0] for b,c in zip(cuts,cuts[1:]))+
            fac*exp(-2*z*cuts[-1])/(2*z))
# Slow law d rho= d lambda/log(lambda)^2 above e^2.
def slow(j):
    L=j*log(2)
    def I(u):return (-expm1(-exp(u-L)))/(2*u*u)
    cuts=sorted({1.,max(1.,L-10),max(1.,L),L+8.})
    return sum(quad(I,b,c,epsabs=1e-15,epsrel=1.e-13)[0] for b,c in zip(cuts,cuts[1:]))+.5/cuts[-1]
times=[];errs=[]
for z in [1/32,1/8,.25,.5,.75,1.]:
    prev=None
    for j in range(1,61):
        r=2.**-j
        v=area(z,r);v2=massarea(z,r);err=abs(v2/v-1)
        if z<.5:target=gamma(.5-z)/(sqrt(pi)*gamma(z)*2**(2*z))*r**(2*z)/z
        elif z==.5:target=2*r/pi*(log(2/r)+1-np.euler_gamma)
        else:target=r*gamma(z-.5)/(sqrt(pi)*gamma(z))
        times.append([z,j,r,v,v2,err,v*v,v*area(z,1.),target,v/target,
                      log(prev/v,2) if prev else -1.])
        prev=v
R.save("time","zeta j r slice mass error two_gaps one_gap leading ratio exponent",times)
R.check('mass_time',R.metric('max_time_error',max(t[5] for t in times))<1.e-9)
R.check('comparison',all(u[6]<=u[7] and u[3]>0 for u in times))
R.check('asymptotic',max(abs(u[9]-1.) for u in times if u[1]==60)<2.e-7)
slowrows=[]
for j in list(range(2,121))+[200,500,1000,5000,10000]:
    a=slow(j)
    slowrows.append([j,a,2*j*log(2)*a,log(slow(j-1)/a,2)])
R.save("slow","j area scaled exponent",slowrows)
R.check("slow_boundary",abs(slowrows[-1][2]-1)<.001 and 0<slowrows[-1][3]<.0002)


# Continuous widely separated KL intervals [m_j^2,2*m_j^2].
# lambda=m_j^2*v, d rho=lambda*exp(-a_{j-1}) dv, v in [1,2].
# Calculate log C without ever forming exponentially large masses.
mp.mp.dps=80
aa=[2]
for i in range(10):aa.append(aa[-1]**2)
def logsumexp(vals):
    best=max(vals)
    return best+mp.log(mp.fsum(mp.exp(v-best) for v in vals if v-best>-300))
def integrated(x):
    # int_1^2 v/(v+exp(x)) dv
    if x>110:return mp.log(mp.mpf('1.5'))-x
    if x<-110:return mp.mpf('0')
    w=mp.exp(x)
    return mp.log1p(-w*mp.log1p(1/(1+w)))
def other(x):
    # Numerical independent weighted rule on v
    a,w=roots_legendre(24)
    return fsum(float(.5*b*t/(t+exp(x))) for t,b in zip(1.5+.5*a,w))
band=[]
for z0 in range(-100,101,2):
    ans=float(mp.exp(integrated(z0)))
    probe=other(z0)
    band.append([z0,ans,probe,abs(ans/probe-1)])
R.save('band','logratio exact GL error',band)
R.check('bands',max(x[-1] for x in band)<5.e-15)
gap=[]
for j in range(1,9):
    for h in [1,2]:
        lp=h*aa[j]
        v=logsumexp([-aa[q-1]+integrated(2*(lp-aa[q])) for q in range(1,len(aa))])
        gap.append([j,h,str(lp),mp.nstr(v,30),float(-v/lp),mp.nstr(v+(aa[j] if h==2 else aa[j-1]),12)])
R.save('gap','index multiplier log_p log_C exponent centered',gap)
R.check('subsequence',gap[-2][4]<1.e-20 and abs(gap[-1][4]-.5)<1e-13)
# At a single joint contact a nonnegative punctured function can have
# a negative finite part. Keep the exact subtraction to diagnose the sign.
# Integrand exp(-t)/t on t>0. Test chi_r=exp(-t/r), subtract exp(-t)/t
# at zero with its original unit scale. Result -log(1+1/r).
ctr=[]
for j in range(1,32):
    r=2.**-j
    def integrand(z):return exp(-exp(z))*expm1(-exp(z)/r)
    y=quad(integrand,log(r)-42,5.,epsabs=1e-12,epsrel=1e-12)[0]
    expected=-log(1+1/r)
    ctr.append([j,r,y,expected,abs(y-expected)])
R.save('contact','j r value exact error',ctr)
R.check("contact",max(u[-1] for u in ctr)<1.e-11)
R.done()

