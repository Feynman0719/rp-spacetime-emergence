"""Massless tight-time test. A single spatial smearing with spectral
weight pi^{-3/2} exp(-|k|^2). Direct heat integration vs the position
kernel Kummer series. No interacting-measure assumption in these arrays.
"""
from bench import *
from math import exp,expm1,erf,log,sqrt,pi,gamma
R=Run('N4-infra',853218)
mp.mp.dps=75
def heat(g,h):
    # tau=smooth heat time; x=h/(2 sqrt(tau)).
    # On the tails the neglected error is much smaller than quadrature
    # tolerance. Uniformly g>=1/8. Use log tau to expose the moving corner.
    u=2*log(h/2)
    def integrand(y):
        if y<u-26:
            bracket=1-exp((y-u)/2)/sqrt(pi)
        else:
            x=exp((u-y)/2)
            bracket=erf(x)+expm1(-x*x)/(x*sqrt(pi))
        return exp(g*y-1.5*np.logaddexp(0.,y))*bracket/gamma(g)
    breakpoints=sorted(set([-540.,u-26,u-6,u,u+6,0.,80.]))
    z=sum(quad(integrand,l,r,epsabs=1e-38,epsrel=4.e-13,limit=200)[0]
          for l,r in zip(breakpoints[:-1],breakpoints[1:]))
    return z
def kernel(g,h):
    g,h=mp.mpf(g),mp.mpf(h)
    if g==mp.mpf(1)/2:
        return (kernel(g+mp.mpf('1e-23'),h)+kernel(g-mp.mpf('1e-23'),h))/2
    a,b=2-g,mp.mpf(3)/2-g
    def series(alpha,beta,q):
        coef=mp.mpf(1); sm=mp.mpf(0)
        for k in range(80):
            term=coef/((2*k+q+1)*(2*k+q+2))
            sm+=term
            if abs(term)<abs(sm)*mp.mpf('1e-61'):break
            coef*=((h/2)**2)*(alpha+k)/((k+1)*(beta+k))
        return sm
    t1=mp.gamma(1-b)*mp.gamma(a)/mp.gamma(1+a-b)*series(a,b,0)
    t2=mp.gamma(b-1)*(h/2)**(2-2*b)*series(1+a-b,2-b,2-2*b)
    return h*(t1+t2)/(mp.sqrt(mp.pi)*mp.gamma(g))
def main(g,h):
    if g<.5:
        return 2**(1-2*g)*gamma(.5-g)*h**(2*g)/(sqrt(pi)*gamma(g)*(2*g)*(1+2*g))
    elif g>.5:
        return h*gamma(g-.5)*gamma(2-g)/(pi*gamma(g))
    return h*log(1/h)/pi
data=[];asym=[]
for g in [.125,.25,.375,.5,.625,.75,.875,1.]:
    old=0
    for j in range(1,57):
        h=2.**-j
        val=heat(g,h)
        exact=kernel(g,h)
        diff=abs(float(exact)-val)/val
        law=main(g,h)
        data.append([g,j,h,val,mp.nstr(exact,40),diff,law,val/law])
        if j>1:asym.append([g,j,log(old/val)/log(2.),min(1,2*g),val/law])
        old=val
R.save('window','gamma j h heat series rel leading ratio',data)
R.save('slope','gamma j fitted exponent ratio',asym)
re=R.metric('max_window_difference',max(v[5] for v in data))
R.check('two_integrals',re<1.e-12)
R.check('shrinking',all(x[2]>0 for x in asym))
R.say('last',[(v[0],v[2],v[4]) for v in asym if v[1]==56])
R.check('law',all(abs(x[4]-1)<(.08 if x[0]==.5 else .0002) for x in asym if x[1]==56))
R.done()

