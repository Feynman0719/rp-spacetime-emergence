"""Two high-moment fields with an exactly compensated continuous covariance.
No randomness. The limit uses centered squares of localized smooth tests.
"""
from bench import *
import math, itertools, sys
from math import pi, exp, log
from scipy.special import kve,gamma,logsumexp
from scipy.optimize import brentq
R=Run('N4-product',614418)
B=320*pi*pi
N=640*pi*pi/3
Nk=320*pi*pi*3**8
def hscaled(a,m,r):
    return (r/(2*m))**(a-2)*kve(abs(a-2),m*r)/(8*pi*pi*gamma(a))
def kscaled(r,b4):
    return N*(hscaled(6,1,r)+.15*hscaled(4,1,r)-r*r/80*hscaled(3,1,r)+r**4*b4/1920*hscaled(2,1,r))
def rscaled(r):return Nk*hscaled(6,3,r)
def cscaled(r):return hscaled(1,1,r)+exp(-r)*hscaled(.75,2,r)
def amp2(d,s,eta):return eta/(B*exp(s)*((d+s)**3+3*s*(d+s)+s))
def yscaled(T,d,s,b4):
    # e^(2T) times the fourth cumulant of Y near the two-pair diagonal.
    k=kscaled(T,b4); r=rscaled(T); z=r*exp(-3*T)
    a=exp(2*s+4*s*z)
    series=sum(math.comb(d,j)*(k*k*2)**j*exp(-2*(j-1)*T) for j in range(1,d+1))
    # expm1(x)/x remains regular at x=0, including at underflow.
    x=4*s*z
    H=1. if x==0 else math.expm1(x)/x
    return a*series + exp(2*s)*H*4*s*r*exp(-T) - 2*exp(2*s*z-2*(d-1)*T)*k**(2*d)
def ss(T,d,s,b4,eta):
    return 2*cscaled(T)**2+amp2(d,s,eta)**2*yscaled(T,d,s,b4)
def corr(T,d,s,b4,eta):
    x,y,z=[ss(T+h,d,s,b4,eta) for h in [0.,.5,1.]]
    assert min(x,y,z)>0.
    return log(y)-(log(x)+log(z))*.5
def check_other(T,d,s,b4,eta):
    # 80 decimal digits and no factoring-out exponential, unscaled Bessel formula.
    with mp.workdps(80):
        T=mp.mpf(T); s=mp.mpf(s);eta=mp.mpf(eta);b4=mp.mpf(b4)
        b=320*mp.pi**2
        def h(a,m):
            return (T/(2*m))**(a-2)*mp.besselk(a-2,m*T)/(8*mp.pi**2*mp.gamma(a))
        val=(2*b/3)*(h(6,1)+mp.mpf(3)/20*h(4,1)-T**2/80*h(3,1)+b4*T**4/1920*h(2,1))
        other=b*3**8*h(6,3)
        cc=h(1,1)+h(mp.mpf('.75'),2)
        w=eta/(b*mp.exp(s)*((d+s)**3+3*s*(d+s)+s))
        # stable at small to moderately large radii in the archive.
        y=mp.exp(2*s)*((1+2*val**2)**d*mp.exp(4*s*other)-1)-2*val**(2*d)*mp.exp(2*s*other)
        return mp.mpf(2*cc*cc+w*w*y)*mp.exp(2*T)
# Explicit derivatives along all four axes, independent check of K
dchecks=[]
with mp.workdps(38):
    def h0(t):
        r=mp.sqrt(t)
        return (r/2)**4*mp.besselk(4,r)/(8*mp.pi**2*120)
    for T in [.3,2.,4.]:
        for A in [[1.,0.,0.,0.],[2**(-.5)]*2+[0.,0.],[.5]*4]:
            z=h0(T*T)+sum(mp.diff(lambda s:h0(T*T+2*T*mp.mpf(a)*s+s**2),0,4) for a in A)
            z=float(z*640*mp.pi**2/3*mp.exp(T))
            F=sum(a**4 for a in A)
            lo=kscaled(T,F)
            dchecks.append([T,F,z,lo,abs(lo/z-1)])
R.save('radial','T A4 differentiation formula relative',dchecks)
R.check('K',R.metric('radial_error',max(a[-1] for a in dchecks))<1.e-12)
grid=[];first=[];control=[]
laws=[(8,0),(2,1)]
for d,s in laws:
    for eta in [.5,1.e-3,1.e-6,0.]:
        for norm,b4 in enumerate([1.,.5]):
            Tvals=list(np.arange(.5,150.01,.25))+[200.,300.,400.,500.,700.,1000.,2000.,4000.,8000.,16000.]
            vals=[corr(T,d,s,b4,eta) for T in Tvals]
            idx=[k for k,q in enumerate(vals) if q>0]
            hit=Tvals[idx[0]] if idx else 0
            if idx and idx[0]>0:
                left=Tvals[idx[0]-1];right=hit
                z=brentq(lambda T:corr(T,d,s,b4,eta),left,right)
                lower=corr(z-.01,d,s,b4,eta)
                upper=corr(z+.01,d,s,b4,eta)
            else:z=0.;lower=upper=0.
            first.append([d,s,eta,norm,amp2(d,s,eta),hit,z,lower,upper,len(idx),-math.expm1(max(vals)),Tvals[np.argmax(vals)]])
            control.append([d,s,eta,norm,vals[-1]*Tvals[-1]**2])
            for T,q in zip(Tvals,vals):
                x,y0,z0=[ss(T+h,d,s,b4,eta) for h in [0.,.5,1.]]
                grid.append([d,s,eta,norm,T,x,y0,z0,q,-math.expm1(q),q*T*T])
R.save('gram','degree sigma2 eta normal T scaled_11 scaled_12 scaled_22 log_corr normalized_min T2_log_corr',grid)
R.save('first','degree sigma2 eta normal amp2 first_sample crossing sign_left sign_right negatives min_eig argmin_T',first)
R.save('asymptotic','degree sigma2 eta normal last_T2_log_corr',control)
R.check('failure',all((r[9]>0 and r[7]<0<r[8]) if r[2] else (r[9]==0 and r[10]>0) for r in first))
R.check('large_T',R.metric('asymptotic_error',max(abs(r[-1]-(.875 if r[2] else -.375)) for r in control))<.01)
# Check actual 4-point anisotropy on a separated collinear configuration.
def top_moment(d,s,angles):
    # Six independent lengths along the same unit vector.
    pos=[.0,1.125,2.375,3.625]
    pairs=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
    distances={(i,j):pos[j]-pos[i] for i in range(4) for j in range(i+1,4)}
    kk={ij:kscaled(t,(np.cos(angles)**4+np.sin(angles)**4))*np.exp(-t) for ij,t in distances.items()}
    rr={ij:rscaled(t)*np.exp(-3*t) for ij,t in distances.items()}
    weights=[kk[i,j]*kk[k,l] for i,j,k,l in pairs]
    full=sum(weights)**d*math.exp(s*sum(rr.values()))
    prod=sum(b**d *math.exp(s*(rr[i,j]+rr[k,l])) for (i,j,k,l),b in zip(pairs,weights))
    return full-prod
# Highest coefficient has a product of 2d small numbers, use arbitrary precision DFT.
harm=[]
with mp.workdps(146):
    pos=list(map(mp.mpf,['0','1.125','2.375','3.625']))
    pairs=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
    kh={};rh={}
    for i in range(4):
        for j in range(i+1,4):
            r=pos[j]-pos[i]
            def h(q,m):return (r/(2*m))**(q-2)*mp.besselk(q-2,m*r)/(8*mp.pi**2*mp.gamma(q))
            kh[i,j]=(640*mp.pi**2/3*(h(6,1)+mp.mpf(3)/20*h(4,1)-r*r/80*h(3,1)),
                     640*mp.pi**2/3*r**4/1920*h(2,1))
            rh[i,j]=320*mp.pi**2*3**8*h(6,3)
    for d,s in laws:
        def evaluate(z,leading=False):
            k={a:(c/8 if leading else b+c*z) for a,(b,c) in kh.items()}
            w=[k[i,j]*k[u,v] for i,j,u,v in pairs]
            return sum(w)**d*mp.exp(s*sum(rh.values()))-sum(b**d*mp.exp(s*(rh[i,j]+rh[u,v])) for b,(i,j,u,v) in zip(w,pairs))
        raw=evaluate(0,True)
        H=8*d;M=4*H
        dft=mp.fsum(evaluate((3+mp.cos(8*mp.pi*j/M))/4)*mp.cos(2*mp.pi*H*j/M) for j in range(M))/M
        direct=top_moment(d,s,np.array([0.,pi/4]))
        assert max(abs(float(evaluate(x))/z-1) for z,x in zip(direct,[1,mp.mpf('.5')]))<3.e-12
        harm.append([d,s,H,mp.nstr(raw,54),mp.nstr(dft,54),mp.nstr(abs(dft/raw-1),10),float(evaluate(1)),float(evaluate(mp.mpf('.5')))])
R.save('modes','degree sigma2 spin exact_formula fourier internal_relative angle0 angle45',harm)
R.check('top',all(float(t[3])>0 and float(t[5])<1.e-40 for t in harm))
checks=[]
for d,s in laws:
    for norm,b4 in enumerate([1.,.5]):
        for T in [1.,12.,32.]:
            hi=check_other(T,d,s,b4,.5);lo=ss(T,d,s,b4,.5)
            checks.append([d,s,norm,T,mp.nstr(hi,34),lo,float(abs(hi/lo-1))])
R.save('compare','degree sigma2 normal T raw_scaled computed_scaled error',checks)
R.check('unscaled',R.metric('raw_error',max(q[-1] for q in checks))<2.e-12)
R.done()

