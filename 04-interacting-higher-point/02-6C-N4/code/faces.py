"""Law VIII. Anti-correlated propagator at two masses with an upper mass
equal to the square of the lower mass. Finite points are distinct throughout.
Checks of the local bound and double-Hankel control are at the end."""
from bench import *
from scipy.special import k1,kv, roots_legendre, roots_hermitenorm, gamma
from math import pi,sqrt,exp,log,prod
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
R=Run('N4-faces',614427)
directions0=(np.eye(4)[0],np.array([1,-1,0,0])/sqrt(2))
R0=np.eye(4)[2]
def g(r,Z):
    z=.25
    return Z*k1(r)/(4*pi*pi*r)+2/(16*pi**2*gamma(z))*(r/4)**(z-2)*kv(2-z,2*r)
from cutmass import D,gl,I,cb,J
def U(X):
    x=X-X.mean(axis=0)
    t,w=roots_hermitenorm(5)
    v=(x[None,:,:]+.5*t[:,None,None])**2
    return pi*pi/4*exp(-.5*np.sum(x*x))*np.sum(w*np.prod(v,axis=1).sum(axis=1))/sqrt(2*pi)
def u0(q):return (105+q*(-60+q*(18+q*(q-4))))/256
def UL(t,n,b):return (pi**2/4)*exp(-.5*(t*t+b*b))*np.sum(u0(t*t*n*n+b*b*R0))
def finite(X,Z):
    def rad(i,j):return np.linalg.norm(X[i]-X[j])
    def C(i,j):return g(rad(i,j),Z)
    wi=C(0,2)*C(1,3)+C(0,3)*C(1,2)
    ci=U(X)*sum(I(rad(0,i),rad(j,k)) for i,j,k in ((1,2,3),(2,1,3),(3,1,2)))
    return wi,ci
def gram(v):
    a,b,c=v
    if a<=0 or c<=0:raise AssertionError(v)
    return 1-abs(b)/sqrt(a*c)
def rectangle(t,n,b):
    return np.array([u*t*n/2+v*b*R0/2 for u,v in product([-1.,1.],repeat=2)])
def staggered(x,y,n,e):
    return np.array([-x*e*n,R0-e*n,y*e*n,R0+e*n])
zeta=.25; budget=(4/3)*5**zeta*12.5*pi*pi/512
R.check('compensation',R.metric('fraction_bound',budget)<.5)
# One-dimensional integration of high-pass multiplier and Bessel identities.
checks=[]
for p in [0.,.1,1.,2.,4.,8.,16.,50.,300.,5.e3,1.e5,1.e7]:
    def ff(u):
        return 1/(1+p*p*u**4)-1/(1+p*p*u**2)
    h=quad(ff,0,.5,epsabs=1e-14,epsrel=4e-13,limit=500)[0]
    upper=min(.5,4/3/sqrt(p)) if p>0 else .5
    checks.append([p,h,upper,(p*p+4)**zeta*h])
R.save("budget","frequency multiplier envelope rescaled",checks)
R.check('multiplier',all(0<=q[1]<=q[2] and q[3]<2 for q in checks))
aud=[]
for a,b in [(.01,.01),(.1,.2),(.5,.5),(.2,.9),(2,1),(5,1.4),(1.e-4,2e-4),(2e-6,2e-6)]:
    u=I(a,b);v=I(a,b,270)
    # Independent inversion m=1/u for the massive integral with adaptivity
    def snd(y):return D(1/y,a)*D(1/y,b)/(y*y)
    w=quad(snd,0,.5,epsabs=1.e-32,epsrel=8e-12,
           points=sorted({k for k in [a,b,sqrt(a),sqrt(b),.01,.1] if k<.5}),limit=400)[0]
    l=J(a,a)
    def low(y):
        x=y/max(a,b)
        return x**6*k1(x*a)*k1(x*b)/(a*b*max(a,b)*(4*pi**2)**2)
    aa=quad(low,0,np.inf,epsabs=1.e-22,epsrel=1.e-12)[0]
    aud.append([a,b,u,v,w,abs(v/u-1),abs(u/w-1),l,cb(a),abs(l/cb(a)-1),J(a,b),aa,abs(aa/J(a,b)-1)])
R.save("audit","a b I refined reciprocal err1 err2 Jdiag gamma err3 J adaptive err4",aud)
R.check('independent_Bessel',R.metric('max_Bessel_error',max(max(r[i] for i in [5,6,9,12]) for r in aud))<3e-9)
# Matrix under independent time shifts at the two centers. A common mass
# integral of a product of two reflection-positive Hankel kernels.
tp=[(.8,.8),(.8,1.2),(1.2,1.2)]
limit=gram([J(x+y,2) for x,y in tp])
R.check('positive_limit2',R.metric("double_limit",limit)>0)
sm=[];large=[]
for b in range(2,11):
    pts=[(.35+i*.11,1.+(.2 if i%3==0 else .01*i)) for i in range(b)]
    K=np.array([[J(x+u,y+v) for x,y in pts] for u,v in pts])
    sig=np.sqrt(np.diag(K))
    m=np.linalg.eigvalsh(K/sig[:,None]/sig[None,:])
    large.append([b,m.min(),m.max(),norm(K-K.T)/norm(K)])
for j in range(1,19):
    x=2.**-j
    fac=2**4*gamma(3.5)*gamma(2.5)/(4*pi**2)**2
    sm.append([j,x,J(x,1),J(x,1)*x*x,fac,abs(J(x,1)*x*x/fac-1)])
R.save("mixed","size minimum maximum symmetry",large)
R.save("edge","j x K scaled analytical error",sm)
R.check("large_test",min(t[1] for t in large)>-1e-12)
R.check("edge",sm[-1][-1]<2e-8)
# Fixed R=1, staggered times as in VII versus fixed time and two nearby
# smears in each half-space. The full matrix always includes Wick.
rows=[];final=[];first=[];cas=[];limtest=[]
epsilons=range(0,25)
for i,n in enumerate(directions0):
    tri=(.5,1.,1.5)
    lim2=gram([UL(x,n,0.) for x in tri])
    def q0(t):
        return ((u0(t*t)+3*u0(Q(0))) if not i else (2*u0(t*t/2)+2*u0(Q(0))))/4
    # An exact lower bound on exp(1/4) times the polynomial correlation squared.
    poly=q0(Q(1))**2/(q0(Q(1,2))*q0(Q(3,2)))
    lb=poly*Q(5,4)
    limtest.append([i,str(poly),str(lb),lim2,abs(lim2-(1-sqrt(float(poly)*exp(.25))))])
    for Z in [0,1]:
        for j in epsilons:
            e=2.**-j
            for mode in (0,1):
                Xs=([staggered(x,y,n,e) for x,y in tp] if mode==0 else [rectangle(t,n,e) for t in tri])
                cases=[finite(X,Z) for X in Xs]
                target=([UL(0,n,1.)*J(x+y,2) for x,y in tp] if mode==0 else
                        [UL(t,n,0.)*cb(1) for t in tri])
                for m,(X,(w,v),T) in enumerate(zip(Xs,cases,target)):
                    diff=0. if not mode else abs(UL(tri[m],n,e)/U(X)-1)
                    cas.append([i,mode,j,Z,m,w,v,T,e**9*v,abs(e**9*v/T-1),diff])
                for kap in (1.,.02,1.e-6,1.e-12):
                    a,b,c=[w+kap*v for w,v in cases]
                    mi=gram([a,b,c])
                    y=np.linalg.eigvalsh([[1,b/sqrt(a*c)],[b/sqrt(a*c),1]])[0]
                    true=lim2 if mode else limit
                    rows.append([i,mode,Z,kap,j,e,a,b,c,mi,true,abs(mi-true),abs(mi-y)])
                    if j==24:final.append([i,mode,Z,kap,mi,true,abs(mi-true)])
        for kap in (1.,.02,1.e-6,1.e-12):
            for mode in (0,1):
                subset=[r for r in rows if r[:4]==[i,mode,Z,kap]]
                neg=[r for r in subset if r[9]<0]
                first.append([i,mode,Z,kap,len(neg)]+(neg[0][4:6]+[neg[0][9]] if neg else [-1,-1,0.])+[subset[-1][9],subset[-1][10]])
R.save("integrals","normal mode j Z m wick conn exact_scaled scaled relative U_error",cas)
R.save("gram","normal mode Z kappa j epsilon a b c normalized_min asymptotic deviation eig_error",rows)
R.save("final","normal mode Z kappa at_j24 limit err",final)
R.save("first","normal mode Z kappa negatives first_j first_epsilon min_at_first at_j24 limit",first)
R.save("bound","normal polynomial lower_squared limit abs_error",limtest)
R.check('rational_witness',all(Q(x[2])>1 and x[-1]<1.e-13 for x in limtest))
R.check('internal_negative',all(0<=x[5]<=10 for x in first if x[1]==1))
R.check('limit_signs',all((r[4]>0)==(r[1]==0) for r in final))
R.check('gaussian_formula',R.metric('envelope',max(r[-1] for r in cas))<1.e-13)
R.check('asymptotic_conn',R.metric('convergence',max(r[-2] for r in cas if r[2]==24))<2e-3)
R.check('diagonal',max(r[-1] for r in rows)<1.e-14)
# 8th harmonic for a transversal split at Y=R e2. Leading powers:
# U_8 ~ t^8; I(t,t) ~ t^-9; F8 therefore diverges like t^-1.
top=[]
for j in range(1,19):
    t=2.**-j
    th=2*pi*np.arange(32)/32
    sample=[U(rectangle(t,np.array([np.cos(c),np.sin(c),0,0]),1)) for c in th]
    num=(np.fft.rfft(sample)/len(th))[8].real
    # exact coefficient from the rank-eight monomial
    exact=pi**2/4*exp(-.5*(t*t+1))*t**8/(256*128)
    K=I(1.,1.)+I(t,t)+I(sqrt(1+t*t),sqrt(1+t*t))
    top.append([j,t,num,exact,abs(num-exact)/max(sample),t**9*K,t*exact*K])
R.save('top','j t raw_fourier exact_U8 normalized_error scaled_K scaled_F8',top)
R.check("angular",max(a[4] for a in top)<1.e-14 and abs(top[-1][-1]/top[-2][-1]-1)<.002)
# The coefficient is far below the double-precision roundoff level for small t.
mp.mp.dps=94
resolved=[]
def u8(theta,t,r):
    s=mp.sin(theta);c=mp.cos(theta)
    return (u0((c*t)**2)+u0((s*t)**2)+u0(r*r)+u0(mp.mpf(0)))*mp.pi**2/4*mp.exp(-(t*t+r*r)/2)
for j in range(1,19):
    t=mp.mpf(2)**(-j)
    theta=[mp.pi*u/16 for u in range(32)]
    hh=mp.fsum(u8(v,t,mp.mpf(1))*mp.cos(v*8) for v in theta)/32
    zz=mp.pi**2/4*mp.exp(-(t*t+1)/2)*t**8/(256*128)
    resolved.append([j,mp.nstr(hh,45),mp.nstr(zz,45),float(abs(hh/zz-1))])
R.save('precise','j direct_formula closed relative',resolved)
R.check("high_precision",R.metric("mp_angular",max(r[-1] for r in resolved))<1e-41)
# Calibration of the dyadic summation and the volume factor in (1.75).
caps=[]
for v in (1e-4,.01,.1,.5,.7,.95):
    plane=np.array([v,0.,sqrt(1-v*v),0.])
    svals=np.linalg.svd((np.eye(4)-np.outer(plane,plane))[:2,:],compute_uv=False)
    for x in (1.e-4,.1,.5,.99,1.):
        cap=x*x/(1+sqrt(1-x*x))
        direct=quad(lambda u:np.sin(u),0,np.arcsin(x),epsabs=1.e-16)[0]
        caps.append([v,x,*svals,cap,direct,abs(cap-direct),abs(svals[1]-sqrt(1-v*v))])
R.save('caps','projection x first second analytic direct area_error sval_error',caps)
R.check("projection",max(max(q[-2:]) for q in caps)<3e-15)
sums=[]
for k in range(1,65):
    for scale in [Q(1),Q(3,2),Q(7,4)]:
        v=scale/2**k
        t=sum((Q(1,2**j)/v)**2 for j in range(161) if Q(1,2**j)<=v)
        sums.append([k,str(scale),str(t),float(t)])
R.save("dyadic","j scale exact value",sums)
R.check("dyadic",all(0<Q(s[2])<=Q(4,3) for s in sums))
R.done()
