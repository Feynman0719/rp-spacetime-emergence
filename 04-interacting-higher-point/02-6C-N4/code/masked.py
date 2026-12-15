"""IX. A compensated marked Poisson field with two positive leading limits.
Tests of the eighth angular coefficient and a direct real witness.
Units m=1. Every unrotated entry is for two distinct points on each side.
The integration of the signed mass product is shared with VIII.
"""
from cutmass import *
from scipy.special import gammaincc
from math import cosh
R=Run('N4-masked',614428)
q=(4*pi**2);zeta=.125;tau=.125
def G(r):return k1(r)/(q*r)
def g(r,Z):
    return Z*G(r)+2/(16*pi**2*gamma(zeta))*(r/4)**(zeta-2)*kv(2-zeta,2*r)
def L(a,b):
    d=(a*a+b*b)*.5
    return gamma(8)*gammaincc(8,4*d)/(2*d**8)
def H(v,h,A):return (A+.75)*v**4+h**4-.5*(v*v+h*h)**2
def cfg(t1,u1,t2,u2,r=1.):
    return np.array([[-t1,0],[-u1,r],[t2,0],[u2,r]])
def rec(T,r):return cfg(T/2,T/2,T/2,T/2,r)
def terms(X,Z,ng=330):
    # cos(4 theta)=x: the B4 harmonic H contains
    # (v0^4)/4 x, so x^2 contributes 1/4 to the +8 mode.
    rad=np.linalg.norm(X-X.mean(axis=0))
    shell=G(rad)
    def a(i,j):return np.linalg.norm(X[i]-X[j])
    w=g(a(0,2),Z)*g(a(1,3),Z)+g(a(0,3),Z)*g(a(1,2),Z)
    iso,lin,sq=0.,0.,0.
    for i,j,k in [(1,2,3),(2,1,3),(3,1,2)]:
        v,h=X[0]-X[i]; vl,hl=X[j]-X[k]
        a1,b1=a(0,i),a(j,k)
        rate=tau*tau/(q*q)*L(a1,b1)
        A=H(v,h,0.);B=H(vl,hl,0.)
        iso+=I(a1,b1,ng)+rate*A*B
        lin+=rate*(A*vl**4+B*v**4)/4
        sq+=rate*(v*vl)**4/16
    return np.array([w,shell*iso,shell*lin,shell*sq])
def minimum(abc):
    a,b,c=abc
    if not (a>0 and c>0):raise ArithmeticError(abc)
    y=b/sqrt(a*c)
    out=1-abs(y)
    assert abs(float(np.linalg.eigvalsh([[1.,y],[y,1.]])[0])-out)<2.e-14*max(1,abs(y))
    return out
def vec(kap,normal,hgt=0):
    z=(-1)**normal*cosh(4*hgt)
    return np.array([1.,kap,kap*z,kap*z*z])
# The envelope budget and the lower bound on the marked covariances.
bmax=(4/3)*5**zeta*max(sqrt(2)*gamma(.125),2*gamma(.25))/(4*pi*pi)
rmax=sum(v*(2*j/np.e)**j for j,v in enumerate([0.,1.,1.25,.25]))/12
R.check('budgets',R.metric('Bmax',bmax)<.441 and R.metric('mark',rmax)<.511)
cr=[]
for x in np.logspace(-9,3,97):
    for m in [2,3,50,1.e6]:
        d=(1-1/m**2)*x/(1+x)/(1+x/m**2)
        err=tau*m**(-.5)*x*x*exp(-x/2)/2
        cr.append([x,m,d,err,err/d])
R.save('positive','p2_over_mass2 mass D abs_bound ratio',cr)
R.check('mark_scan',max(u[-1] for u in cr)<rmax)
# Radial Fourier inversion of the fourth harmonic along the first axis:
# the angular Bessel index is 1+4. Also integrate the two B factors.
from scipy.special import jv
au=[]
for x in [.2,.3,.6,1.,2.,3.,5.]:
    def vv(k):return .5*(k**6)*exp(-.5*k*k)*jv(5,k*x)/(q*x)
    k=quad(vv,0.,16.,epsabs=1.e-18,epsrel=2.e-12)[0]
    exact=x**4*exp(-.5*x*x)/(2*q)
    for y in [.1,1.1,2.3]:
        d=(x*x+y*y)*.5
        l=quad(lambda s:s**15*exp(-s*s),2*sqrt(d),np.inf,
               epsabs=1.e-30,epsrel=1.e-12)[0]/d**8
        au.append([x,y,k,exact,abs(k/exact-1),l,L(x,y),abs(l/L(x,y)-1)])
R.save('inversion','x y Bessel formula err1 direct incomplete err2',au)
R.check('independent_B',R.metric('Bessel',max(max(u[4],u[7]) for u in au))<1.e-10)
# First two leading tests versus the highest coefficient.
def highest(t):return t**4*2**4/((t*t+4)*.5)**8
tt=[(Q(1,4),Q(1,4)),(Q(1,4),Q(3,4)),(Q(3,4),Q(3,4))]
def highQ(a):return a**4*16/((a*a+4)/2)**8
tri=[highQ(u+v) for u,v in tt]
cc=tri[1]**2/(tri[0]*tri[2])
lim0=minimum([J(float(u+v),2.) for u,v in tt])
lim1=minimum([G(float(u+v)) for u,v in tt])
lim8=1-sqrt(float(cc))
coef=tau**2*G(1.)*gamma(8)/(128*q**2)
R.metric('exact_squared_correlation',str(cc))
R.check('limits',cc>1 and lim0>0 and lim1>0)
R.save("limits","mode corr_square normalized_min",[[0,'',lim0],[1,'',lim1],[8,str(cc),lim8]])
KAP=(1.,.02,1.e-6,1.e-12)
rows=[];app=[];proj=[];zprobe=[];toptest=[]
for Z in [0,1]:
 for j in range(0,45):
    e=2.**-j
    mixed=np.array([terms(cfg(float(a)*e,e,float(b)*e,e),Z) for a,b in tt])
    equal=np.array([terms(rec(float(a+b),e),Z) for a,b in tt])
    target=np.array([G(1)*J(float(a+b),2.) for a,b in tt])
    target2=np.array([G(float(a+b))*cb(1.) for a,b in tt])
    high=np.array([coef*highest(float(a+b)) for a,b in tt])
    for i,w in enumerate(mixed):
        app.append([Z,j,i,*w,*equal[i],target[i],target2[i],high[i]])
    for n in (0,1):
        for kap in KAP:
            for h,(data,num,limit) in enumerate([(mixed,target,lim0),(equal,target2,lim1)]):
                A=data@vec(kap,n)
                score=minimum(A)
                rows.append([Z,n,kap,h,j,e,*A,score,limit,max(abs(A*e**9/(kap*num)-1))])
            if j in [3,5,8,12,16]:
                key=[Z,n,kap,j]
                hits=0
                for y in np.arange(0,11.1,.125):
                    A=mixed@vec(kap,n,y);score=minimum(A)
                    zprobe.append([*key,y,*A,score])
                    if score<0 and not hits:
                        hits=1;toptest.append([*key,y,score])
                assert hits
    Y=mixed[:,3]/4
    proj.append([Z,j,e,*Y,minimum(Y),lim8,max(abs(Y*e**8/high-1))])
R.save("field","Z j position wick iso linear square W2 I2 L2 S2 limit1 limit2 limit8",app)
R.save("probes","Z normal kappa mode j epsilon a b c normalized_min limit discrepancy",rows)
R.save("analytic","Z normal kappa j y a b c normalized_min",zprobe)
R.save("first","Z normal kappa j y normalized_min",toptest)
R.save("eighth","Z j epsilon a b c normalized_min limit discrepancy",proj)
R.check('ordinary_positive_selection',min(a[-3] for a in rows)>.177)
R.check('two_leading',max(a[-1] for a in rows if a[4]==44)<.01)
R.check('projected',max(a[-1] for a in proj if a[1]==44)<1.e-10 and lim8<0)
# DFT of the entire marked angular term, with independent 4-component H.
def freq(X):
    out=[]
    for l in range(32):
        th=2*pi*l/32
        pts=np.array([[np.cos(th)*x,np.sin(th)*x,y,0.] for x,y in X])
        a=0.
        def hh(v):return np.sum(v**4)-.5*(v@v)**2
        for i,j,k in [(1,2,3),(2,1,3),(3,1,2)]:
            v=pts[0]-pts[i];w=pts[j]-pts[k]
            a+=hh(v)*hh(w)*L(np.linalg.norm(v),np.linalg.norm(w))
        out.append(tau*tau*a*G(np.linalg.norm(pts-pts.mean(axis=0)))/q**2)
    return np.fft.rfft(out)/32
fx=[]
for j in range(12):
    e=2.**-j
    for i,(t,u) in enumerate(tt):
        X=cfg(e*float(t),e,e*float(u),e)
        b=freq(X);f=terms(X,1)
        fx.append([j,i,b[8].real,f[3]/4,abs(4*b[8]/f[3]-1),abs(2*b[4]/f[2]-1)])
R.save('DFT','j i sample eighth relative8 relative4',fx)
R.check('DFT',R.metric('err_dft',max(max(a[-2:]) for a in fx))<2.e-11)


# Real witness: points with normal distances epsilon^2/2 and epsilon/2.
# No high-condition-number imaginary continuation and no subtraction
# between close eigenvalues are required for these one-row tests.
cross=quad(lambda s:s**9*k1(s*s)*k1(s),0,25,epsabs=1.e-13,epsrel=1.e-13)[0]/q**2
wfac=gamma(2-zeta)/(pi**2*4**zeta*gamma(zeta))
R.metric("mixed_constant",cross)
R.metric("wick_factor",wfac)
rg=[];crs=[];au=[]
for Z in [0,1]:
 for j in range(1,37):
    e=2.**-j;a=e*e;b=e
    X=cfg(a/2,b/2,a/2,b/2)
    f=terms(X,Z,330)
    for n in [0,1]:
        w=f[0];c=f@vec(1.,n)-w
        for kap in KAP:
            score=1+kap*c/w
            rg.append([Z,n,kap,j,e,w,c,w+kap*c,score,w*e**(45/4)/wfac**2,-c*e**13/(G(1)*cross)])
    # Independent quadrature after changing to the low mass times epsilon.
    def re(s):
        F1=s**6*k1(s*s)-e**3*s**3*k1(s*e)
        F2=e**(-3)*s**6*k1(s*s/e)-s**3*k1(s)
        return F1*F2/q**2
    knots=sorted({2*e,65.}|{v for v in (.05,.4,1.,4.,12.,26.,sqrt(e),6*sqrt(e)) if 2*e<v<65})
    h=sum(quad(re,v,w,epsrel=2.e-12,epsabs=1.e-21)[0] for v,w in zip(knots,knots[1:]))
    cnt=I(a,b,330)*e**13
    au.append([j,e,cnt,h,abs(cnt-h)/max(abs(cnt),abs(h)),abs(cnt/(-cross)-1)])
for Z,n,k in product([0,1],[0,1],KAP):
    subset=[r for r in rg if r[:3]==[Z,n,k]]
    pos=[v for v in subset if v[8]<0]
    x=pos[0]
    crs.append([Z,n,k,x[3],x[4],x[8],len(pos),subset[-1][8],x[7]])
R.save("diagonal","Z normal kappa j epsilon wick connected total normalized scaled_W scaled_neg",rg)
R.save("detected","Z normal kappa first_j epsilon normalized negative_count last first_value",crs)
R.save("adaptive","j epsilon log_mass adaptive discrepancy asymptotic",au[:36])
R.check('real_convergence',max(max(abs(a[-1]-1),abs(a[-2]-1)) for a in rg if a[3]==36)<1.e-8)
R.check('mixed_audit',R.metric('independent_mass',max(t[-2] for t in au))<1.e-10)
R.check('direct_failure',all(v[3]<36 and v[7]<0 for v in crs))
R.done()

