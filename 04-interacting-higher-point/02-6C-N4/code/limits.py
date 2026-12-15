"""Tests for the projected moment bound, clipping, and the ergodic contact boundary."""
from bench import *
from scipy.special import roots_legendre, exp1, gamma, gammaln, gammaincc
from scipy.integrate import quad
from fractions import Fraction as Q
from math import sin,cos,pi,sqrt,exp,log,erf,erfc,sinh
import itertools
R=Run('N4-limits',614414)
# Fixed transverse momentum k_perp=0. A 2D Gaussian test is a numerical
# scaling control only; compactly supported filters are used in the proof.
plane=[]
quadcheck=[]
for g in [0.,.1,.25,.5,.75,1.]:
    for l in range(2,31):
        a=2.**(-2*l)
        z=exp(a)*(exp1(a) if g==1 else a**(g-1)*gamma(1-g)*gammaincc(1-g,a))
        n=sqrt(z/(4*pi))
        P=2.**l
        plane.append([g,l,n,n/(P**(1-g) if g<1 else sqrt(log(P))),n/P])
        if l%5==0:
            val=quad(lambda u:exp((1-g)*u-a*(exp(u)-1)),0,log(100/a),epsabs=1.e-13,epsrel=1.e-12)[0]
            quadcheck.append([g,l,z,val,abs(val/z-1)])
R.save('planar','gamma log2_P norm scaled relative_linear',plane)
R.save('planar_check','gamma log2_P gamma_integral quadrature relative',quadcheck)
R.check("incomplete_gamma",R.metric("planar_error",max(z[-1] for z in quadcheck))<1.e-11)
R.check("planar_rate",all(abs(n-(sqrt(gamma(1-g)/(4*pi)) if g<1 else sqrt((2-np.euler_gamma/(30*log(2)))/(4*pi))))<1.e-4
         for g,l,x,n,r in plane if l==30))
# Finite Wiener chaos check on probabilists' Hermite polynomials:
# H_j H_k = sum_l comb(j,l) comb(k,l) l! H_(j+k-2l)
from math import factorial,comb
powers=[]
for j in range(1,10):
    coef={0:1}
    for p in range(1,129):
        T={}
        for h,z in coef.items():
            for r in range(min(j,h)+1):
                a=h+j-2*r;T[a]=T.get(a,0)+z*comb(h,r)*comb(j,r)*factorial(r)
        coef=T
        if p%2:continue
        n=j*p
        pairs=factorial(n)//(factorial(n//2)*2**(n//2))
        assert 0<coef[0]<=pairs
        val=exp(log(coef[0])/p-.5*log(factorial(j)))
        upper=exp(log(pairs)/p-.5*log(factorial(j)))
        powers.append([j,p,val,upper,val/p**(j/2),int(j<=4),int(j<8)])
R.save('chaos','degree p norm pair_bound rescaled guaranteed_C0 guaranteed_gamma_one',powers)
R.check('pair_contractions',all(0<t[2]<=t[3] for t in powers))
# Cauchy estimate on almost-collinear open configurations, reflected in real angles.
x=np.arange(4)
C=np.stack([x,np.zeros(4)],axis=1)
U=[];worst=10
angles=2*pi*np.arange(384)/384
cs=np.stack([np.cos(angles),np.sin(angles)])
for i in range(50):
    y=R.rng.uniform(-.04,.04,(4,2))
    t=C+y
    d=np.diff(t,axis=0)
    v=np.stack([d@cs,d@np.stack([-cs[1],cs[0]])])
    # pick chart according to the nominal axis, preserving order and labels up to reversal
    e=(abs(cs[1])>abs(cs[0])).astype(int)
    sg=np.sign(np.choose(e,[cs[0],-cs[1]]))
    p=np.take_along_axis(v,e[None,None,:],axis=0)[0]*sg
    U.append([i,np.min(p),np.max(p),np.min(p)-1/sqrt(2)+.08*sqrt(2)])
R.save('charts','sample low high residual',U)
R.check('all_charts',min(t[-1] for t in U)>0)
# End-leg KL norms stay bounded at y=log(c/delta): the two light-cone factors
# each lose at most 3 delta, so their product stays positive. Exponent of the eighth mode.
data=[]
from scipy.special import kv
for a in (.58,.9,1.18):
    c=.08
    for l in range(4,61):
        d=2.**(-l);y=log(c/d)
        assert y>0.
        m=(a*exp(y)-3*d)*(a*exp(-y)-3*d)
        # point kernel for the band; used only as a norm control
        f=lambda mu:mu*kv(1,2*mu*sqrt(m))/(8*pi*pi*sqrt(m))
        K=f(1)+.4*quad(lambda x:f(sqrt(x)),4,5)[0]
        data.append([a,l,y,m,K,d**(-7.5)*exp(-8*y),sqrt(d)/c**8])
R.save('ends','time log2_inverse y interval_sq norm_sq mode8_upper scaling',data)
R.check('end_leg',min(t[3] for t in data)>.1 and max(abs(t[-1]/t[-2]-1) for t in data)<1.e-12)
p=Q(21,20);M=(Q(5,2),Q(5))
exponents=[(a*(2-p)-2)/p-sum(M[:i]) for i,a in enumerate(M)]
R.check('exact_exponents',exponents==[Q(5,14),Q(5,42)] and 8-sum(M)==Q(1,2))
# Test a family of one-variable rare events with known L^2 exactly delta^-1.
tail=[]
for l in range(2,60):
    d=2.**(-l)
    for i,b in enumerate(M):
        b=float(b);amp=4*d**(-b);prob=1/(d*amp)**2
        err=(amp-d**(-b))*prob**(1/float(p))*d**(-sum(map(float,M[:i])))
        tail.append([l,i,prob,amp,err,d**float(exponents[i]),err/d**float(exponents[i])])
R.save('tail','log2_inverse order prob amplitude measured estimate ratio',tail)
R.check('tail',all(.15<t[-1]<.3 for t in tail))
# Ergodic contact boundary. Signed dependence hidden by the lognormal moment problem.
mp.mp.dps=70
from scipy.special import roots_hermitenorm
A=.8;l=1/8
miss=[]
for k in range(13):
    z=mp.im(mp.exp((mp.mpf(k)+2j*mp.pi)**2/2))*mp.exp(-mp.mpf(k)**2/2)
    # integrate against shifted normal with the factor exp(k^2/2) removed
    t,w=roots_hermitenorm(156)
    h0=np.sum(w*np.sin(2*pi*(t+k)))/sqrt(2*pi)
    g0=quad(lambda s:exp(-s*s/2)*sin(2*pi*(s+k)), -13,13,epsabs=2e-13,limit=300)[0]/sqrt(2*pi)
    miss.append([k,float(z),h0,g0])
R.save('hidden','moment complex_normal shifted_nodes direct',miss)
R.check('hidden_integers',max(max(map(abs,t[1:])) for t in miss)<1.e-12)
# K(z)=prod exp(-z_i^2)cos(pi z_i). The normalized reflection integral
# factors in the odd series for sinh; independent real four-variable quadrature follows.
volume=l**4;second=(1-exp(-8*pi*pi))/2
def factor(s):return exp(-s*s)*cos(pi*s)
def moment(k,center):
    return sum(quad(lambda u:(1-abs(u))*factor(center+l*u)**k,a,b,epsabs=1.e-14)[0] for a,b in [(-1,0),(0,1)])
scale=exp(-2*volume)*volume**2*A**2*second**2/exp(1.)
series=[]
s0=0.
for k in range(1,26,2):
    z=moment(k,1)*moment(k,0)**3/factorial(k);s0+=z
    series.append([k,z,s0,s0*scale])
R.save('sinh','k term partial Q',series)
direct=[]
def direct4(n):
    a,w=roots_legendre(n);X=np.r_[-(a+1)/2,(a+1)/2]
    W=np.tile(w/2,2)*(1-abs(X))
    z=np.array([factor(t*l) for t in X])
    v=np.array([factor(1+t*l) for t in X])
    T=np.outer(z,z).ravel()
    U=np.outer(v,z).ravel()
    B=np.outer(W,W).ravel()
    return np.sum(np.sinh(T[:,None]*U)*B[:,None]*B)
for n in [3,5,7,10,14]:
    d=direct4(n)
    direct.append([n,d,scale*d,abs(d/s0-1)])
R.save("cubature","order mean Q relative",direct)
bound=exp(-((1+l)**2+3*l*l))*cos(pi*l)**4
R.check('strict_negative',R.metric('bounded_Q',scale*s0) < -sinh(bound)*scale <0.)
R.check('product_vs_direct',direct[-1][-1]<1.e-13)
# A bounded local diagnostic finite grid. Gaussian probe covariance <=1.4
# in L2, shot amplitude eta, threshold h^1/2 for number of cells.
grid=[]
for eta in (1.,.01,.0001,1.e-6):
    for k in range(1,41):
        h=l/2**k
        log_union=log(2)+4*k*log(2)-eta**2*h/(2*1.4*h**4)
        missed=volume*.5*erfc(-log(2*sqrt(h))/sqrt(2))
        double=volume*h**4/2
        grid.append([eta,eta**2*exp(2),k,h,log_union,missed,double])
R.save('contact','eta contact k h log_gauss_union missed_bound double_bound',grid)
R.check('separation_of_atoms',all(z[-3]<-1000 and z[-2]<1.e-30 and z[-1]<1.e-30 for z in grid if z[2]>=40))
# Exact exponents for the fixed-order bounded-cylinder result and the exceptional projections
joint=[]
for n in range(3,102):
    k=n-2;sum_=Q(0);margin=Q(1)
    for j in range(1,k+1):
        b=Q(1,3**(k-j))
        margin=min(margin,Q(2,3)*b-sum_)
        sum_+=b
    assert sum_==Q(3,2)*(1-Q(1,3**k))
    joint.append([n,k,str(sum_),float(sum_),str(margin),float(margin)])
R.save('all_orders','order inner exact_sum sum exact_margin margin',joint)
R.check("higher_exponents",all(t[-1]>0. and t[3]<=1.5 for t in joint))
# Simultaneous tie equations: within each coordinate choose an arbitrary pair.
# The 4 x 4 Gram of the linear constraints is exactly 2 I.
ties=[]
for n in [3,4,5,6,10,12]:
    pairs=list(itertools.combinations(range(n),2))
    for j in range(50):
        W=np.zeros((4,4*n),int)
        P=R.rng.integers(0,len(pairs),size=4)
        for i,idx in enumerate(P):
            a,b=pairs[idx];W[i,4*a+i]=1;W[i,4*b+i]=-1
        assert np.array_equal(W@W.T,2*np.eye(4,dtype=int))
        ties.append([n,j,*P,np.linalg.matrix_rank(W)])
R.save("ties","points trial pair_0 pair_1 pair_2 pair_3 codimension",ties)
R.check('exceptional_codim',all(r[-1]==4 for r in ties))
# Price identity for two different clipping levels and a direct conditional Gaussian sum.
# E[T_b(X)T_c(Y)] for centered unit Gaussians is integral_0^rho P(|X|<b,|Y|<c) drho.
from scipy.special import ndtr
def den(x):return exp(-x*x/2)/sqrt(2*pi)
def prob(b,c,r):
    h=sqrt(1-r*r)
    return quad(lambda t:den(t)*(ndtr((c-r*t)/h)-ndtr((-c-r*t)/h)),-b,b,
                epsabs=1.e-13,epsrel=1.e-12)[0]
def directclip(b,c,r):
    s=sqrt(1-r*r)
    def f(t):
        u=r*t;l=(-c-u)/s;h=(c-u)/s
        cond=u*(ndtr(h)-ndtr(l))+s*(den(l)-den(h))+c*(1-ndtr(h)-ndtr(l))
        return den(t)*min(t,b)*cond
    return 2*(quad(f,0,b,epsabs=1.e-13)[0]+quad(f,b,15.,epsabs=1.e-14,epsrel=1.e-13)[0])
cuts=[]
for b,c in [(.25,1.),(.75,1.4),(1.,3.),(2.,5.)]:
    for r in [-.9,-.25,0.,.2,.7,.96]:
        d=directclip(b,c,r)
        p1=quad(lambda v:prob(b,c,v),0.,r,epsabs=2.e-13,epsrel=2.e-13)[0]
        cuts.append([b,c,r,d,p1,abs(d-p1)])
R.save('clip','B C rho conditional derivative error',cuts)
R.check('gaussian_clip',R.metric('clipping_error',max(t[-1] for t in cuts))<1.e-11)


# Real and imaginary plane rotations in the induction on outer cluster size.
# The generalized free field has C(p)=(1+p^2)^(-3/4), infinite KL mass,
# and x-space kernel proportional to |x|^(zeta-2) K_(2-zeta)(|x|).
from scipy.special import kv
from functools import lru_cache
from math import cosh
def kernel_values(z):
    a=z[:,None]-z[None,:]
    ii,jj=np.triu_indices(len(z),k=1)
    t=np.sqrt(np.sum(a[ii,jj]**2,axis=1))
    assert min(t.real)>0
    nu=2-.75
    f=(t/2)**(-nu)*kv(nu,t)/(8*pi*pi*gamma(.75))
    c=np.zeros((len(z),len(z)),complex)
    c[ii,jj]=f;c[jj,ii]=f
    return c
def wick_val(z):
    c=kernel_values(z)
    @lru_cache(None)
    def w(i):
        if not i:return 1.
        l=i&(-i);p=l.bit_length()-1
        a=i^l;b=a
        ans=0j
        while b:
            r=b&(-b)
            ans+=c[p,r.bit_length()-1]*w(a^r)
            b=b^r
        return ans
    return w((1<<len(c))-1)
def rot(v,z):
    A=np.eye(4,dtype=complex)
    A[:2,:2]=np.array([[np.cos(z),-np.sin(z)],[np.sin(z),np.cos(z)]])
    return np.einsum('ai,ji->aj',v,A)
def pair(v):
    return np.vstack((np.conjugate(v[::-1])*np.array([-1,1,1,1]),v))
tests=[]
for m in (1,2,3,4,5,6):
    i=np.arange(m)
    base=np.column_stack((1.+.32*i,.27*np.sin(1.3*i),.23*np.cos(i),.3*np.sin(.5*i)))
    for ang in (-.26,.07,.25):
        B=rot(base,ang)
        A=pair(B)
        assert np.min(np.diff(np.r_[0.,B[:,0].real]))>.16
        for y in (0.,.4,1.,2.,3.,4.,5.5,7.):
            a=.037*exp(-y)
            shift=np.array([[a,0.,0.,0.]])
            V=rot(B,1j*y)-shift
            moved=pair(V)
            bare=wick_val(moved)
            exact=wick_val(pair(B-rot(shift,-1j*y)))
            err0=abs(bare/exact-1)
            d=rot(shift,-1j*y)
            ratio=exact.real/float(wick_val(A).real)
            tests.append([m,ang,y,a,np.max(abs(d)),bare.real,bare.imag,exact.real,err0,ratio])
R.save('rotated_clusters','outer real_angle y halfwidth complex_move direct imaginary returned relative ratio_to_no_shift',tests)
R.check('boosted_outer_clusters',R.metric('rotation_wick_error',max(r[-2] for r in tests))<5.e-8)
R.check('uniform_displacement',all(0<r[4]<.038 and 0<r[-1]<2 for r in tests))
induct=[]
for j in range(3,103):
    m=(j-1)//2
    mid=j-2*m
    power=Q(5,2) if mid==1 else Q(15,2)
    err1=Q(5,14);err2=Q(5,42) if mid==2 else err1
    q=4*mid
    assert 2*m<j and mid in (1,2)
    induct.append([j,m,2*m,mid,str(power),q,str(q-power),str(min(err1,err2)),(-1)**((q-1)//4)])
R.save('induction','order ends lower_order clips cost removed_from margin error final_sign',induct)
R.check('induction_closes',all(r[2]<r[0] and Q(r[-3])>0 and Q(r[-2])>0 and (r[3]==1 or r[-1]==-1) for r in induct))
R.done()

