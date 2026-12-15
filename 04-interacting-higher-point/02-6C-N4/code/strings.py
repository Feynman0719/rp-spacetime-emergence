"""Deterministic audits of the real string criterion.
These computations test exact identities and estimated orders. No finite sample
of moments implies a hypothesis uniform in the moment order.
"""
from bench import *
from math import pi,log,cosh,sinh,sqrt,exp,sin,cos,asinh,atan2,tanh
from fractions import Fraction as Q
from scipy.special import roots_legendre,kv,kve
import sympy as sp
R=Run("N4-strings",614413)

# I. Exact dyadic deficit expansion. D=pi/2 - |Im w|, normalized by pi/2.
def stages(d):
    j=0
    while d<1:
        chi=Q(1,(j+2)**2)
        step=min(1-d,(1-chi)*d)
        yield j,d,step,d-step,d+step
        d+=step;j+=1
rows=[]
for power in [1,2,3,5,10,20,50,100,250]:
    e=Q(1,2**power)
    levels=list(stages(e));k=len(levels)
    high=min(t[3] for t in levels)
    var=Q(0);cost=0
    for j,d,h,f,l in levels:
        assert f>0 and d<=l<=1 and (l+f)==2*d and d>=e*2**j/2
        assert 3*var<=d*d
        var+=h*h
        assert 3*var<=l*l
        cost+=2.**(-1-j)*(1+sqrt(float(var))+log(1+sqrt(float(var))/float(f)))
    rows.append([power,k,float(e*2**k),float(high/e),float(var),cost])
R.save("width","minus_log2 start_to_real points_ratio high_ratio variance outer_loss",rows)
R.check("exact_dyadic_growth",all(1<=t[2]<=4 and t[3]>.04 for t in rows))
R.check("bounded_outer_loss",all(t[-1]<5 and t[4]<=1 for t in rows))
# II. Poisson kernel at the center of a strip. Check both sine/cosine characteristics
# and a logarithmic potential, a separate harmonic function.
def pois(x):return 0.5/np.cosh(pi*x/2)
w=[]
for h in (.01,.15,.55,.9):
    def mean(f):return quad(lambda x:f(h*x)*pois(x),-32,32,epsabs=2.e-13,epsrel=2.e-13,limit=250)[0]
    mass=mean(lambda x:1.); v=mean(lambda x:x*x)
    for t in (0.,.2,1.,2.,4.):
        c=mean(lambda x:cos(t*x))*cosh(t*h)
        # log |z-3i| is harmonic in the strip.
        z=mean(lambda x:.25*log((((t+x)**2+(3-h)**2)*((t+x)**2+(3+h)**2))))
        w.append([h,t,mass,v/h**2,c,abs(z-.5*log(t*t+9))])
R.save("strip","width freq mass ratio_var relative_CF logarithmic_error",w)
R.check("harmonic_measure",R.metric("max_strip_error",max(max(abs(z-1) for z in r[2:5]+[1+r[5]]) for r in w))<3.e-11)
# III. Shifted conformal curve and all recursion inputs. Stable at large imaginary angles.
p=[];walk=[]
for angle in [0.,.32,-.82,1.35,-1.53]:
    a=cos(angle);b=sin(angle)
    for y in [0.,.1,.8,1.,2.,3.,4.,6.,8.,10.,15.,20.,25.,35.,50.]:
        d=exp(-y);yp=y+.5*log(2-d*d);r=.5*sqrt(2-d*d)
        ep=.1*a*d;ta=.5*a*d;s0=.5*b*d
        u=np.arctanh(b/cosh(yp))
        lam=atan2(a,sinh(yp))
        # exp(+- yp)*exp(+-i angle) are the two null coordinates after shift.
        W=complex(u,pi/2-lam)
        if y<10:
            tt=ta+r/np.cosh(W);xx=s0+r*np.tanh(W)
            dt=abs(tt-(a*cosh(y)-1j*b*sinh(y)))/cosh(y)
            dx=abs(xx-(b*cosh(y)+1j*a*sinh(y)))/cosh(y)
        else:
            dt=abs(r*exp(-yp)/d-.5);dx=abs(r*exp(yp)*d-(1-d*d/2))
        v=lam;K=0;worst=0.;var=0.;loss=0.
        while v<pi/2:
            al=min(pi/2-v,v*(1-(K+2.)**-2))
            high=v-al
            assert high>0
            var+=al*al
            # Jensen on log(1+|sinh(U)|/sin(high)), E|U|<=|u|+sqrt(variance).
            m=abs(u)+sqrt(var)
            term=m+log(1+m/sin(high))
            loss+=2.**(-K)*term
            v1=min(pi/2,v+al)
            walk.append([angle,y,K,v,al,high,v1,var,term])
            worst=max(worst,sqrt(var)/v)
            v=v1;K+=1
        p.append([angle,y,r,u,lam,abs(u)/lam,ep,K,2**K*ep,worst,loss,dt,dx])
R.save("curve","angle y r u deficit rel eps depth scaled_length spread loss t_error x_error",p)
R.save("walk","angle y level deficit halfwidth high next variance bound",walk)
R.check('shift_identity',R.metric('shift_error',max(max(x[-2:]) for x in p))<1.e-10)
R.check('angle_cost',R.metric('log_loss_envelope',max(z[-3] for z in p))<15 and
      max(z[9] for z in p)<=2/sqrt(3)+2e-15 and max(z[8] for z in p)<1.)
# IV. Direct logarithmic mean estimate at finite heights, both sides of the cut, actual KL states.
def kernel(mu,x):
    r=2*x
    return mu*kv(1,mu*r)/(4*pi*pi*r)
node,wt=roots_legendre(24);mu=np.r_[1.,np.sqrt(4.5+.5*node)];wt=np.r_[1.,.2*wt]
def var(t):return float(np.dot(kernel(mu,t),wt))
auds=[]
for angle in [-1.41,0.,.93]:
    a=cos(angle);b=sin(angle)
    for y in (.3,1.,4.,7.,11.):
        d=exp(-y);yp=y+.5*log(2-d*d);r=.5*sqrt(2-d*d)
        ep=.1*a*d;ta=.5*a*d;s0=.5*b*d
        u=np.arctanh(b/cosh(yp))
        lam=atan2(a,sinh(yp))
        for off in [0.,-1.1,1.,4.,-5.]:
            h=min(pi/2-lam,lam*.75)
            hi=lam-h
            U=u+h*off
            # rho^2 = (Re t - eps)^2 - (Im x)^2, evaluate with positive factors.
            E=r*sin(hi)
            f=E/(cosh(U)+abs(cos(hi)))
            q=E/sqrt(sinh(U)**2+sin(hi)**2)
            g=q*q/f
            sq=(ta-ep+f)*(ta-ep+g)
            x=var(sqrt(sq));lim=var(q)
            auds.append([angle,y,off,h,hi,q,sq,x,lim,x/lim])
R.save("leg","angle y offset halfwidth high rho shifted_sq norm_sq bound ratio",auds)
R.check('outer_KL',max(t[-1] for t in auds)<=1+1.e-13 and min(t[-1] for t in auds)>=0.)

# V. Real filtered point samples. Check two Fourier formulas and all reproduced moments.
# Kernel in x=cos(theta) uses the second-kind polynomials U_j.
testing=[];compare=[]
for M in (2,4,8,16,32,64,128,256,512,1024):
    # midpoint rule on sines with a grid longer than 4M
    N=8*M+1
    t=(np.arange(N)+.5)*pi/N
    def Fejer(x,n):
        return n*(np.sinc(n*x/(2*pi))/np.sinc(x/(2*pi)))**2
    def V(x):return 2*Fejer(x,2*M)-Fejer(x,M)
    k=(V(t-pi/2)-V(t+pi/2))/(2*pi)
    q=np.sin(t)*pi/N
    L1=np.sum(q*abs(k));L2=sqrt(np.sum(q*k*k))
    from scipy.fft import dst
    moment=(dst(k,type=2)*pi/(2*N))[:M]
    expect=np.array([0,1,0,-1])[np.arange(1,M+1)%4]
    defect=max(abs(moment-expect))
    j=np.arange(1,2*M)
    c=np.array([0,1,0,-1])[j%4]*np.minimum(1,2-j/M)
    for m in [2,3,N//2-1,N//2,N-1]:
        v=(2/pi)*np.dot(c,np.sin(j*t[m]))
        compare.append([M,m,k[m],v,abs(k[m]-v)/M])
    testing.append([M,N,L1,L2,L2/sqrt(M),defect,M**2])
R.save("reproduce","M grid L1 L2 scaled_L2 max_error tensor_scale",testing)
R.save('two_formulas','M node filter sine_series scaled_error',compare)
R.check("moments",R.metric("moment_error",max(x[-2] for x in testing))<1.e-10)
R.check("filter",max(t[-1] for t in compare)<1.e-10 and max(t[2] for t in testing)<6 and max(t[4] for t in testing)<2)
# Telescoping estimate with exponent D=2-gamma. At gamma=1/2 critical alpha=1.
gain=[]
for gamma in (.05,.25,.5,.75,1.):
    for alpha in (0.,.1,.5,1.,1.5,1.99,2.,2.5):
        d=2-gamma
        for N in (4,8,32,128,512,2048):
            p=4*N
            gain.append([gamma,alpha,N,p,p-d*N,d*2+alpha,2*gamma-alpha, int(alpha<2*gamma)])
R.save('budget','gamma alpha order reproduction geometric_margin exponent slack below',gain)
R.check('telescoping_margin',all(t[4]>=2*t[2] and abs(t[5]+t[6]-4.)<1.e-12 for t in gain))
# Gaussian bound on 2N real strings. Compare exact Wick sum for small N to the row-sum estimate.
from functools import lru_cache
wick=[]
for u0 in [0.,.5,1.5]:
    for N in [2,3,5,9]:
        h=1/(2*N-1)
        X=np.zeros((2*N,3));X[:,0]=np.arange(2*N)*h;X[[0,-1],1]=u0
        distances=np.sqrt(np.sum((X[:,None,:]-X[None,:,:])**2,axis=2))
        C=np.array([[var(d/2) if d else 0. for d in row] for row in distances])
        @lru_cache(None)
        def Wick(z):
            if not z:return 1.
            return sum(C[z[0],z[i]]*Wick(z[1:i]+z[i+1:]) for i in range(1,len(z)))
        w=Wick(tuple(range(2*N)))**(1/(2*N))
        row=max(np.sum(C,axis=1))**.5
        kg=(1.4/12)**.5/h
        wick.append([u0,N,h,w,row,kg,w*h,w*h**4])
R.save('gaussian','offset N spacing root rowsum continuum_bound rescaled criterion',wick)
R.check('positive_strings',all(0<=t[3]<=t[4]<=t[5] for t in wick))
# Nonergodic example with A=exp(mu^2), P~exp(-mu^4); pair adjacent points in a single sector.
# Lower bound from the real mass interval [sqrt(N/2),sqrt(N/2+1)].
rare=[]
for N in [2**j+1 for j in range(1,16)]:
    x=N/2;lo=sqrt(x);hi=sqrt(x+1);h=1/(2*N-1)
    # log contribution from A^N times prior >= N^2/4 - 1. Normalization constant >1.
    log_lower=(log(hi-lo)+N*N/4-1+N*log(kernel(hi,h/2)))/(2*N)+4*log(h)
    rare.append([N,h,lo,hi,log_lower])
R.save('rare','N spacing mu_min mu_max log_scaled_lower',rare)
R.check('adverse_control',rare[-1][-1]>1000)
# Actual Wick kernels at complex angles. Homogeneous S2=1/(4 pi^2 x^2)
# is a massless boundary control; use the requested gapped continuum plus pole here.
from functools import lru_cache
@lru_cache(None)
def wick_rules(size):
    if size==0:return ((),)
    out=[]
    for b in range(1,size):
        re=[j for j in range(1,size) if j!=b]
        for p in wick_rules(size-2):
            out.append(((0,b),)+tuple((re[i],re[j]) for i,j in p))
    return tuple(out)
def corr(points):
    values={}
    for i,j in product_pairs(len(points)):
        vec=points[i]-points[j];d=np.sqrt(np.sum(vec*vec))
        assert d.real>0.
        values[i,j]=var_complex(d)
    return sum(np.prod([values[a,b] for a,b in pattern]) for pattern in wick_rules(len(points)))
from itertools import combinations
def product_pairs(n):return combinations(range(n),2)
def var_complex(d):return np.dot(mu*kv(1,mu*d),wt)/(4*pi*pi*d)
def conjugate(v):
    q=v[::-1].copy().conjugate()
    q[:,0]*=-1
    return q
def norm_w(v):
    x=corr(np.concatenate((conjugate(v),v)))
    assert abs(x.imag)/max(1.,abs(x))<1.e-9 and x.real>0.
    return sqrt(x.real)
def gap(w,r,eps):
    return np.array([3*eps+r/np.cosh(w),eps*.7+r*np.tanh(w),.4,-.1],complex)
def state(w,m,r,eps):
    x=np.zeros((m+1,4),complex)
    x[:m,0]=np.arange(1,2*m,2)*eps
    x[m]=x[m-1]+gap(w,r,eps)
    return x
def inner(a,b):return corr(np.concatenate([conjugate(a),b]))
recut=[]
for v in (.17,.69,1.31,1.52):
    for u in (-.5,.15,.7):
        for m in (1,2,4):
            eps=.02;r=1.75
            h=.9*min(v,pi/2-v)
            a,b=u+1j*(v-h),u+1j*(v+h)
            low,high=state(a,m,r,eps),state(b,m,r,eps)
            left=state(a,2*m,r,eps)
            right=np.array([gap(b,r,eps)])
            right[0,0]-=eps
            old=inner(low,high)
            new=inner(left,right)
            # Wick recurrence for the big diagonal, to avoid enumerating 17!! pairings
            def row_norm(V):
                q=np.concatenate([conjugate(V),V])
                pairs=list(product_pairs(len(q)))
                d=np.array([q[i]-q[j] for i,j in pairs])
                p=np.sqrt(np.sum(d*d,axis=1))
                assert min(p.real)>0.
                D=mu[:,None]*p
                C=np.sum((wt*mu)[:,None]*kv(1,D),axis=0)/(4*pi*pi*p)
                W=np.zeros((len(q),len(q)),complex)
                i,j=zip(*pairs);W[i,j]=C
                @lru_cache(None)
                def rec(k):
                    if not k:return 1.
                    first=k&-k
                    i=first.bit_length()-1
                    rest=k^first;l=rest;val=0j
                    while l:
                        elem=l&-l
                        val+=W[i,elem.bit_length()-1]*rec(rest^elem);l=l^elem
                    return val
                H=rec(2**len(q)-1)
                assert H.real>0 and abs(H.imag)<1.e-8*abs(H)
                return sqrt(H.real)
            a1=row_norm(left)
            h1=norm_w(right)
            norm0=norm_w(state(u+1j*v,m,r,eps))
            recut.append([m,u,v,h,abs(old),abs(old-new)/abs(old),a1,h1,abs(new)/(a1*h1),norm0])
R.save("cuts","m u v h original recut_relative double_leg_norm outer_norm cauchy_ratio center_norm",recut)
R.check("Wick_recut",R.metric("recut_error",max(t[5] for t in recut))<1.e-10)
R.check("Wick_complex_cauchy",max(t[8] for t in recut)<1+1.e-10 and min(t[8] for t in recut)>0.)
# Non-ergodic comparison: A=e+Exp(1), mu=sqrt(log A). E[A^N] is given by recurrence.
import math
comp=[]
for j in [1,2,4,8,16,32,64,128,256,512,1024]:
    # E[(e+Exp(1))^j]=j! sum_{l=0}^j e^l/l!
    L=math.lgamma(j+1)+log(sum(exp(l-math.lgamma(l+1)) for l in range(j+1)))
    test=exp(L/(2*j))
    # ||normal||_{2j}
    normalized=exp((math.lgamma(2*j+1)-j*log(2)-math.lgamma(j+1))/(2*j))
    comp.append([j,L,test,normalized,test*normalized,test*normalized/j])
R.save('thin','j log_amplitude_moment amplitude_root gaussian_root product ratio_j',comp)
R.check('thin_tails',max(z[-1] for z in comp)<3.)
R.done()
