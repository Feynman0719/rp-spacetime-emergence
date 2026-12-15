"""Model IV. Exact scalar KL squares at all orientations versus a fixed offset.
The Fourier component is quoted per unit mark amplitude and Poisson intensity.
The degree-two diagonal-offset tests are independent of that amplitude.
"""
from bench import *
import math,itertools
from math import exp,pi,sqrt,log,sin,cos
from scipy.special import kve,gamma,kv
from scipy.optimize import brentq
from flint import arb as A,ctx
from functools import lru_cache
R=Run('N4-resolved',614420)
ctx.dps=100
# C_k(T) scaled by exp((2-Z)*T), both with and without the single-particle pole
def kt(k,T,Z):
    es=math.hypot(2,k)
    val=(T/(2*es))**.25*kve(.25,T*es)/(sqrt(pi)*gamma(.75))
    val*=exp(-(Z+k*k/(2+es))*T)
    if Z:
        ew=math.hypot(1,k)
        val+=.5/ew*exp(-T*k*k/(1+ew))
    return val
@lru_cache(None)
def wk(T,r,Z):
    def fun(x):
        k=x/sqrt(T)
        return x*x*kt(k,T,Z)**2*(1+(sin(2*k*r)/(2*k*r) if k*r else 1))
    return quad(fun,0.,np.inf,epsabs=2.e-13,epsrel=3.e-13)[0]/(2*pi*pi*T**1.5)
def conn(T,r):
    s=sqrt(3.)
    def z(j,a):
        t=math.hypot(T,sqrt(a)*r)
        return exp(-(j-1)*T-a*j*r*r/(T+t))/j
    return (z(1.,3)+(z(s,1./3.)+z(s,1.))/3)/16
def total(T,r,Z,eta):
    if not eta:return wk(T,r,Z)
    return wk(T,r,Z)*exp(-(3-2*Z)*T)+eta*conn(T,r)
def qx(T,r,Z,eta):
    if r==0 and eta:
        # Fixed leading exponential cancels. Avoid the loss of 15 digits
        # at large T without removing the Wick or heavier pole terms.
        def rem(u):
            return math.log1p(16*wk(u,0.,Z)*exp(-(3-2*Z)*u)/eta
                              + 2/(3*sqrt(3))*exp(-(sqrt(3)-1)*u))
        return rem(T+.5)-.5*(rem(T)+rem(T+1.))
    a,b,c=[total(T+h,r,Z,eta) for h in (0.,.5,1.)]
    return log(b)-.5*(log(a)+log(c))
grid=[];switch=[]
for Z,r,eta in itertools.product([0,1],[0.,.125,.5,1.,2.],[0.,1.,.001,1e-8]):
    ts=np.arange(.25,44.1,.25)
    vals=[]
    for T in ts:
        v=[total(T+h,r,Z,eta) for h in (0.,.5,1.)]
        q=qx(T,r,Z,eta)
        vals.append(q)
        grid.append([Z,r,eta,T,4-2*Z if not eta else 1,*v,q,-math.expm1(q),wk(T,r,Z),conn(T,r)])
    hits=[j for j,t in enumerate(vals) if t>0]
    if hits:
        h=hits[0];hit=ts[h]
        root=brentq(lambda x:qx(x,r,Z,eta),ts[h-1],hit) if h else np.nan
    else: hit=root=0.
    switch.append([Z,r,eta,hit,root,ts[np.argmax(vals)],-math.expm1(max(vals)),len(hits)])
R.save('gram','pole offset eta T scale scaled_11 scaled_12 scaled_22 log_corr normalized_min wick_own_scale conn_no_eta',grid)
R.save('first','pole offset eta first_sample crossing most_negative_T min_eig negatives',switch)
R.check('all_square_and_free',all((v[-1]==0)==(not v[1] or not v[2]) for v in switch))
# Area under the equal-time Wick integral checked with position-space angular averaging.
def cx(t,Z):
    return (Z*kv(1,t)/(4*pi*pi*t)
            +(t/4)**(-1.25)*kv(1.25,2*t)/(8*pi*pi*gamma(.75)))
pos=[]
for Z,T,r in itertools.product([0,1],[1.,5.],[0.,1.,2.]):
    z,w=np.polynomial.legendre.leggauss(84)
    def integr(y):
        q=T*T+y*y+r*r
        return y*y*(cx(math.hypot(T,y),Z)**2+
                    np.dot(w/2,cx(np.sqrt(q-2*r*y*z),Z)*cx(np.sqrt(q+2*r*y*z),Z)))
    a=4*pi*quad(integr,0,np.inf,epsabs=1.e-29,epsrel=5.e-13)[0]*exp((4-2*Z)*T)
    t=wk(T,r,Z)
    pos.append([Z,T,r,t,a,abs(a/t-1)])
R.save('wick','pole T offset spectral configuration relative',pos)
R.check('independent_position',R.metric('max_wick_error',max(v[-1] for v in pos))<1.e-11)
# Heat-integral to mass-shell comparison for an arbitrary fixed r.
basis=[]
for T,r in itertools.product([.4,2.,5.,9.,16.],[0.,1.,2.]):
    def f(x):
        u=exp(x)
        return pi**2*exp(-u-x+T)*(4*pi*u)**1.5/(128*pi**4)*(
           exp(-(T*T+3*r*r)/(4*u))+
           (exp(-(3*T*T+r*r)/(4*u))+exp(-(3*T*T+3*r*r)/(4*u)))/3**1.5)
    w=quad(f,-18,8,epsabs=2.e-14,epsrel=6.e-14)[0]
    t=conn(T,r)
    basis.append([T,r,w,t,abs(t/w-1)])
R.save('connection','T offset heat closed_form relative',basis)
R.check('independent_heat',R.metric('max_heat_error',max(v[-1] for v in basis))<1.e-11)
# Arb upper bound: 0 <= W <= 2*C(T)*C_{k=0}(T), no numerical integration in sign certificate
def cf(j,m,t,n):
    return 2*(t/(2*m))**(j-A(n)/2)*(m*t).bessel_k(j-A(n)/2)/((4*A.pi())**(A(n)/2)*j.gamma())
def high(t,z,n):
    return z*cf(A(1),1,t,n)+cf(A(3)/4,2,t,n)
def J(t,r):
    w=A(3).sqrt()
    return ((-(t*t+3*r*r).sqrt()).exp()+
         ((-w*(t*t+r*r/3).sqrt()).exp()+(-w*(t*t+r*r).sqrt()).exp())/(3*w))/16
def fmt(z):return z.str(32,radius=True)
cert=[];certs=[]
for Z,T,r,eta in itertools.product([0,1],[20,32,48],[1,2],['1','.001','1e-8']):
    lower=[]; upper=[]
    for j in range(3):
        t=A(T)+A(j)/2
        lower.append(t.exp()*A(eta)*J(t,A(r)))
        upper.append(lower[-1]+2*t.exp()*high(t,Z,4)*high(t,Z,1))
        certs.append([Z,T,r,eta,j,fmt(lower[-1]),fmt(upper[-1]),total(T+j/2,r,Z,float(eta))])
        assert lower[-1]>0 and upper[-1]>lower[-1]
    lo=1-upper[1]/(lower[0]*lower[2]).sqrt()
    hi=1-lower[1]/(upper[0]*upper[2]).sqrt()
    check=hi<0
    actual=-math.expm1(qx(T,r,Z,float(eta)))
    assert float(lo)-1e-13 < actual < float(hi)+1.e-13
    cert.append([Z,T,r,eta,fmt(lo),fmt(hi),int(check),actual])
R.save('cert','pole T offset eta eig_lower eig_upper strictly_negative numerical',cert)
R.save('bounds','pole T offset eta j lower upper numerical',certs)
R.check('certified',all(v[-2] for v in cert if v[1]==48))
R.metric('certificates',sum(v[-2] for v in cert))
asym=[]
with mp.workdps(68):
    for r,T in itertools.product([.125,.5,1.,2.],[60,600,6000,60000,600000]):
        def w(z):
            s=mp.sqrt(3);z=mp.mpf(z)
            return (mp.exp(z-mp.sqrt(z*z+3*r*r))+(mp.exp(z-s*mp.sqrt(z*z+r*r/mp.mpf(3)))+
                  mp.exp(z-s*mp.sqrt(z*z+r*r)))/(3*s))/16
        q=mp.log(w(T+.5))-(mp.log(w(T))+mp.log(w(T+1)))/2
        obs=float((T+.5)**3*q); pred=3*r*r/8
        asym.append([r,T,obs,pred,abs(obs/pred-1)])
R.save('limit','offset T scaled_log_corr prediction relative',asym)
R.check('limit',max(v[-1] for v in asym if v[1]==600000)<1.e-9)


# Bounded fourth-moment tilt. Exact moments checked by Gaussian quadrature.
gx,gw=np.polynomial.hermite_e.hermegauss(72);gw/=sqrt(2*pi)
def tilt(x):return (np.exp(2.)*np.cos(2*x)-4*np.exp(.5)*np.cos(x)+3.)/12.
u=[(i,np.dot(gw,tilt(gx)*gx**i),int(i==4)) for i in range(5)]
R.save('tilt','degree quadrature formula',u)
R.check('tilt',max(abs(a-b) for i,a,b in u)<6.e-14)
p=list(itertools.combinations(range(4),2))
tri=list(itertools.combinations(range(4),3))
def geom(X):
    s=X-X.mean(axis=0)
    D=(s*s).sum()
    H=1.
    for a,b in p:
        H*=sum(((X[j,a]-X[i,a])*(X[k,b]-X[i,b])-
                (X[k,a]-X[i,a])*(X[j,b]-X[i,b]))**2 for i,j,k in tri)
    return H,D,np.array([X[i]-X[j] for i,j in p]).reshape(-1)
def rot(X,t):
    y=X.copy()
    y[:,:2]=X[:,:2]@np.array([[cos(t),sin(t)],[-sin(t),cos(t)]])
    return y
# use y=D/(2u); 12 extra powers of u^-1 from the homogeneous tensor H
nu=.125
def response(params):
    H,D,delta=params
    if not H:return 0.
    const=H/(128*4*pi**2*2**12)*(2/D)**13
    def fun(y):
        return exp(-D/(2*y)-y)*y**12*(25.+np.cos(nu*delta*sqrt(y/D)).sum())
    return const*quad(fun,0.,np.inf,epsabs=1.e-9,epsrel=6.e-13)[0]
def mixed(t):
    c,s=cos(t),sin(t)
    H2=128*c**4*s**4
    D=2.5
    fact=H2/(128*4*pi**2*2**12)
    def ang(x):
        k=nu/sqrt(2*x)
        return 35+4*cos(k*c)+4*cos(k*s)+6*cos(k)
    def fun(y):
        x=exp(y)
        return exp(-13*y-x-1.25/x)*ang(x)
    return fact*quad(fun,-14.,8.,epsrel=7e-13,epsabs=5.e-8)[0]
# Exactly one pair aligned to e3. The two free points have distinct projections.
X=np.array([[0.,0,0,0],[0,0,0,1],[1,0,1,2],[0,1,1,3]])
Y=np.array([[0.,0,0,0],[0,0,1,0],[1,0,0,0],[1,0,0,1]])
rows=[];gap=[]
for i in range(97):
    t=(pi/2)*i/96
    x=rot(X,t)
    a=response(geom(x))
    s2=mixed(t)
    def mfd(h):
        d=Y.copy()
        d[0,1]=h
        return response(geom(rot(d,t)))
    def diff(h):return (mfd(h)+mfd(-h))/h**2
    fd=(4*diff(.00025)-diff(.0005))/3
    rows.append([i,t,geom(x)[0],a,s2,fd,abs(fd-s2)])
R.save('angles','index angle tensor axis_pair second_jet finite_difference absolute',rows)
R.check('jet',R.metric('max_scaled_jet',max(v[-1] for v in rows)/max(v[4] for v in rows))<2e-10)
R.check('separated_axis',rows[0][3]>1e-10 and abs(rows[48][3])<1e-25)
R.say('angle values',rows[0],rows[48])
# DFT consistency. Independent analytic lower bound for the eight-fold coefficient.
ha=[]
for num in (24,48,96):
    for m in range(0,21,4):
        a,b=[sum(v[j]*cos(m*v[1]) for v in rows[:-1:96//num])/num for j in (3,4)]
        ha.append([num,m,a,b])
R.save('angular_modes','samples mode axis_pair second_jet',ha)
cf8=next(v[3] for v in ha if v[0]==96 and v[1]==8)
L=128/(128*4*pi**2*2**12)
# cos^4 sin^4 = (3-4 cos 4t+cos 8t)/128. Sum of squared coordinate differences is 10.
integ=lambda n:2*1.25**(-n/2)*kv(n,sqrt(5))
lower=L*(49*integ(13)/256-2.5*nu**2*integ(14)/16)
R.say('Eighth harmonic',cf8,'lower bound',lower)
R.check('jet_mode8',cf8>lower>0 and max(abs(v[3]-cf8) for v in ha if v[1]==8)<1e-12)
# Direct checks on the seven two-cluster partitions, all coordinate pairs and B4 symmetry.
zero=[]
for pair in p:
    for mask in range(1,8):
        z=R.rng.normal(size=(4,4))
        z[:,pair]=np.array([[int(bool((1<<i)&mask)),2*int(bool((1<<i)&mask))] for i in range(4)])
        val=geom(z)[0]
        zero.append([*pair,mask,val])
R.save('binary','a b mask H',zero)
R.check('projected_zeros',all(r[-1]==0. for r in zero))
test=R.rng.integers(-4,5,(4,4))
def h_int(x):
    return math.prod(sum(((int(x[j,a])-int(x[i,a]))*(int(x[k,b])-int(x[i,b]))-
                (int(x[k,a])-int(x[i,a]))*(int(x[j,b])-int(x[i,b])))**2 for i,j,k in tri) for a,b in p)
d=h_int(test)
assert d>0
R.check('B4',all(h_int(test[:,per]*np.array(sig))==d for per in itertools.permutations(range(4)) for sig in itertools.product((-1,1),repeat=4)))
R.check('permutations',all(h_int(test[list(per)])==d for per in itertools.permutations(range(4))))
R.done()

