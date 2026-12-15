"""Angular growth in the lognormal laws III and IV. No continuation of
floating point samples. Exact functional forms are compared to real-angle sums.
"""
from bench import *
from math import exp,log,pi,sqrt,cosh,sinh
from scipy.special import kv
import itertools
R=Run('N4-order',614422)
mp.mp.dps=60
xx=[mp.mpf(i)/8 for i in (0,9,19,29)]
pairs=list(itertools.combinations(range(4),2))
parts=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
def val(z,n=23):return mp.nstr(z,n)
def kernel(r):
    def h(n):return mp.mpf(80)/3/mp.factorial(n-1)*(r/2)**(n-2)*mp.besselk(n-2,r)
    a=h(6)+mp.mpf(3)/20*h(4)-r**2/80*h(3)
    b=r**4/1920*h(2)
    return (a+3*b/4,b/4)
kk={(i,j):kernel((xx[j]-xx[i])*3/2) for i,j in pairs}
rr={(i,j):kernel((xx[j]-xx[i])*3) for i,j in pairs}
def line(y):
    w=mp.cosh(4*y)
    k={ij:a+b*w for ij,(a,b) in kk.items()}
    r={ij:a+b*w for ij,(a,b) in rr.items()}
    v=[k[i]*k[j] for i,j in parts]
    z=[r[i]+r[j] for i,j in parts]
    # Work in log scale so the large arguments do not overflow.
    u=sum(z)
    return u+mp.log(sum(v)**2-sum(mp.exp(t-u)*a**2 for t,a in zip(z,v)))
def logiv(y):
    # In the integral for (8.23), v=sqrt(5/(4*u)). Complete the square
    # around the positive saddle. Original real factors stay bounded.
    b=1.25;k=.125/sqrt(2*b)
    p=k*sinh(y)/2
    q=k*cosh(y)
    def f(z):
        v=z+p
        if v<=0:return 0.
        c=35.+4.*np.cos(q*v)+6.*np.cos(k*v)
        return ((v/p)**25*(exp(-z*z)+exp(-(p+v)**2)+
                       c*.5*exp(-v*v-p*p))*exp(-b/v**2))
    a=quad(f,-min(p,13.),13.,epsabs=8.e-14,epsrel=1e-13,points=[0.])[0]
    return (p*p+25*log(p)+log(a)+4*log(cosh(y)*sinh(y))+
            log(4/(4*pi*pi*2**12*b**13)))
by=sum(float(v) for u,v in rr.values())/2
dy=1/2560
R.metric('leading_III',by); R.metric('leading_IV',dy)
grid=[]
for k in range(24,89):
    y=k/4; a=float(line(mp.mpf(y))); b=logiv(y)
    grid.append([y,a,b,a*exp(-4*y),b*exp(-2*y),log(a),log(b)])
R.save('order','y III_log_value IV_log_value III_ratio IV_ratio III_loglog IV_loglog',grid)
f=np.array(grid[-17:])
s=[np.polyfit(f[:,0],v,1)[0] for v in f[:,5:].T]
R.metric('III_slope',s[0]);R.metric('IV_slope',s[1])
R.check('rates',abs(s[0]-4)<1e-9 and abs(s[1]-2)<1e-8)
R.check('constants',abs(grid[-1][3]/by-1)<1e-9 and abs(grid[-1][4]/dy-1)<1e-9)
# Cross-check directly in the original variable for the first rapidities.
direct=[]
for y in [6.,6.25,6.5,6.75]:
    shift=logiv(y)
    def H(z):
        u=mp.exp(z);k=mp.mpf('.125')/mp.sqrt(2*u)
        return (mp.exp(-13*z-u-mp.mpf('1.25')/u-shift)*
              (35+4*mp.cos(k*mp.cosh(y))+4*mp.cosh(k*mp.sinh(y))+6*mp.cos(k))*
               (mp.cosh(y)*mp.sinh(y))**4/(4*mp.pi**2*2**12))
    p=.125*sinh(y)/(2*sqrt(2*1.25))
    middle=log(1.25/p**2)
    z=quad(lambda t:float(H(t)),middle-5,middle+5,points=[middle],epsabs=1e-13,epsrel=1.e-12)[0]
    direct.append([y,shift,z,abs(z-1)])
R.save('saddle','y log_value integral_after_scaling relative',direct)
R.check('shift',R.metric('shift_error',max(v[-1] for v in direct))<1e-10)
# Exact Laurent algebra for the third model; exp(B cos x) gives modified Bessels.
def mul(a,b):
    c={}
    for i,u in a.items():
        for j,v in b.items():c[i+j]=c.get(i+j,mp.mpf(0))+u*v
    return c
ks={ij:{0:a,1:b/2,-1:b/2} for ij,(a,b) in kk.items()}
prod=[mul(ks[i],ks[j]) for i,j in parts]
mix={i:sum(t[i] for t in prod) for i in prod[0]}
zv=[(rr[i][0]+rr[j][0],rr[i][1]+rr[j][1]) for i,j in parts]
fs=[(sum(a for a,b in zv),sum(b for a,b in zv),mul(mix,mix))]+[
    (a,b,{j:-v for j,v in mul(t,t).items()}) for (a,b),t in zip(zv,prod)]
def C3(n):
    return sum(mp.exp(alpha)*w*mp.besseli(abs(n-j),beta)
               for alpha,beta,v in fs for j,w in v.items())
real=[]
for j in range(512):
    z=-2*mp.pi*1j*j/512
    real.append(mp.exp(line(z)))
dft=[]
for n in range(1,10):
    z=C3(n)
    a=mp.re(mp.fsum(real[j]*mp.cos(8*mp.pi*n*j/512) for j in range(512)))/512
    dft.append([n*4,val(z,32),val(a,32),float(abs(z/a-1))])
R.save('fourier','mode III_spectral III_real_sum relative',dft)
R.check('DFT',R.metric('max_dft_error',max(t[-1] for t in dft))<5e-25)
# A line-interval harmonic barrier used for propagating angle estimates to arbitrary configurations.
bar=[]
for h in [mp.mpf(10)**(-i) for i in range(1,13)]:
    b=mp.mpf(1)
    w=(b+h)/(b-h)
    v=mp.acosh(w)
    zig=[abs(mp.re(mp.acosh((6*mp.exp(2j*mp.pi*t/60)-b-h)/(b-h)))) for t in range(60)]
    low=mp.acosh((6-b-h)/(b-h))
    bar.append([float(h),float(v),float(min(zig)),float(low),float(1-v/low)])
R.save('continuation','h value_at_center boundary_min lower_bound power',bar)
R.check('slit',all(q[2]>=q[3]-1e-11 and q[-1]>0 for q in bar) and bar[-1][-1]>.99999)
R.done()

