"""Two length scales. A conditional Gaussian compensation keeps the whole
KL two-point function. No isotropic connected fourth cumulant. The tilted law
can have infinite moment-growth index. All Gram signs below are Arb certified.
"""
from bench import *
from flint import arb as A,ctx
import math,itertools
from collections import Counter
from functools import lru_cache
from scipy.special import ive
R=Run('N4-contrast',614423)
ctx.dps=90
R.say('Arb dps',ctx.dps)
def show(x,k=33):return x.str(k,radius=True)
# Direction set represented as integer multiples of 1/2 and 1/sqrt(2).
e=np.eye(4,dtype=int)
dirs=[(s*e[i],1) for i in range(4) for s in (1,-1)]
dirs+=[(np.array(v),2) for v in itertools.product((1,-1),repeat=4)]
dirs+=[(v*e[i]+w*e[j],3) for i,j in itertools.combinations(range(4),2) for v,w in itertools.product((1,-1),repeat=2)]
rays=np.array([v/([0,1,2,math.sqrt(2)][d]) for v,d in dirs])
# Check every square monomial of total degree <= 8 (signed coordinates).
def df(i):return math.prod(range(1,2*i,2))
from fractions import Fraction as F
res=[]
for i in itertools.product(range(5),repeat=4):
    if sum(i)>4:continue
    fact=sum(F(math.prod(int(v[j])**(2*a) for j,a in enumerate(i)),[0,1,4,2][d]**sum(i)) for v,d in dirs)/48
    true=F(math.prod(map(df,i)),math.prod(4+2*a for a in range(sum(i))))
    res.append([*i,sum(i)*2,str(fact),str(true),float(fact-true)])
R.save('design','a b c d degree value sphere difference',res)
R.check('degree7',all(t[-1]==0 for t in res if t[4]<8) and any(t[-1] for t in res if t[4]==8))
# Explicit bound on the compensation and on the fourth tilt
K=128*8*(2*A.pi())**2*2**12*45*1849
B=12*32**6*A(math.factorial(12)).sqrt()*256/24
ell=(A(2).exp()+4*(A(1)/2).exp()+3)/12
amp=A('1e-9');tau=A('1e-18')
R.say('bound frame',show(K),'tilt',show(B),'after scaling',show(K*amp**2),show(tau*B*ell))
R.check('bounds',K*amp**2<A('.00002') and tau*B*ell<A('.005'))
nu=A(1)/4
ku=sum(math.comb(12,j)*(A(9)/2+j).gamma() for j in range(13))
kt=1+2*nu**2+3*nu**4
c=amp**4*tau*(-A.pi()**2/2).exp()*A.pi()**2*A.pi().sqrt()/(4*64*ku*kt)
R.say('mass_u',show(ku),'mass_t',show(kt),'coefficient',show(c))
R.metric('coefficient',float(c))
def sphere(l2):
    z=l2*nu**2/4
    return (-z).exp()*(z.bessel_i(0)+z.bessel_i(1))
@lru_cache(None)
def counts(n):
    # Embedded in the first plane. e3 lies on a transverse axis.
    u=e[0] if not n else e[0]-e[1]
    return Counter((int(v@u),int(v@e[3]),d) for v,d in dirs)
@lru_cache(None)
def jj(n,k,x):  # t=k/2, spatial offset=x/2.
    t=A(k)/2;d=A(x)/2
    if n:t=t/A(2).sqrt()
    s=A(0)
    for (a,b,v),num in counts(n).items():
        s+=num*(-nu**2*(a*t+b*d)**2/(2*[0,1,4,2][v])).exp()
    return s/48-sphere(A(k*k+x*x)/4)
@lru_cache(None)
def KL(Z,x4):
    t=A(x4).sqrt()/2
    return ((Z*t.bessel_k(1)/t if Z else 0)+(1+2*t)*(-2*t).exp()/t**3)/(4*A.pi()**2)
@lru_cache(None)
def base(Z,k):
    g=lambda x:KL(Z,k*k+x*x)
    return g(0)**2+g(2)**2,g(1)*g(3)+g(1)*g(5),g(0)**2+g(4)**2
@lru_cache(None)
def high(n,k):
    J=jj(n,0,2)+jj(n,0,4)+jj(n,k,1)*2+jj(n,k,3)+jj(n,k,5)
    S=A(k*k+14).sqrt()/2
    return J,1296*c*J*(-S).exp()
data=[];first=[];bounds=[];box=[]
for n,Z in itertools.product(range(2),range(2)):
    for eta in ['1','-1','1e-12','-1e-12','0']:
        cut=0
        for k in range(2,401):
            T=A(k)/2
            a,b,d=base(Z,k)
            J,h=high(n,k)
            corr=b/(a*d).sqrt()
            assert 0<corr<1
            crit=((a*d).sqrt()-b)/h if h>0 else (-(a*d).sqrt()-b)/h
            off=b+A(eta)*h; raw=1-abs(off)/(a*d).sqrt()
            sign=1 if raw>0 else (-1 if raw<0 else 0)
            assert sign and sign*(a*d-off**2)>0
            if sign==-1 and not cut:
                cut=k
                first.append([n,Z,eta,k/2,show(raw),show(1-corr),show(crit),show(J)])
            data.append([n,Z,eta,k/2,float(J),float(corr),float(h/(a*d).sqrt()),float(raw),sign])
            if k in (2,80,200,240,320,360,400) or (cut>0 and k==cut):
                bounds.append([n,Z,eta,k/2,show(a),show(b),show(d),show(h),show(off),show(a*d-off**2),show(raw),sign])
        R.say('first negative',n,Z,eta,cut/2)
        assert (cut==0)==(eta=='0')
        if not cut:continue
        # Replace each point by any nonnegative normalized smooth bump
        # of radius 1e-8. All Wick products are bounded directly.
        k=cut+16
        J,h=high(n,k)
        T=A(k)/2;R0=A(k*k+14).sqrt()/2;z=A('1e-8')
        M=10*z*(T+4)
        assert J>6*z and M<1
        lb=(2-M)**2*(3-M)**2*(6-M)**2
        W=T-2*z
        C=((Z*W.bessel_k(1)/W if Z else 0)+(1+2*W)*(-2*W).exp()/W**3)/(4*A.pi()**2)
        upper=8*C**2+12*c*abs(A(eta))*M**6*(-W).exp()
        lower=2*c*abs(A(eta))*lb*(J-6*z)*(-R0-2*z).exp()
        assert lower>upper
        box.append([n,Z,eta,k/2,'1e-8',show(upper),show(lower),show(upper-lower)])
R.save('scan','normal Z eta T J wick_corr perturbation normalized_min sign',data)
R.save('first','normal Z eta T normalized_min wick_min eta_plus_crit J',first)
R.save('cert','normal Z eta T G11 wick12 G22 signal G12 det normalized_min sign',bounds)
R.save('smooth','normal Z eta T radius upper lower witness_upper',box)
R.check('Gram',len(first)==16 and all(v[-1]==1 for v in data if v[2]=='0'))
R.check('smooth',len(box)==16)
# Negative-control law with the same two-point function. Verify equal internal
# lengths exactly in many configurations independent of the temporal center.
def geom(x):
    a=x-x.mean(0)
    p=np.array([x[i]-x[j] for i,j in itertools.combinations(range(4),2)])
    t=(p*p).sum(1)
    return np.prod((t[:3]-t[-1:-4:-1])**2), (a*a).sum(), p
def phi4(x):
    H,S,p=geom(x)
    z=(p*p).sum(1)/64
    out=np.exp(-(p@rays.T)**2/32).mean(1)-ive(0,z)-ive(1,z)
    return H,out.sum(),H*out.sum()*np.exp(-math.sqrt(S))
qd=[];dd=[]
for n in range(2):
    nx=e[0].copy().astype(float) if n==0 else (e[0]-e[1])/math.sqrt(2)
    for k in (10,50,200,350,450):
        y=np.array([-nx*k/4-e[3]*.5,-nx*k/4+e[3]*.5,nx*k/4,nx*k/4+2*e[3]])
        hh,j,b=phi4(y)
        z1,z2=high(n,k)
        qd.append([n,k/2,hh,j,float(z1),b,float(z2/c),abs(j-float(z1))])
for _ in range(144):
    q=R.rng.integers(-8,9,4)
    w=R.rng.integers(-8,9,4)
    v=R.rng.integers(1,5,4)
    x=np.array([q,q+v,w,w+R.rng.permutation(v)])
    a=geom(x)[0];dd.append([*v,*q,*w,a])
R.save('control','v0 v1 v2 v3 q0 q1 q2 q3 w0 w1 w2 w3 factor',dd)
R.save('geometry','normal T H J_float J_arb connected_float connected_arb err',qd)
R.check('geometry',max(t[-1] for t in qd)<1.e-13 and max(abs(t[2]-1296) for t in qd)<1.e-7 and all(r[-1]==0 for r in dd))

# Exact spherical reduction, independent quadrature of the tilt and scale law.
grid=np.array([[0.,0,0,0],[6,5,0,3],[2,4,7,-1],[12,-5,1.,-3]])
angles=[];modes=[]
for num in (128,256):
    samples=[]
    for i in range(num):
        t=i*2*math.pi/num
        g=grid.copy()
        g[:,:2]=grid[:,:2]@np.array([[math.cos(t),math.sin(t)],[-math.sin(t),math.cos(t)]])
        h,j0,yy=phi4(g)
        angles.append([num,i,t,h,j0,yy])
        samples.append(j0)
    coeff=np.fft.fft(samples)/num
    modes.extend([[num,j,coeff[j].real,coeff[j].imag,abs(coeff[j])] for j in range(0,34)])
R.save('angles','n i theta P J divided_by_scale',angles)
R.save('harmonics','n order Re Im abs',modes)
R.check('B4_fourier',max(v[-1] for v in modes if v[1]%4)<1.e-13 and
    min(v[-1] for v in modes if v[1]==8)>1e-6)
ii=[]
for x in [1,2,8,13,23,47,100,250]:
    sphere0=quad(lambda s:4/math.pi*math.cos(s)**2*math.exp(-(x*math.sin(s))**2/32),
                 0,math.pi/2,epsabs=5.e-14,epsrel=1.e-13)[0]
    q=sphere(A(x*x))
    # u=w^2, the common exp(-x) has been divided out.
    zz=quad(lambda w:2*math.exp(-(w-x/(2*w))**2)/math.sqrt(math.pi),
            0,math.sqrt(x/2)+14,points=[math.sqrt(x/2)],epsabs=5.e-14,epsrel=1.e-13)[0]
    ii.append([x,sphere0,float(q),abs(float(q)-sphere0),zz,abs(zz-1)])
R.save('integrals','x sphere_quad sphere_bessel absolute scale_quad relative',ii)
R.check('quadrature',max(max(i[3],i[5]) for i in ii)<2.e-13)
# Sharp lower bound at the slowest detection for one polarity.
R.metric('separation_max',max(v[3] for v in first))
# Matched kurtosis with very rapid growth. Avoid forming the moments.
rows=[]
lk=math.expm1(2)**2
lt=math.log(2)-math.log(math.expm1(lk))
for k in list(range(2,31,2))+[60,100,200,500]:
    ellk=np.logaddexp(math.log1p(-math.exp(lt)),lt+math.expm1(k)-.5*k*math.expm1(2))
    rows.append([k,ellk,ellk/k])
R.save('tails','degree log_moment log_norm',rows)
R.check('tails',abs(rows[0][1])<1e-13 and abs(rows[1][1]-math.log(3))<1e-13)
R.done()
