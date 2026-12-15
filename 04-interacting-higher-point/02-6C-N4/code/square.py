"""Nonzero angular stress tests for the two orthogonal cuts.
The differentiated massless Gaussian benchmark has exact polynomial RP but
violates the decaying scalar KL input. No use of coincidence-point values.
"""
from bench import *
from fractions import Fraction as F
from math import pi,sin,cos,exp,log,ceil
import itertools,math
mp.mp.dps=80
R=Run('N4-square',614424)
e=np.eye(4)
# Planar restriction of the off-diagonal two-point function
# (sum_mu partial_mu^4)^2 |x|^-2. Overall 1/(4 pi^2) is omitted.
def C(x,d,j):
    z=x[0]+1j*x[1]
    w=x[0]-1j*x[1]
    if not d:return 1/(z*w)
    return (340992+(-1)**j*138240*((z/w)**2+(w/z)**2)
                +161280*((z/w)**4+(w/z)**4))/(z*w)**5
def mg(X,d,j):
    return sum(C([X[0][l]-X[i][l] for l in range(2)],d,j)*
               C([X[r][l]-X[k][l] for l in range(2)],d,j)
             for i,r,k in [(1,2,3),(2,3,1),(3,1,2)])
def box(a,b,h,k):
    return [(s*a-1j*t*k,t*b+1j*s*h) for s,t in itertools.product([-1,1],repeat=2)]
def rr(a,b,y,d,j):
    c,s=mp.cosh(y),mp.sinh(y)
    return mp.re(mg(box(a*c,b*c,a*s,b*s),d,j))
def rot(X,theta):
    c,s=mp.cos(theta),mp.sin(theta)
    return [(t*c-x*s,x*c+t*s) for t,x in X]
def refl(X,k=0):
    return [((-1 if k==0 else 1)*t,(1 if k==0 else -1)*x) for t,x in X]
def shift(X,t0,x0):
    return [(t+t0,x+x0) for t,x in X]
def val(x):return float(mp.re(x))
# Independent extraction from the full four-variable Taylor series of 1/|x|^2.
def rational(x):
    # coefficient of z^4 w^4 or z^8 on one or two variables
    x=tuple(map(F,x))
    res=F(0)
    r=sum(v*v for v in x)
    for a,b in itertools.product(range(4),repeat=2):
        memo={}
        def coeff(m,n):
            if m<0 or n<0:return F(0)
            if (m,n) in memo:return memo[m,n]
            y=F(m==n==0)-2*x[a]*coeff(m-1,n)-2*x[b]*coeff(m,n-1)-coeff(m-2,n)-coeff(m,n-2)
            if a==b:y-=2*coeff(m-1,n-1)
            memo[m,n]=y/r
            return y/r
        res+=coeff(4,4)*24**2
    return res
cn=[]
for a in range(1,8):
    for b in range(-2,5):
        for j in range(2):
            x=[a,b,0,0] if j==0 else [a-b,a+b,0,0]
            q=rational(x)
            y=C([mp.mpf(a),mp.mpf(b)],1,j)/(2**5 if j else 1)
            u=abs(y/(mp.mpf(q.numerator)/q.denominator)-1)
            cn.append([a,b,j,str(q),float(u)])
R.save('symbol','t x diagonal exact relative',cn)
R.check('symbol',max(t[-1] for t in cn)<1e-65)
# Two cuts at independent complex parameters, then the real nonnegative contraction.
mix=[]; eq=[]
for d,j in itertools.product([0,1],repeat=2):
    for ii in range(30):
        A,B=[mp.mpf(int(n))/10 for n in R.rng.integers(5,31,2)]
        k=B*(mp.mpf(ii)-15)/17
        h=A*(mp.mpf(14)-ii)/18
        z=-1j*k+A*(2+3j)/100
        w=1j*k+A*(-3+1j)/100
        x=[(-A-z,-B),(A+w,-B),(-A+z,B),(A-w,B)]
        u=(z-w)/2;v=(z+w)/2
        t=[(-u-A-v,-B),(-u+A+v,-B),(u-A+v,B),(u+A-v,B)]
        q0,q1=mg(x,d,j),mg(t,d,j)
        eq.append([d,j,ii,float(abs(q1/q0-1))])
        a=mg(box(A,B,h,k),d,j)
        b=mg(box(A-abs(h),B,0,k),d,j)
        c=mg(box(A-abs(h),B-abs(k),0,0),d,j)
        assert abs(mp.im(a))<abs(a)*mp.mpf('1.e-66')
        assert 0<mp.re(a)<=mp.re(b)*(1+mp.mpf('1.e-65')) and mp.re(b)<=mp.re(c)*(1+mp.mpf('1.e-65'))
        mix.append([d,j,float(A),float(B),float(h),float(k),val(a),val(b),val(c)])
R.save('identity','operator diagonal sample error',eq)
R.save('shifts','operator diagonal a b h k direct after_t after_x',mix)
R.check('orthogonal',max(t[-1] for t in eq)<1.e-64)
modes=[];large=[]
for d,j in itertools.product([0,1],repeat=2):
    Q=box(mp.mpf(1),mp.mpf(1),0,0)
    vs=[mg(rot(Q,2*mp.pi*i/96),d,j) for i in range(96)]
    for m in range(0,33,4):
        y=mp.fsum(x*mp.exp(-2j*mp.pi*m*i/96) for i,x in enumerate(vs))/96
        modes.append([d,j,m,val(y),float(abs(y))])
        if m>16*d:assert abs(y)<mp.mpf('1e-57')
        if m==16*d:assert val(y)>0
    for k in range(0,57):
        t=mp.mpf(k)/2
        d1=rr(1,1,t,d,j);d2=rr(2,1,t,d,j);d3=rr(2,3,t,d,j)
        assert 0<d3<=d2<=d1
        top=rr(mp.exp(-t),mp.exp(-t),0,d,j)
        assert d1<=top*(1+mp.mpf('1.e-61'))
        large.append([d,j,float(t),float(mp.log(d1)),float(mp.log(d2)),float(mp.log(d3)),float(mp.log(top))])
R.save('modes','operator diagonal order coeff abs',modes)
R.save('monotone','operator diagonal y log_square log_rect21 log_rect23 log_upper',large)
R.check('modes',all(abs(a[-1]-b[-1])<1.e-15*max(1,a[-1]) for a,b in zip(modes[:9],modes[9:18])))
R.check('square',all(abs((large[k][3]-large[k-1][3])*2-16*large[k][0])<1.e-10 for k in [56,113,170,227]))


# Two successive Cauchy-Schwarz cuts. All separations in one chart exceed 2s.
pairs=list(itertools.combinations(range(4),2))
grid=[(mp.mpf(a),mp.mpf(b)) for a,b in [(1,0),(4,2),(8,-1),(13,1)]]
def gap(Q):
    return min(abs(Q[i][k]-Q[l][k]) for k in (0,1) for i,l in pairs)
# Cover a full circle rigorously up to elementary trigonometric roundoff,
# via a rational lower bound from pairwise wedge/dot tests.
def ng(q):
    x,y=q
    return (x*x+y*y)
v=[(int(grid[a][0]-grid[b][0]),int(grid[a][1]-grid[b][1])) for a,b in pairs]
# if two separate gaps are small, a normal at 45 degrees has small determinant
# with the corresponding rotated vector. The rational margin is conservative.
D0=min(abs(a*(c+u*d)+b*(d-u*c)) for u in [-1,1] for a,b in v for c,d in v)
if D0==0:raise ValueError('choose a generic grid')
s=mp.mpf(D0)/(8*max(abs(x)+abs(y) for x,y in v))
R.say('integer obliqueness margin',D0,'fixed half side',s)
def normsq(X,y,d,j,k=0):
    return mp.re(mg(rot(refl(X,k)+X,1j*y),d,j))
def second(X,y,d,j):
    u=normsq(X,y,d,j)
    xx=sorted(X,key=lambda t:t[1])
    b=(xx[1][1]-xx[0][1])/2
    w1=rr(xx[0][0],b,y,d,j);w2=rr(xx[1][0],b,y,d,j)
    assert u>=0 and u**2<=(1+mp.mpf('1.e-47'))*w1*w2
    cap=rr(s,s,y,d,j)
    assert w1<=cap and w2<=cap
    return u,mp.sqrt(w1*w2),cap
cs=[]
for d in [0,1]:
    for k in range(72):
        g1=rot(grid,mp.pi*k/144)
        g2=rot(g1,-mp.pi/4)
        j=int(gap(g2)>gap(g1));g=g2 if j else g1
        assert gap(g)>2*s
        g=sorted(g)
        mid=(g[1][0]+g[2][0])/2
        A=refl(shift(g[:2],-mid,0))
        B=shift(g[2:],-mid,0)
        for y in [0,2,8,17]:
            u0=abs(mg(rot(g,1j*y),d,j))
            a,t,b=second(A,y,d,j)
            z,vv,b2=second(B,y,d,j)
            assert u0**2<=a*z*(1+mp.mpf('1e-42'))
            cs.append([d,k,j,y,float(gap(g)),float(u0),float(mp.sqrt(a*z)),float(mp.sqrt(t*vv)),float(b)])
R.save('cuts','operator i diagonal y min_gap absolute first second square',cs)
R.check('two_CS',all(t[5]<=t[6]<=t[7]<=t[8] for t in cs))
R.check('overlap',set(t[2] for t in cs)=={0,1})
R.done()
