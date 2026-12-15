"""Benchmarks for the real insertion bound and the first B4 harmonic.
Positive controls are Gaussian with unbounded continuous spectra, and a non-ergodic scale mixture.
Finite mode examples are algebraic tests, not asserted four-point laws.
"""
from bench import *
from scipy.special import roots_legendre,kv,kve
from itertools import product
from fractions import Fraction as Q
from math import pi,sqrt,log
import sympy as sp
R=Run('N4-insertion',614410)
# Unbounded rho(d lambda)=1_{lambda>=1} lambda^(-a) d lambda.
# u=2 eps sqrt(lambda), highest KL norm M=sqrt(C(2 eps)).
def var(e,a):
    J=quad(lambda z:np.exp((3-2*a)*z)*kv(1,np.exp(z)),np.log(2*e),np.log(90),epsabs=1e-13,epsrel=1e-11)[0]
    return J*2*(2*e)**(2*a-4)/(4*pi*pi)
def test(e,a):
    # Restrict to v(omega) proportional to exp(-e E); an exact lower bound for ||B||^2.
    c=var(e,a);d=var(2*e,a);f=var(3*e,a)
    vx=c+f+d*d/c
    return [a,e,c,np.sqrt(vx),np.sqrt(3*c),np.sqrt(vx)*e*e]
gauss=[];fit=[]
for a in [.1,.5,.75,1.,1.25,2.]:
    x=np.array([test(2.**-j,a) for j in range(2,26)])
    gauss.extend(x.tolist())
    u=np.polyfit(np.log(x[-7:,1]),np.log(x[-7:,3]),1)
    fit.append([a,-u[0],max(2-a,1.),x[-1,5]])
R.save('bounds','a eps covariance test_norm norm_upper scaled',gauss)
R.save('power','a slope exponent scaled',fit)
R.check('Wick_bounds',all(sqrt(c)<=v<=b for a,e,c,v,b,u in gauss))
R.check('power_tails',max(abs(s-t) for a,s,t,c in fit if a!=1.)<.002)
R.check('log_border',1.<fit[3][1]<1.08)
# Resolve the discrete rank-two perturbation representation of B*B on the continuous E spectrum.
# rho uniform band plus pole. The two rank-one terms span the dominant eigenvector
# after resolving the strictly smaller diagonal multiplication part.
from scipy.optimize import brentq
def normsq(e,N):
    q,u=roots_legendre(N)
    m,v=roots_legendre(16)
    masses=np.sqrt(np.r_[1,4.5+.5*m])[:,None]
    r=np.arcsinh(36/(e*masses))
    t=(q+1)*r/2
    E=masses*np.cosh(t)
    wt=(np.r_[1,.2*v][:,None]*masses**2*np.sinh(t)**2*r*u/(8*pi*pi)).ravel()
    E=E.ravel()
    X=np.exp(-e*E)*np.sqrt(wt)
    Y=X*np.exp(-2*e*E)
    C=np.sum(X*X)
    diag=C*np.exp(-4*e*E)
    def det(z):
        w=1/(z-diag)
        a=w*X;b=w*Y
        return 1-((np.sum(a*X)+np.sum(b*Y))+np.hypot(np.sum(a*X)-np.sum(b*Y),2*(np.sum(a*Y))))/2
    root=brentq(lambda t:det(C*t),1.,3.,xtol=1.e-14)*C
    v=X/np.sqrt(C)
    return C,root,np.sum(diag*v*v)+C+(np.sum(v*Y))**2
rows=[]
for j in range(0,15):
    e=2.**(-j)
    c,p,y=normsq(e,136);h,x,z=normsq(e,95)
    rows.append([e,c,p,y,p/c,abs(x/p-1.),abs(c/h-1.),abs(y/z-1.)])
R.save('two_ranks','eps variance norm_sq rayleigh ratio relative variance_diff rayleigh_diff',rows)
R.check("rank_two",all(r[1]<=r[3]<=r[2] and r[4]<=3. for r in rows))
R.check("rank_refine",R.metric("quad_spread",max(max(r[-3:]) for r in rows))<2e-10)
# A continuous probability mixture with common averaged covariance.
# A(mu)=exp(mu^2), dP proportional exp(-mu^4)dmu.  Only a pointwise multiplier lower bound.
mix=[]
for e in (.25,1.,2.):
    for m in np.arange(1.,33.,.5):
        # At |k|=0, log norm squared lower multiplier = log[A G_m(2e) e^(-4e*m)].
        l=m*m-6*e*m+log(m*kve(1,2*e*m)/(8*pi*pi*e))
        mix.append([e,m,l,m*m-m**4,8*m*m-m**4])
R.save('nonergodic','eps mass log_multiplier log_density log_moment8',mix)
R.check('rare_sector',min(r[2] for r in mix if r[1]>=30)>500)
# PSD continuation for exactly two angular frequency cutoffs, and the sign obstruction.
B=sp.Matrix([[2,1],[1,1]])
modes=[]
for j in range(0,33,4):
    rot=int(sp.cos(sp.pi*j/4))
    A=B*rot
    modes.append([j,rot,int(B.det()),int(A.det()),int(A[0,0]),int(A.is_positive_semidefinite)])
R.save('modes','mode shift determinant shifted_det pivot possible',modes)
R.check('harmonic_sign',all(bool(t[-1])==(t[0]%8==0) for t in modes))
# For four distinct positions the indicator span of all cluster cuts must have rank four.
# Up to relabelling include all rectangles and degenerate projections on the 4D unit cube.
from itertools import combinations
N=list(np.eye(4,dtype=int))
for a,b in combinations(np.eye(4,dtype=int),2):N.extend((a+b,a-b))
N=np.array(N)
mesh=np.array(list(product([0,1],repeat=4)))
geom=[];gcd=[]
def determinant(A):return int(round(np.linalg.det(A)))
for q in combinations(range(16),4):
    X=mesh[np.array(q)]
    B0=X@N.T
    A=np.ones((4,1),int)
    for b in B0.T:
        for t in sorted(set(b))[:-1]:
            v=(b<=t).astype(int)
            if np.linalg.matrix_rank(np.c_[A,v])>A.shape[1]:A=np.c_[A,v]
        if A.shape[1]==4:break
    geom.append([*q,determinant(A),int(any(len(set(x))==4 for x in B0.T))])
    if len(geom)%67==1:gcd.append(int(sp.Matrix(A).det())==geom[-1][-2])
R.save('frames','i j k l determinant one_strict_order',geom)
R.check('four_point_frames',all(z[-2] for z in geom) and all(gcd))
R.metric('no_single_normal',sum(1 for z in geom if not z[-1]))
# Exact crossed poles for an algebraic strip model with periodicity pi/2.
# cos(4 z) changes sign under pi/4. cos(8 z) has the same sign on both imaginary rays.
samples=[]
for q in np.linspace(0,2.5,26):
    samples.append([q,np.cosh(4*q),-np.cosh(4*q),np.cosh(8*q),np.cosh(8*q)])
R.save("vertical","y mode4_axis mode4_swap mode8_axis mode8_swap",samples)
# Check bounded outer KL norms in the complex-rotation construction including y=12.
qv=[]
for t in (.5,1.,2.):
    for u in [0.,.25,1.,2.,4.,6.,8.,10.,12.]:
        eps=.1*t*np.exp(-u)
        r=t*t-2*t*eps*np.cosh(u)+eps*eps
        # Use factored light-cone components to avoid subtracting large squares.
        d=(t*np.exp(u)-eps)*(t*np.exp(-u)-eps)
        qv.append([t,u,eps,r,d,abs(r-d),var(np.sqrt(r),.5)])
R.save('outer','real_time y eps norm_sq factored difference covariance',qv)
R.check('complex_shoulder',min(t[3]/t[0]**2 for t in qv)>.8 and max(t[5] for t in qv)<5e-15)
R.done()

