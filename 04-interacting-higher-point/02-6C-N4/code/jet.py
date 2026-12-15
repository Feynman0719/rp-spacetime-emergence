"""Finite tests of the two-block derivative estimates and the SO(3) degree argument."""
from bench import *
from math import comb
from fractions import Fraction as F
R=Run('N4-jet',614421)
P=65537
def rank(a):
    a=np.array(a,dtype=np.int64)%P
    n,m=a.shape;r=0
    for j in range(m):
        v=np.flatnonzero(a[r:,j])
        if not len(v):continue
        a[[r,r+v[0]]]=a[[r+v[0],r]]
        a[r]=a[r]*pow(int(a[r,j]),-1,P)%P
        a[r+1:]=(a[r+1:]-a[r+1:,j:j+1]*a[r])%P
        r+=1
        if r==n:break
    return r
def row(deg,q,t):
    return [int(j==deg-q) if t is None else comb(j,q)*pow(t,j-q,P)%P if j>=q else 0 for j in range(deg+1)]
def block(deg,q,points):
    if q<=0:return deg+1
    return deg+1-rank([row(deg,j,x) for j in range(q) for x in points])
cap=[]
for M in [4,8,12,16,20,24,28,32,48]:
    for L in range(M,2*M+2):
        a=block(2*L,L-M,[0,None,1,P-1,256,P-256])
        cap.append([M,L,2*L,L-M,a,max(0,2*L+1-6*(L-M))])
R.save('six_points','M L degree order nullity prediction',cap)
R.check('six',all(v[-1]==v[-2] for v in cap))
# Three lines. z1,z2,z1-z2 after restriction to a fixed projected pair.
lines=[]
for M in range(4,65,4):
    for q1,q2 in [(M//2,M//2),(M//2-1,M//2),(max(0,M//2-2),max(0,M//2-2))]:
        d=2*q1+q2
        for deg in [max(0,d-2),max(0,d-1),d,d+1,d+5]:
            nt=deg+1
            if d:nt-=rank([row(deg,j,x) for x,q in [(0,q1),(None,q1),(1,q2)] for j in range(q)])
            lines.append([M,q1,q2,d,deg,nt,max(0,deg+1-d),d+abs(d-M),3*M//2])
R.save('lines','mode q1 q2 factors degree nullity prediction min_L max_L',lines)
R.check('three_lines',all(v[5]==v[6] for v in lines))
R.check('SO3_strict',all(v[-2]>v[-1] for v in lines if v[0]==2*v[1]))
R.check('SO3_weak',all((v[-2]<=v[-1])==(v[0]<=8) for v in lines if v[0]==2*v[1]+2==2*v[2]))
# Cone bound for a component with internal derivatives a,b and a',b'.
# Its largest frequency s is first bounded by D+2a+2a'. Then use
# diagonal signs and Cauchy-Schwarz as a separate calculation.
bands=[]
for g in [F(0),F(1,20),F(1,4),F(1,3),F(1,3)+F(1,1000),F(3,4),F(1)]:
    for a in range(30):
        def cap2(a):
            if not g:return 8*((4*a+3)//8) # little-o diagonal
            return 8*int((4*a+4*(1-g))//8)
        m3=8*int((4*a+6*(1-g))//8)
        for a1 in range(12):
            m22=(cap2(a)+cap2(a1))//2
            m12=cap2(a)//2
            m13=m3//2
            bands.append([str(g),a,a1,cap2(a),m3,m22,m12,m13,
                         2*(a+a1),2*a,2*a+(2 if g<=F(1,3) else 0)])
R.save('orders','gamma a a1 diag2 diag3 m22 m12 m13 upper22 upper12 upper13',bands)
R.check('band',all(all(x<=y for x,y in zip(v[5:8],v[8:])) for v in bands))
R.check('critical',any(v[0]=='1/3' and v[7]>v[-2] for v in bands))
# Gaussian example with a nonzero continuous mass integral, smeared transverse
# offsets replaced by distinct points; C=eigenvalue difference of K0 from a flat KL band.
from scipy.special import kv
def scalar(x):
    r=np.sqrt(x@x)
    return (kv(2,r)-4*kv(2,2*r))/(2*np.pi**2*r*r)
def wick(x):
    def c(i,j):return scalar(x[i]-x[j])
    return c(0,1)*c(2,3)+c(0,2)*c(1,3)+c(0,3)*c(1,2)
checks=[]
for q in range(12):
    A=R.rng.normal(size=(4,4))*.24
    A[:,2]+=np.arange(4)*.6
    A[:,:2]=np.array([[0,0],[0,0],[.95,0],[.95,0]])
    def rot(X,t):
        u=X.copy()
        u[:,:2]=X[:,:2]@np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])
        return u
    for r in [.02,.1,.3]:
        v=R.rng.normal(size=(2,2))
        w=np.zeros((4,4)); w[[0,2],:2]=v
        fs=[]
        for i in range(24):
            t=2*np.pi*i/24
            g=[wick(rot(A+x*r*w,t)) for x in [-1,0,1]]
            fs.append(g[0]+g[2]-2*g[1])
        amps=abs(np.fft.rfft(fs)/24)
        checks.append([q,r,amps[0],amps[4],amps[8],max(amps[1:])])
R.save('wick','trial h constant mode4 mode8 largest',checks)
R.check('Wick',R.metric('maximum_mode',max(v[-1] for v in checks))<2e-14)
# Direct quadrature for the flat KL band.
errs=[]
for i in range(1,22):
    r=i/4
    val=quad(lambda s:np.sqrt(s)*kv(1,r*np.sqrt(s))/(4*np.pi**2*r),1,4,epsabs=1e-16,epsrel=2.e-13)[0]
    z=scalar(np.array([r,0.]))
    errs.append([r,val,z,abs(z/val-1)])
R.save('flat','radius band integral relative',errs)
R.check('flat',R.metric('maximum_band_error',max(v[-1] for v in errs))<1e-12)
R.done()

