"""Projection in the transverse reflection space for a formal contact hierarchy.
Main observable is an average on a unit three-ball, polar axis n, centers +-3 n.
X(t) and theta_n X(t) have Riesz covariance |x|^(-7/2) in four dimensions.
This is not a probability law once the auxiliary nonlinear source is switched on.
"""
from bench import *
from scipy.special import beta,betainc,roots_legendre
from itertools import product
from math import pi
R=Run('N4-project',614428)
V=4*pi/3
sep=6.
def ball(t):
    return (1-.75*t+t**3/16)
def singular(t):
    # t>0.  Three-ball overlap moment, incomplete beta for j=0.
    t=np.asarray(t);u=t*t;v=u+4
    a=.5*beta(1.5,.25)*betainc(1.5,.25,4/v)/np.sqrt(t)
    # when 4/v rounds to one the subtracted tail must be computed separately
    a=np.where(t<.2,.5*beta(1.5,.25)*(1-betainc(.25,1.5,u/v))/np.sqrt(t),a)
    b=2*(v**.25-u**.25)+(2/3)*u*(v**(-.75)-u**(-.75))
    c=.4*(v**1.25-u**1.25)-4*u*(v**.25-u**.25)-(2/3)*u*u*(v**(-.75)-u**(-.75))
    return 3*(a-.75*b+c/16)
def gl(a,b,N):
    z,w=roots_legendre(N)
    return a+(b-a)*(z+1)/2,(b-a)*w/2
def regular(t,N=18):
    r,w=gl(0,2,N)
    u=np.asarray(t)**2
    return sum(q*x*ball(x)/sep*((u+(sep-x)**2)**(-.75)-(u+(sep+x)**2)**(-.75)) for x,q in zip(r,w))
def off(T,U,c=0.):
    q=(T-U)/2;s=(T+U)/2
    return regular(c-q)*regular(c+q)+regular(c-s)*regular(c+s)
def check1(t):
    # log substitution around short time for the same ball
    def local(x):
        r=t*np.exp(x)
        return 3*r**3*ball(r)*(t*t+r*r)**(-1.75)
    a=quad(local,-36,0,epsabs=1e-14,epsrel=2e-12)[0]+quad(local,0,np.log(2/t),epsabs=1e-14,epsrel=2e-12)[0]
    # direct tangent-angle quadrature
    z,w=gl(-1,1,32)
    b=quad(lambda u:1.5*u*u*ball(u)*np.sum(w*(sep**2+u*u+t*t+2*sep*u*z)**(-1.75)),0,2,
        epsabs=1e-16,epsrel=2e-13)[0]
    return [t,singular(t),a,regular(t),b,abs(a/singular(t)-1),abs(b/regular(t)-1)]
tests=[check1(2.**(-i)) for i in range(51)]
R.save('ball','t A A_log B B_direct deltaA deltaB',tests)
R.check('same_ball',R.metric('independent_overlap',max(x[-2] for x in tests))<1.e-12)
R.check('two_balls',R.metric('independent_angle',max(x[-1] for x in tests))<1.e-12)
def line(a,b,N):
    # both signs for integration of even functions
    x,q=gl(np.sqrt(a),np.sqrt(b),N)
    t=x*x
    return t,4*x*q*np.exp(1-1/(1-t*t))
def inner(t,u,c=0.):
    x,w=t;y,v=u
    diag=float(np.sum(w*singular(x))*np.sum(v*singular(y)))
    return diag+float(np.sum(off(x[:,None],y,c)*w[:,None]*v))
def combine(*args):return tuple(np.concatenate(x) for x in zip(*args))
def vec(a,b,N):
    nodes=[a]+[z for z in (.25,.75,.92,.98) if a<z<b]+[b]
    return combine(*(line(x,y,N) for x,y in zip(nodes,nodes[1:])))
def compute(k,N):
    r=2.**(-k)
    low,high=vec(0,r,N),vec(r,1,N)
    a=inner(low,low);b=inner(low,high);d=inner(high,high)
    return a,b,d
gamma=10.
C=4*gamma*regular(0)/(V*V)
L=1.5*beta(1.5,.25)
limit=16*L*L
A=[];D=[];P=[];W=[]
for k in [1,2,3,4,6,8,10,12,15,20,25,30,35,40,45,50]:
    r=2.**(-k)
    a,b,d=compute(k,32)
    x,y,z=compute(k,18)
    D.append([k,r,abs(x/a-1),abs(y/b-1),abs(z/d-1)])
    A.append([k,r,d,d+b,a+2*b+d,a+2*b+d+C,a,a+C,a/r,limit,C])
    for c in (0.,.25,1.,3.):
        ae=inner(vec(0,r,24),vec(0,r,24),c)
        W.append([k,r,c,ae,ae+4*gamma*regular(c)/V**2])
    for ga in [0.,1.,10.,100.]:
        resid=4*ga*regular(0)/V**2
        F=a+2*b+d+resid
        M=np.array([[d,d+b],[d+b,F]])
        v=np.linalg.eigvalsh(M)
        P.append([ga,k,v[0],v[1],F-(d+b)**2/d,resid,a-b*b/d])
R.save('remove','level r cut2 full_cut projected2 full2 tail2 tail_with_contact tail_over_r limit residual',A)
R.save('precision','level r err_low err_cross err_high',D)
R.save('orthogonal','level r c projected total',W)
R.save('schur','gamma level min max residual predicted excess',P)
R.check('mesh_stability',R.metric('max_mesh',max(max(x[2:]) for x in D))<2.e-11)
R.check('positive_items',all(0<x[2]<=x[3]<=x[4]<x[5] for x in A))
R.check('increasing',np.all(np.diff([x[2] for x in A])>0))
R.check('norm_recovered',np.ptp([x[4] for x in A])<3.e-10)
R.check('slope',R.metric('tail_ratio_2m50',A[-1][8]/limit)>.999999)
R.check('psd_scale',all(x[2]>-1e-11 for x in P))
R.check('schur_formula',R.metric('max_schur',max(abs(x[4]-x[5]-x[6]) for x in P))<1.e-11)
R.check('residual_not_zero',C>0 and A[-1][6]<1.e-9*C)
# Averaging near-separated pairs leaves no trace of the missing rank-one mode
# on other time-separated states. Test the mixed inner product explicitly.
T=[];M=[]
for q in (0.,.25,.5,.9,2.,6.):
    b=vec(.25,.75,32)
    for j in (4,8,12,20,32,40,50):
        r=2.**(-j)
        er=inner(vec(0,r,24),b,q)
        T.append([q,j,r,er,er/(4*L*np.sqrt(r)*np.sum(b[1]*singular(b[0])))])
# Shell test: plain indicators of the intervals, not the smooth cutoff chi.
# Independent high precision via analytic endpoint moments and the Taylor
# coefficients of B(t)^2. Cancellation in double precision is expected.
def shell(a,b,N):
    x,u=gl(np.sqrt(a),np.sqrt(b),N)
    return x*x,4*x*u
def coeff(j,d=6):
    # B(t) = sum b_j t**(2*j)
    m=mp.mpf(0);alpha=-mp.mpf('1.5')-2*j
    for k,c in [(1,1),(2,-mp.mpf('.75')),(4,mp.mpf('.0625'))]:
        for v in range(k+1):
            a=alpha+v+1
            m+=c*math.comb(k,v)*d**(k-v)*((-1)**v*(d**a-(d-2)**a)
                                      -(-1)**(k-v)*((d+2)**a-d**a))/a
    return m*mp.binomial(-mp.mpf('.75'),j)/d
def integ_A(t):
    # integral from 0 to t of 2 A(u) du, by a dilation of the rectangle in (r,u).
    h=mp.mpf('.5')
    x=t*t
    z=4/(x+4)
    R=t*mp.hyp2f1(h,mp.mpf('1.75'),1+h,-x/4)/4**mp.mpf('1.75')
    y=mp.mpf(0)
    for i,a in [(0,1),(1,-mp.mpf('.75')),(3,mp.mpf('.0625'))]:
        Q=h*t**(i-h)*mp.betainc((3+i)*h,(h-i)*h,0,z)
        y+=6*a*(t*Q+2**(i+3)*R)/(i+h)
    return y
def matrixHP(N):
    L=8
    u=[mp.mpf(2)**(-i) for i in range(L+1)]
    h=[integ_A(t) for t in u]
    a=mp.matrix([h[i]-h[i+1] for i in range(L)])
    w=mp.matrix(L,N)
    for i in range(L):
        for j in range(N):
            k=2*j+1
            w[i,j]=2*(u[i]**k-u[i+1]**k)/k
    b=[coeff(j) for j in range(N)]
    c=[sum(b[i]*b[j-i] for i in range(j+1)) for j in range(N)]
    D=mp.matrix(N,N)
    for j in range(N):
        for i in range(j+1):
            D[i,j-i]=2*c[j]*math.comb(2*j,2*i)/4**j
    return a*a.T+w*D*w.T
def mpfmt(x):
    return mp.nstr(x,68)
def roots(H,j):
    D=mp.diag([1/mp.sqrt(H[i,i]) for i in range(j)])
    return mp.eigsy(D*H[:j,:j]*D,eigvals_only=True)[0]
import math
mp.mp.dps=86
ref=matrixHP(70)
mp.mp.dps=111
hp=matrixHP(93)
hpdat=[];ind=[shell(2.**(-i-1),2.**(-i),46) for i in range(8)]
H=np.array([[inner(i,k) for i in ind] for k in ind])
for i,j in product(range(8),repeat=2):
    hpdat.append([i,j,H[i,j],mpfmt(hp[i,j]),float(abs(hp[i,j]/H[i,j]-1))])
for j in (2,4,6,8):
    h=np.sqrt(np.diag(H[:j,:j]));A0=H[:j,:j]/np.outer(h,h)
    e=roots(hp,j);e1=roots(ref,j)
    M.append([j,np.min(H[:j,:j]),np.linalg.eigvalsh(A0)[0],np.max(abs(A0-A0.T)),mpfmt(e),float(abs(e/e1-1))])
R.save('pair','c level r ip ratio',T)
R.save('shells','size min_entry normalized_min symmetry min_mp rel_mp',M)
R.save('entries','i j double high rel',hpdat)
R.check('shift_limit',max(abs(row[4]-1) for row in T if row[1]==50)<1.e-6)
R.check('matrix_refined',R.metric('max_matrix',max(x[-1] for x in hpdat))<2.e-13)
R.check('shell_precision',R.metric('max_refine',max(x[-1] for x in M))<1.e-10)
R.check('shell_positivity',min(x[1] for x in M)>0 and min(mp.mpf(x[-2]) for x in M)>0)
# Enclose the dyadic indicator matrices independently using Arb endpoint
# integrals. Convert to integer matrices before any sign decisions.
from flint import arb as A, arb_mat,ctx
from sympy import Matrix
ctx.dps=210
def primA(t):
    w=t*t
    z=4/(4+w)
    R0=t*(-w/4).hypgeom_2f1(A(1)/2,A(7)/4,A(3)/2)/A(4)**(A(7)/4)
    ans=A(0)
    for j,c in [(0,A(1)),(1,-A(3)/4),(3,A(1)/16)]:
        v=t**(j-A(1)/2)*z.beta_lower(A(3+j)/2,A(1-2*j)/4)/2
        ans+=6*c*(t*v+2**(3+j)*R0)/(j+A(1)/2)
    return ans
def arbB(j,fc):
    y=A(0)
    for k,c in [(1,A(1)),(2,-A(3)/4),(4,A(1)/16)]:
        for v in range(k+1):
            z=A(2*v-1-4*j)/2
            y+=c*math.comb(k,v)*6**(k-v)*((-1)**v*(A(6)**z-A(4)**z)
                       -(-1)**(k-v)*(A(8)**z-A(6)**z))/z
    return fc*y/6
def balls(N):
    b=[];fc=A(1)
    for j in range(N):
        b.append(arbB(j,fc));fc=-fc*(4*j+3)/(4*j+4)
    c=[sum(b[j]*b[k-j] for j in range(k+1)) for k in range(N)]
    t=[A(1)/2**i for i in range(9)]
    f=[primA(z) for z in t]
    a=arb_mat([[f[i]-f[i+1]] for i in range(8)])
    w=arb_mat([[2*(x**(2*j+1)-y**(2*j+1))/(2*j+1) for j in range(N)] for x,y in zip(t,t[1:])])
    T=arb_mat(N,N)
    for k in range(N):
        for j in range(k+1):T[j,k-j]=2*c[k]*math.comb(2*k,2*j)/4**k
    F=a*a.transpose()+w*T*w.transpose()
    # |c_k| <= 1 * (7/2)_k/k! * 16^-k, since all cross-ball distances >= 4.
    tail=A(1)
    for j in range(N):tail=tail*(7+2*j)/(32*(j+1))
    # Integral has both signs and two products, each integration length <=1.
    tail=4*tail
    return F,tail
F,tail=balls(132)
R.check('uniform_taylor_tail',tail<A('1e-148'))
scale=10**120
Z=Matrix.zeros(8);Zdat=[];piv=[]
for i,j in product(range(8),repeat=2):
    val=F[i,j]*scale
    h=int((val.mid()+A(1)/2).floor().unique_fmpz())
    assert abs(val-h)+tail*scale<1
    Z[i,j]=h
    Zdat.append([i,j,120,h,(abs(val-h)+tail*scale).upper().str(10)])
R.save('integer','i j exponent center arb_err',Zdat)
R.check('enclosed_symmetric',Z==Z.T)
for j,low,deg in [(2,3795325666,15),(4,7258358936,25),(6,1677265582,38),(8,1742407335,56)]:
    # Relative normalization uses D=diag(H). For floor rounding the
    # perturbation of H-theta*D has spectral norm at most 16 in scaled units.
    for x,c in [(low,-16),(low+1,16)]:
        A0=Z[:j,:j]
        Di=Matrix.diag(*A0.diagonal())
        U0=(A0+c*Matrix.eye(j))*10**deg-x*Di
        for size in range(1,j+1):
            v=U0[:size,:size].det(method='bareiss')
            assert v>0 if c<0 or size!=j else v<0
            piv.append([j,x,deg,c,size,1 if v>0 else -1,len(str(abs(v)))])
        assert (x*mp.mpf(10)**(-deg)<roots(hp,j)) == (c<0)
R.save('pivots','size theta exp perturb block sign digits',piv)
R.check('positive_min_brackets',len(piv)==40)
R.done()
