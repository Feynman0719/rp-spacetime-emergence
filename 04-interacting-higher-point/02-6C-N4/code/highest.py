"""Finite controls for the highest Fourier mode obstruction.
Jet ranks are over F_65537, not floating point. The general proof does
not rely on exact rank in characteristic zero inferred from rank deficiency.
"""
from bench import *
import math, cmath
from math import pi,comb
from scipy.special import kv,roots_legendre
import sympy as sp
R=Run('N4-highest',614417)
P=65537; I=256
assert sp.isprime(P) and (I*I+1)%P==0
def rank(a):
    a=np.array(a,dtype=np.int64)%P
    if a.size==0:return 0
    n,k=a.shape
    r=0
    for j in range(k):
        ok=np.flatnonzero(a[r:,j])
        if not len(ok):continue
        a[[r,r+ok[0]]]=a[[r+ok[0],r]]
        a[r,j:]=a[r,j:]*pow(int(a[r,j]),-1,P)%P
        if r+1<n:
            a[r+1:,j:]=(a[r+1:,j:]-a[r+1:,j,None]*a[r,j:])%P
        r+=1
        if r==n:break
    return r
def jets(d,x,k):
    if x==None:return np.array([int(j==d-k) for j in range(d+1)],dtype=np.int64)
    return np.array([(comb(j,k)*pow(x,j-k,P))%P if j>=k else 0 for j in range(d+1)],dtype=np.int64)
def direct(m,L,d):
    e=2*L-d;D=L-m
    A=[np.kron(jets(d,x,a),jets(e,y,n-a))%P for pair in [(0,None),(1,P-1),(I,P-I)] for x in pair for y in pair for n in range(D) for a in range(n+1)]
    return (d+1)*(e+1)-rank(A)
def split(m,L,d):
    # Signs and the 90 degree phase split the remaining eight jets into eight pieces.
    e=2*L-d;D=L-m
    blocks={(i,j,h):[] for i in range(2) for j in range(2) for h in range(2)}
    for x in range(d+1):
        for y in range(e+1):
            if abs(d-2*x)+abs(e-2*y)<=2*m:
                blocks[x%2,y%2,((x+y)//2)%2].append((x,y))
    dim=0
    for cols in blocks.values():
        if not cols: continue
        a,b=np.array(cols).T
        mat=np.array([jets(d,1,r)[a]*jets(e,1,n-r)[b]%P for n in range(D) for r in range(n+1)])
        dim+=len(cols)-rank(mat)
    return dim
rr=[]
for m in [2,4,6,8,12,16,24,32]:
    for L in sorted(set(max(m+1,x) for x in [3*m//2,2*m-2,2*m-1,2*m,2*m+1,2*m+2])):
        for d in (range(0,L+1) if m<=8 else sorted(set([0,1,L//2,L-3,L-2,L-1,L]))):
            e=2*L-d
            n=split(m,L,d)
            n0=direct(m,L,d) if m<=4 or (m==8 and abs(L-2*m)<=1 and d in [L-1,L]) else -1
            rr.append([m,L,d,e,L-m,(d+1)*(e+1),n,n0])
R.save('ranks','m L deg_u deg_v vanishing_order columns nullity direct_if_nonnegative',rr)
R.check('weight_cap',all(n==0 for m,L,d,e,_,c,n,j in rr if L>2*m))
R.check('equality_only',all(n==int(d==e) for m,L,d,e,_,c,n,j in rr if L==2*m))
R.check('direct_rank',all(n==j for m,L,d,e,_,c,n,j in rr if j>=0))
# Verify the extremal polynomial and all twelve orders of vanishing in integer arithmetic.
x,y,X,Y=sp.symbols('x y X Y')
G=(y-x)*(y+x)*(x*y-1)*(x*y+1)
def special(a,b):
    u=1/X if a is None else (X+a)
    v=1/Y if b is None else (Y+b)
    p=sp.Poly(sp.cancel((X**4 if a is None else 1)*(Y**4 if b is None else 1)*G.subs({x:u,y:v})),X,Y)
    return min(sum(c) for c in p.monoms())
orders=[special(a,b) for pair in ((0,None),(1,-1),(sp.I,-sp.I)) for a in pair for b in pair]
R.check('four_graphs',orders==[2]*12)
caps=[]
for m in range(4,257,4):
    s=m//4
    pol=sp.Poly((X**2-Y**2)**(m//2),X,Y)
    edge=int(pol.coeff_monomial(Y**m))
    # quotient weights on 01 and 23 imply the indicated lower bounds on L.
    caps.append([m,s,6*s,6*s+abs(m-6*s),6*s+max(abs(m-6*s),m),2*m,edge,int(m%8==0)])
R.save('degree','m s factors min_L min_L_at_h_equal_m max_L extremal_corner same_sign',caps)
R.check('degree_cost',all(r[3]==r[5] and r[4]>r[5] and abs(r[6])==1 for r in caps))
jj=[]
for m in range(8,129,8):
    for a in range(m//4+2):
        for b in [0,1,2,3,7,21,52]:
            ell=m-2*a+2*b
            cost=4+2*(a+b)
            jj.append([m,a,b,ell,cost,ell-cost,int(ell>=cost)])
R.save('derivative','m a b spin cost margin forced_zero',jj)
R.check('jet_cost',all((t[-1]==1)==(t[1]<t[0]//4) for t in jj))
# Construct a sharp positive spectral kernel at every positive spin.
# Rapidities give .5 int dr exp(l*r-mu*(t cosh r-i x sinh r)).
X0,W=roots_legendre(248)
def one(ell,mu,t,x):
    x=complex(x)
    # Use light coordinates to avoid cancellation at high rapidity.
    a=mu*(t-1j*x).real/2
    b=mu*(t+1j*x).real/2
    r0=math.log((ell+math.sqrt(ell**2+4*a*b))/(2*a))
    rad=np.arange(-16,16)[:,None]+.5+r0+.5*X0
    ov=np.exp(ell*rad-.5*mu*((t-1j*x)*np.exp(rad)+(t+1j*x)*np.exp(-rad)))
    return complex((ov*W).sum()/4)
kernel=[];errs=[]
for ell in [0,2,4,8,12,16,24,32]:
    for mu in [.4,1.,2.]:
        for y0 in [0.,.25,1.,2.,3.,4.,5.]:
            h=math.exp(-y0)
            t=math.cosh(y0);s0=math.sinh(y0)
            v=one(ell,mu,t,-1j*s0)
            exact=math.exp(ell*y0)*kv(ell,mu)
            low=kv(ell,mu*h)
            r=v.real/low
            # The input cosh(y)-sinh(y) in binary64 is not exact.
            kernel.append([ell,mu,y0,h,v.real,exact,low,r,abs(v/exact-1)])
        for theta in [-.4,-.1,0.,.21,.4]:
            v=one(ell,mu,math.cos(theta),math.sin(theta))
            errs.append(abs(v/kv(ell,mu)-cmath.exp(1j*ell*theta)))
R.save('majorant','spin mass y small_t rapidity boost_value diagonal quotient numerical_error',kernel)
R.check('cone_inequality',max(a[-2] for a in kernel)<=1+1e-9)
R.check('boost',R.metric('boost_error',max(a[-1] for a in kernel))<1e-9)
R.check('spin_phase',R.metric('phase_error',max(errs))<1.e-9)


# A Whitney cover of two copies of an interval. No pair is counted twice.
def classify(n): # N=2^n equal cells of length h
    stack=[(0,0,0)];pairs=[];check=0
    while stack:
        d,i,j=stack.pop()
        if abs(i-j)>=2 or d==n:
            pairs.append((d,i,j));check+=4**(n-d)
        else:
            for u in range(2):
                for v in range(2):stack.append((d+1,2*i+u,2*j+v))
    assert check==4**n
    return pairs
q=[]
for n in range(1,14):
    t=2.**(-n)
    pp=classify(n)
    assert max(abs(a-b) for d,a,b in pp)<=3
    for order in [0,2,8,16,32]:
        # Constant transverse pulse on [0,1], the L2 product on each box is 2^-d.
        pow0=1/(4+order)
        total=sum(2.**(-d)*min(1.,(t*2**d)**pow0) for d,i,j in pp)
        bound=8./(1.-2**(-pow0))
        q.append([n,t,order,len(pp),total,bound])
R.save('boxes','depth t derivative rectangles weighted_sum bound',q)
R.check('localized_sum',all(r[-2]<=r[-1] for r in q))
# Check the lower bound on the real exponential rate of the tilted kernel by positive matrices.
arr=[]
for ell in [0,4,8,16,24]:
    for mu in [.4,1.,2.]:
        for y0 in [.1,.5,1.,2.,4.]:
            shifts=np.array([.2,.47,.9,2.])
            x=np.array([0.,.33,-.4,.2])
            U=shifts[:,None]+shifts[None,:]
            X=x[None,:]-x[:,None]
            def gram(t0,s0):
                u=U+t0;z=X-1j*s0;w=np.sqrt(u*u+z*z)
                return ((u+1j*z)/w)**ell*kv(ell,mu*w)
            B=gram(math.cosh(y0),math.sinh(y0));A=gram(math.exp(-y0),0.)
            tnorm=np.sqrt(A.diagonal().real)
            def ev(T):return np.linalg.eigvalsh(T/tnorm[:,None]/tnorm)[0]
            arr.append([ell,mu,y0,ev(A),ev(B),ev(A-B)])
R.save("kernels","spin mass y diag_min boost_min gap_min",arr)
R.check('matrix_norm',min(min(r[-3:]) for r in arr)>-1.e-10)
R.done()

