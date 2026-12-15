"""Free CAR generators in three spatial dimensions. Pass a new output directory."""
from pathlib import Path
import os, sys, time, csv, hashlib, platform, json
from datetime import datetime, timezone
if len(sys.argv) != 2:
    raise SystemExit("usage: python3 -W error::RuntimeWarning experiment.py NEW_DIRECTORY")
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=False)
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
os.environ.setdefault("MPLCONFIGDIR",str(out.resolve()/".mpl"))
import numpy as np
import scipy
from scipy.linalg import eigh, eigvalsh, svdvals, block_diag
from scipy.special import j1
from scipy.interpolate import BSpline
from numpy.polynomial.legendre import leggauss
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
np.seterr(divide="raise", over="raise", invalid="raise")
start=time.perf_counter()
seed=317042
rng=np.random.default_rng(seed)
log=(out/"run.log").open("w", buffering=1)
checks={}
metrics={}
def say(*args):
    print(*args, file=log)
    print(*args,flush=True)
def check(name,ok):
    checks[name]=bool(ok)
    say("PASS" if ok else "FAIL", name)
def record(key, value):
    metrics[key]=float(value)
    say(key,metrics[key])
def table(name,cols,rows):
    with (out/(name+".csv")).open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(cols.split())
        w.writerows(rows)
say("UTC",datetime.now(timezone.utc).isoformat())
say("script_sha256",hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
say("command",sys.executable,*getattr(sys,"orig_argv",sys.argv)[1:])
say("system",platform.platform(), "Python",platform.python_version(),"numpy",np.__version__,
    "scipy",scipy.__version__,"sympy",sp.__version__,"matplotlib",matplotlib.__version__)
say("BLAS single thread requested, complex128/float64",np.geterr(),"seed",seed)
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
sigma=np.array([X,Y,Z])
axes=np.eye(3)
zero=np.zeros(3)
def kron(*args):
    a=args[0]
    for b in args[1:]:
        a=np.kron(a,b)
    return a
def mm(*args):
    a=args[0]
    for b in args[1:]:
        a=np.einsum("ij,jk->ik",a,b,optimize=False)
    if not np.all(np.isfinite(a)):
        raise FloatingPointError("nonfinite matrix product")
    return a
def adj(a): return a.conj().T
def comm(a,b): return mm(a,b)-mm(b,a)
def err(a): return float(np.max(np.abs(a)))
def op(a): return float(svdvals(a)[0])
def radius(k): return float(np.linalg.norm(k))
def s(k): return sum(t*b for t,b in zip(k,sigma))
def D(k,m=1.): return kron(Z,s(k))+m*kron(X,I)
def omega(k,m=1.): return np.hypot(radius(k),m)
def P(h):
    d,u=eigh(h)
    q=u[:,d<0]
    return mm(q,adj(q))
def evolve(h,t):
    d,u=eigh(h)
    return mm(u*np.exp(-1j*t*d),adj(u))
def direction():
    k=rng.standard_normal(3)
    return k/radius(k)

# Exact linear equations over Q(i), using unrestricted complex entries.
# For cross blocks the number of complex unknowns is the appropriate count.
def symmat(a):
    return sp.Matrix([[int(z.real)+sp.I*int(z.imag) for z in row] for row in a])
def symbol(tag,k):
    if tag=="R": return s(k)
    if tag=="L": return -s(k)
    return D(k,float(tag))
def exact_block(a,b):
    massive=a==b=="1"
    points=[zero,*axes,*(-axes),axes[0]+axes[1],axes[0]+axes[2],axes[1]+axes[2]]
    rows=[]
    for k in points:
        l,r=symmat(symbol(a,k)),symmat(symbol(b,k))
        q=sp.kronecker_product(sp.eye(r.rows),l)-sp.kronecker_product(r.T,sp.eye(l.rows))
        weights=([1] if massive else [])+[int(x) for x in k]
        rows.append(sp.Matrix.hstack(*[v*q for v in weights]))
    system=sp.Matrix.vstack(*rows)
    rank=system.to_DM().rank()
    return system.cols,rank,system.cols-rank
exact=[]
for a,b,expected in [("R","R",4),("L","L",4),("R","L",3),("1","1",15)]:
    vals=exact_block(a,b)
    exact.append([a,b,*vals,expected])
    say("exact block",a,b,"unknowns,rank,nullity",*vals)
table("exact_rank","left right unknowns rank nullity predicted",exact)
check("exact Gaussian rational commutant dimensions",all(x[-2]==x[-1] for x in exact))

# Pair potentials on identical copies. If the flavor tensor has transpose
# parity eta, Delta_0 has parity -eta in spinor indices and Delta_i has +eta.
def pair_dimension(tag1,tag2,eta):
    d=4 if tag1=="1" else 2
    massive=d==4
    points=[zero,*axes,*(-axes),axes[0]+axes[1],axes[0]+axes[2],axes[1]+axes[2]]
    def basis(parity):
        elements=[]
        for i in range(d):
            for j in range(d):
                if parity and (i>j or (i==j and parity==-1)): continue
                b=sp.zeros(d)
                b[i,j]=1
                if i!=j and parity: b[j,i]=parity
                elements.append(b.vec())
        return sp.Matrix.hstack(*elements)
    sym=basis(eta)
    asym=basis(-eta)
    sysrows=[]
    for k in points:
        left=symmat(symbol(tag1,k))
        right=symmat(symbol(tag2,-k))
        M=sp.kronecker_product(sp.eye(d),left)+sp.kronecker_product(right,sp.eye(d))
        terms=([M*asym] if massive else [])+[int(x)*(M*sym) for x in k]
        sysrows.append(sp.Matrix.hstack(*terms))
    G=sp.Matrix.vstack(*sysrows)
    rank=G.to_DM().rank()
    return [G.cols,rank,G.cols-rank]
pr=[]
for a,b,eta,ex in [("R","R",1,3),("R","R",-1,0),("R","L",0,4),("1","1",1,10),("1","1",-1,5)]:
    pr.append([a,b,eta,*pair_dimension(a,b,eta),ex])
    say("pair rank",pr[-1])
table("pair_rank","left right flavor_transpose unknowns rank nullity predicted",pr)
check("exact dimensions of pairing sectors",all(row[-2]==row[-1] for row in pr))

# Rational radii squared with rational ratios omega_2/omega_1.
# Evaluate each pair +/-r e_i, adding the equations and subtracting/dividing by r.
def unequal_rank(m2):
    eye=sp.eye(4)
    beta=symmat(D(zero))
    alpha=[symmat(D(e,0)) for e in axes]
    def diff(a,b):
        return sp.kronecker_product(eye,a)-sp.kronecker_product(b.T,eye)
    rows=[]
    for j in (1,2,3,4):
        ratio=1+(m2-1)*sp.Rational(j,5)
        r2=(m2**2-ratio**2)/(ratio**2-1)
        assert r2>0 and ratio**2*(r2+1)==r2+m2**2
        L=diff(ratio*beta,m2*beta)
        for i in range(3):
            R=diff(ratio*alpha[i],alpha[i])
            rows.append(sp.Matrix.hstack(L,*[r2*R if t==i else sp.zeros(16) for t in range(3)]))
            rows.append(sp.Matrix.hstack(R,*[L if t==i else sp.zeros(16) for t in range(3)]))
    G=sp.Matrix.vstack(*rows)
    return [str(m2),G.rows,G.cols,G.to_DM().rank()]
ur=[unequal_rank(m2) for m2 in (sp.Integer(2),sp.Rational(1001,1000))]
say("unequal masses vs 1, exact rows columns ranks",ur)
table("unequal","second_mass equations unknowns rank",ur)
check("unequal mass off-diagonal block is zero over Q(i)",all(z[2]==z[3] for z in ur))

# Independent full-system SVD. Include arbitrary constants, enforcing the
# vanishing of the purely massless constant submatrix as a separate equation.
ks=[*axes,*(-axes),*(direction()*r for r in np.geomspace(.08,8.,12))]
def full_svd(tags):
    n0=sum(2 for a in tags if a in ("R","L"))
    d=sum(2 if a in ("R","L") else 4 for a in tags)
    mats=[]
    for k in ks:
        Q=block_diag(*[symbol(a,k)/omega(k,0 if a in ("R","L") else float(a)) for a in tags])
        L=kron(np.eye(d),Q)-kron(Q.T,np.eye(d))
        mats.append(np.hstack([c*L for c in [1,*k]])/np.hypot(1,radius(k)))
    if n0:
        R=np.eye(d)[:n0,:]
        mats.append(np.hstack([kron(R,R),np.zeros((n0*n0,3*d*d))]))
    vals=svdvals(np.vstack(mats))
    tol=1.e-10*vals[0]
    r=int(np.count_nonzero(vals>tol))
    return 4*d*d,4*d*d-r,vals[r-1],vals[r],tol,*(int(np.count_nonzero(vals<=q*vals[0])) for q in (1e-12,1e-9,1e-8))
sv=[]
for tags,expect in [(("R",),4),(("R","R"),16),(("R","L"),14),(("R","R","L"),32),
                    (("1",),15),(("1","1"),60),(("1","2"),30),(("R","1"),19),
                    (("R","L","1"),29),(("1","1.001"),30)]:
    vals=full_svd(tags)
    sv.append(["+".join(tags),*vals,expect])
    say("SVD",tags,"nullity",vals[1],"gap endpoints",vals[3],vals[2])
table("svd","blocks unknowns nullity min_nonzero max_zero tolerance null_1e-12 null_1e-9 null_1e-8 expected",sv)
for row in sv:
    say("relative cutoffs 1e-12,1e-10,1e-9,1e-8",row[0],row[6],row[2],row[7],row[8])
    if not row[3]>1e3*row[5]>1e6*row[4]:
        say("CAUTION initial 1000x per-side separation diagnostic failed",row[0],
            "min_nonzero/tol",row[3]/row[5],"tol/max_zero",row[5]/row[4])
check("nullity across relative cutoffs 1e-12,1e-10,1e-9",all(z[2]==z[6]==z[7]==z[-1] for z in sv))

# Random noncommuting Hermitian flavor coefficients from the classification.
def random_array(n,m): return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def herm(n):
    a=random_array(n,n)
    return (a+adj(a))/2
def spin(v): return sum(kron(a,b) for a,b in zip(sigma,v))
def lin(u,k): return sum(a*b for a,b in zip(u,k))
def cross(L,k):
    return [L[(i+1)%3]*k[(i+2)%3]-L[(i+2)%3]*k[(i+1)%3] for i in range(3)]
def perturb(nr,nl,m):
    C,E=herm(nr),herm(nl)
    u,v=[herm(nr) for _ in axes],[herm(nl) for _ in axes]
    L=[random_array(nr,nl) for _ in axes]
    def principal(k):
        W=spin(cross(L,k))
        return np.block([[kron(s(k),C)+kron(I,lin(u,k)),W],
                         [adj(W),-kron(s(k),E)+kron(I,lin(v,k))]])
    A=[principal(k) for k in axes]
    if m:
        assert nr==nl
        d=[-m*(a-adj(a))/(2j) for a in L]
        g=[m*(a-b)/2 for a,b in zip(u,v)]
        B=kron(I,kron(I,herm(nr))+spin(d))+kron(X,kron(I,m*(C+E)/2)+spin(g))
    else:
        B=np.zeros_like(A[0])
    # A uniform all-k perturbation bound, including the low-k endpoint.
    scale=.38/(sum(op(x) for x in A)+(op(B)/m if m else 0))
    return lambda k:scale*(lin(A,k)+B)
random_rows=[]
for nr,nl,m in [(1,1,0.),(2,1,0.),(1,1,1.),(2,2,1.7)]:
    for trial in range(12):
        delta=perturb(nr,nl,m)
        comm_max=proj_max=herm_max=unit_max=0.
        margin=1.
        grid=([zero] if m else [])+[direction()*r for r in np.geomspace(1e-5,1e5,21)]
        for k in grid:
            ref=(kron(D(k,m),np.eye(nr)) if m else
                 block_diag(kron(s(k),np.eye(nr)),-kron(s(k),np.eye(nl))))
            w=omega(k,m)
            Q=ref/w
            h=(ref+delta(k))/w
            comm_max=max(comm_max,err(comm(h,Q)))
            proj_max=max(proj_max,err(P(h)-(np.eye(len(Q))-Q)/2))
            herm_max=max(herm_max,err(h-adj(h)))
            margin=min(margin,eigvalsh(mm(Q,h))[0])
            U=evolve(h,.77)
            unit_max=max(unit_max,err(mm(U,adj(U))-np.eye(len(h))))
        random_rows.append([nr,nl,m,trial,len(grid),comm_max,proj_max,herm_max,unit_max,margin])
table("random","R L mass trial points commutator projector hermiticity unitary margin",random_rows)
record("random_points",sum(x[4] for x in random_rows))
for i,key in enumerate(["commutator","projector","hermiticity","unitarity"],5):
    record("max_"+key,max(x[i] for x in random_rows))
record("min_margin",min(x[-1] for x in random_rows))
check("random perturbations, normalized projector and CAR",max(max(x[5:9]) for x in random_rows)<1e-11)
check("all k bound 0.62 respected on sample",metrics["min_margin"]>=.62-1e-12)

# Explicit controls and counterexamples. Negative eigenvalues are filled.
ez=axes[2]
def hel(k,a=.75,l=.25): return a*D(k)+l*kron(I,s(k))
def mix(k): return .8*kron(Z,s(k))+.2*kron(X,s(np.cross(ez,k)))
def weyl(k): return .85*s(k)+.15*k[2]*I
def stiff(k): return (1+.1*radius(k)**2)*D(k)
def charge(k): return D(k)+.3*np.eye(4)
def control(k): return D(k,2)
def tilt(k,mu): return D(k)+(.8*k[2]+mu)*np.eye(4)
def excitation(h,ref):
    # Project on *reference* empty and filled spaces. Only use when invariant.
    w,v=eigh(ref)
    return [float(eigvalsh(sign*mm(adj(v[:,mask]),h,v[:,mask]))[0])
            for sign,mask in [(1,w>0),(-1,w<0)]]
cases=[("standard",D,D),("helicity",hel,D),("chemical",charge,D),("mass2",control,D),
       ("tilt_stable",lambda k:tilt(k,.55),D),("tilt_unstable",lambda k:tilt(k,.8),D),
       ("cubic",stiff,D),("RL",mix,lambda k:D(k,0)),("Weyl",weyl,s)]
rstar=.25/np.sqrt(.75**2-.25**2)
radii=[0,.01,rstar,1.,4/3,2.,8.,32.]
controls=[]
for name,fn,ref in cases:
    for n in [axes[0],ez,-ez,np.array([2.,-1.,2.])/3]:
        for r in radii:
            if r==0 and name in ("Weyl","RL"): continue
            k=r*n
            h=fn(k)
            q=ref(k)
            p=P(q)
            e=eigvalsh(h)
            c=err(comm(h,p))/max(1.,op(h))
            part,hole=excitation(h,q) if c<1e-11 else ("","")
            controls.append([name,*n,r,err(P(h)-p),c,part,hole,min(abs(e))-r,
                             op(fn(2*k)-2*fn(k)+fn(zero))])
table("controls","name nx ny nz r P_error normalized_comm particle_min hole_min absE_minus_r affine_defect",controls)
for name,_,_ in cases:
    z=[w for w in controls if w[0]==name]
    say(name,"max projector error, min |E|-r, max affine defect",
        max(w[5] for w in z),min(w[9] for w in z),max(w[10] for w in z))
def group(tag): return [w for w in controls if w[0]==tag]
check("fixed sign examples",all(w[5]<1e-11 for w in controls if w[0] not in ("mass2","tilt_unstable")))
check("changed mass preserves forward bound but changes P",max(w[5] for w in group("mass2"))>.05
      and min(w[9] for w in group("mass2"))>0)
check("cubic control, stable and forward but nonaffine",max(w[10] for w in group("cubic"))>10
      and min(w[9] for w in group("cubic"))>0)
check("tilt plus charge, both sides of stability threshold",
      abs(min(w[8] for w in group("tilt_unstable"))+.2)<1.e-12 and
      abs(min(w[8] for w in group("tilt_stable"))-.05)<1.e-12)
check("common speeds with charge can violate forward spectrum",min(w[9] for w in group("chemical"))<-.2)
record("helicity_gap",min(min(w[7:9]) for w in group("helicity")))
record("helicity_lower_at_8",min(w[7] for w in group("helicity") if w[4]==8.))
spec_err=0.
speed_err=0.
for i in range(80):
    n=direction()
    r=10.**rng.uniform(-3,3)
    exact=np.sort([a*.75*omega(r*n)+b*.25*r for a in (-1,1) for b in (-1,1)])
    spec_err=max(spec_err,err(eigvalsh(hel(r*n))-exact)/omega(r*n))
    speed_err=max(speed_err,err(eigvalsh(hel(n)-hel(zero))-[-1.,-.5,.5,1.]))
    f=.2*radius(np.cross(ez,n))
    speed_err=max(speed_err,err(eigvalsh(mix(n))-[-.8-f,-.8+f,.8-f,.8+f]))
record("max_spectrum_err",spec_err)
record("max_speed_err",speed_err)
check("helicity branches, RL mixing and exact gap",max(spec_err,speed_err)<1.e-12
      and abs(metrics["helicity_gap"]-np.sqrt(.5))<1.e-12)

# A complete 16-state Fock-space computation at one momentum.
# This is independent of projecting the 4 by 4 matrices onto branch subspaces.
lower=np.array([[0,1],[0,0]],complex)
ann=[kron(*([Z]*i+[lower]+[I]*(3-i))) for i in range(4)]
def many(h):
    return sum(h[i,j]*mm(adj(ann[i]),ann[j]) for i in range(4) for j in range(4))
kf=np.array([.3,-.4,1.2])
h=hel(kf)
H=many(h)
ef,V=eigh(H)
E0,V0=eigh(many(D(kf)))
record("ground_infidelity_abs",abs(abs(mm(adj(V0[:,0:1]),V[:,0:1])[0,0])**2-1))
record("fock_gap",ef[1]-ef[0])
record("fock_gap_prediction",np.min(np.abs(eigvalsh(h))))
corr=np.array([[mm(adj(V[:,:1]),adj(b),a,V[:,:1])[0,0] for b in ann] for a in ann])
record("fock_cov_err",err(corr-P(D(kf))))
T=.63
U=evolve(H,T)
u=evolve(h,T)
car_err=0.
for i,a in enumerate(ann):
    at=mm(adj(U),a,U)
    for j,b in enumerate(ann):
        car_err=max(car_err,err(mm(at,adj(b))+mm(adj(b),at)-u[i,j]*np.eye(16)))
record("fock_car_err",car_err)
check("Fock-space ground state, gap, CAR and covariance",
      max(car_err,metrics["fock_cov_err"],metrics["ground_infidelity_abs"],
          abs(metrics["fock_gap"]-metrics["fock_gap_prediction"]))<1e-11)

# Reconstruct an affine generator from positive and negative Euclidean times.
# Construct the data from the full Fock Hamiltonian, not the 4x4 propagator.
def fock_data(h,t):
    E,V=eigh(many(h))
    g=V[:,:1]
    w=mm(V*np.exp(-t*(E-E[0])),adj(V))
    plus=np.hstack([mm(adj(a),g) for a in ann])
    minus=np.hstack([mm(a,g) for a in ann])
    gp=mm(adj(plus),w,plus)
    gm=-mm(adj(minus),w,minus).T
    return gp,gm
def reconstruct(plus,minus,Q,t):
    T=plus-minus
    d,U=eigh(T)
    if d[0]<=0: raise ValueError("transfer matrix not positive")
    return -mm(Q,U*np.log(d),adj(U))/t,d
tau=.65
tetra=np.array([[1.,1.,1.],[1.,-1.,-1.],[-1.,1.,-1.],[-1.,-1.,1.]])/np.sqrt(3.)
points=np.vstack((tetra,kf,8*ez))
euc=[]
recovery=[]
for tag,fn in [("standard",D),("helicity",hel),("chemical",charge)]:
    values=[]
    for k in points:
        q=D(k)/omega(k)
        gp,gm=fock_data(fn(k),tau)
        gp0,gm0=fock_data(fn(k),0.)
        est,ev=reconstruct(gp,gm,q,tau)
        delta=max(err(gp0-(np.eye(4)+q)/2),err(gm0+(np.eye(4)-q)/2))
        tdev=err(gp-gm-np.exp(-tau*omega(k))*np.eye(4))
        eig,U=eigh(fn(k))
        analytic=mm(U*np.exp(-tau*abs(eig)),adj(U))
        euc.append([tag,*k,tau,delta,tdev,err(gp-gm-analytic),ev[0],ev[-1],
                    np.exp(-tau*radius(k)),err(est-fn(k))])
        values.append(est)
    # Regular tetrahedron. sum k_i=0, sum k_i k_i^T=(4/3) I.
    B=sum(values[:4])/4
    A=[.75*sum(v*x[j] for x,v in zip(tetra,values[:4])) for j in range(3)]
    unseen=[direction()*r for r in np.geomspace(.01,10,40)]
    residual=max(err(B+lin(A,p)-fn(p))/omega(p) for p in unseen)
    recovery.append([tag,err(B-fn(zero)),max(err(A[j]-(fn(x)-fn(zero))) for j,x in enumerate(axes)),residual])
table("euclidean","name kx ky kz tau equal_time_err transfer_vs_standard transfer_err Tmin Tmax exp_minus_tau_r reconstruction_err",euc)
table("reconstruction","name B_err A_err heldout_relative_err",recovery)
record("Euclidean_equal_time_max_err",max(w[5] for w in euc))
record("Euclidean_transfer_max_err",max(w[7] for w in euc))
record("Euclidean_local_recovery_max_err",max(w[-1] for w in euc))
record("Euclidean_fit_max_err",max(max(w[1:]) for w in recovery))
for row in euc:
    if row[3]==8.: say("tau=.65 at k=8",row[0],"T_max",row[9],"forward limit",row[10])
check("independent Fock two-point data at zero and nonzero time",
      max(max(w[5],w[7]) for w in euc)<1.e-12)
check("Euclidean matrix logarithm reconstruction",max(w[-1] for w in euc)<1.e-10
      and max(max(w[1:]) for w in recovery)<1.e-11)
check("Euclidean forward-bound controls at k=8",
      all((w[9]<=w[10])==(w[0]=="standard") for w in euc if w[3]==8.))

# Nambu checks in the original, unrotated basis.
J=1j*Y
Vh=kron(Y,J)
def bdg(fn,pair,k):
    W=pair(k)
    return np.block([[fn(k),W],[adj(W),-fn(-k).T]])
def pair_w(k): return .2*mm(s(np.cross(ez,k)),J)
def pair_d(k): return .3*kron(Vh,J)
pairs=[]
for tag,fn,pair,ref in [
    ("W",lambda k:.8*s(k),pair_w,s),
    ("D+D",lambda k:kron(D(k),I),pair_d,lambda k:kron(D(k),I))]:
    d=len(fn(ez))
    flip=kron(X,np.eye(d))
    for n in [*axes,*[direction() for _ in range(8)]]:
        for r in [.01,1.,8.]:
            k=r*n
            h=bdg(fn,pair,k)
            p=block_diag(P(ref(k)),np.eye(d)-P(ref(-k)).T)
            principal=bdg(fn,pair,n)-bdg(fn,pair,zero)
            vmax=op(principal)
            exact_v=.8+.2*radius(np.cross(ez,n)) if tag=="W" else 1.
            e_min=min(abs(eigvalsh(h)))
            exact_min=(.8-.2*radius(np.cross(ez,n)))*r if tag=="W" else omega(k)-.3
            pairs.append([tag,*n,r,err(pair(k)+pair(-k).T),err(mm(flip,bdg(fn,pair,-k).conj(),flip)+h),
                          err(P(h)-p),vmax,abs(vmax-exact_v),e_min,abs(e_min-exact_min),e_min-r])
table("nambu","case nx ny nz r antisym PHS P_error max_speed speed_err min_absE E_err forward_margin",pairs)
record("max_Nambu_err",max(max(w[i] for i in [5,6,7,9,11]) for w in pairs))
check("Weyl and Dirac Nambu signs, antisymmetry, PHS and dispersion",metrics["max_Nambu_err"]<1e-11)

# Clifford relations and the large-momentum obstruction due to a commuting B.
def cliff(fn):
    B=fn(zero)
    A=[fn(k)-B for k in axes]
    n=len(B)
    ac=max(op(mm(a,b)+mm(b,a)-2*(i==j)*np.eye(n)) for i,a in enumerate(A) for j,b in enumerate(A))
    ab=max(op(mm(a,B)+mm(B,a)) for a in A)
    return ac,ab
rows=[]
for name,fn in [("standard",D),("mass2",control),("helicity",hel),("charge",charge),
                ("RL",mix),("Weyl",weyl),("fast",lambda k:1.1*D(k))]:
    ac,ab=cliff(fn)
    for r in [.125,1.,8.,128.]:
        dirs=[*axes,*(-axes),*[direction() for i in range(6)]]
        top=max(op(fn(k)-fn(zero)) for k in dirs)
        lo=min(min(abs(eigvalsh(fn(r*k))))-r for k in dirs)
        rows.append([name,r,ac,ab,top,lo])
table("clifford","name r max_AiAj_defect max_AiB_defect sampled_speed sampled_min_absE_minus_r",rows)
check("Clifford positive and negative controls",all(
      (max(w[2:4])<1e-12 if w[0] in ("standard","mass2") else max(w[2:4])>.01) for w in rows))

# Projected trace of real-time CAR with a compact, unit-peak detector.
# The 8-fold convolution of uniforms has radius R. Weight in Fourier space
# includes the division by the density at the detector center.
R=.08
spline=BSpline.basis_element(np.arange(9.),extrapolate=False)
peak=float(spline(4)*4/R)
def detector(y):
    return np.nan_to_num(spline(4+4*y/R),nan=0.)*4/(R*peak)
nodes,weights=leggauss(24)
def exact_detector(t,a,l,x):
    # Inverse Fourier transform of cos(a*t*omega)*cos(l*t*p).
    # Two shifted Klein-Gordon cosine kernels. Unit mass.
    T=a*t
    total=0.
    for shift in (-l*t,l*t):
        y=x-shift
        total+=.25*(detector(y-T)+detector(y+T))
        breaks=np.clip(y+np.linspace(-R,R,9),-T,T)
        for b,c in zip(breaks[:-1],breaks[1:]):
            if c<=b: continue
            z=(c+b)/2+(c-b)/2*nodes
            bessel_arg=np.sqrt(np.maximum(0.,T*T-z*z))
            f=np.divide(j1(bessel_arg),bessel_arg,out=np.full_like(z,.5),where=bessel_arg!=0)
            total-=.25*T*(c-b)/2*np.sum(weights*f*detector(z-y))
    return float(total)
def fourier(t,a,l,N,L):
    k=2*np.pi*np.fft.rfftfreq(N,L/N)
    f=np.cos(a*t*np.hypot(1,k))*np.cos(l*t*k)
    w=np.sinc(k*R/(8*np.pi))**8/peak
    return k,f*w
def fourier_at(x,L,k,w):
    z=w*np.cos(k*x)
    return (2*np.sum(z)-z[0]-z[-1])/L
front=[]
for tag,a,l in [("standard",1.,0.),("helicity",.75,.25)]:
    for t in [.5,1.,1.5]:
        for N,L in [(16384,16.),(32768,16.),(65536,32.)]:
            k,w=fourier(t,a,l,N,L)
            for s0 in [0.,.5,.7,1.,1.2]:
                x=s0*t
                direct=exact_detector(t,a,l,x)
                freq=fourier_at(x,L,k,w)
                front.append([tag,t,N,L,k[-1],s0,x,direct,freq,abs(direct-freq)])
                if t==1. and N==65536: say("front",tag,"x",s0,"real",direct,"Fourier",freq)
table("front","model t N period cutoff x_over_t center_x real fourier abs_diff",front)
record("max_front_err",max(row[-1] for row in front))
record("max_exterior_response",max(abs(row[-2]) for row in front if row[5]==1.2))
check("independent real and Fourier compact detector",metrics["max_front_err"]<1.e-10)
check("exterior control",metrics["max_exterior_response"]<1.e-10)
check("two positive fronts at t=1",all(row[-2]>.2 for row in front if row[0]=="helicity"
      and row[1]==1. and row[5] in (.5,1.)))
trace_err=0.
for p in np.linspace(-12,12,41):
    trace_err=max(trace_err,abs(np.trace(evolve(hel(p*ez),1.))/4-
                                 np.cos(.75*np.hypot(1,p))*np.cos(.25*p)))
record("trace_err",trace_err)
check("trace and matrix exponential agree",trace_err<1e-12)

# Plot the continuum formulas. The second panel uses the inverse Fourier series.
fig,ax=plt.subplots(1,2,figsize=(10.4,3.95),layout="constrained")
blue="#135C83"
orange="#BE491C"
ink="#17293D"
k=np.linspace(0,6,401)
ax[0].plot(k,k,color="#8995A1",ls="--",lw=1.3,label=r"$E=|k|$")
ax[0].plot(k,np.hypot(1,k),color=blue,lw=2,label=r"$E_0$")
ax[0].plot(k,.75*np.hypot(1,k)+.25*k,color=orange,lw=2,label=r"$E_+$")
ax[0].plot(k,.75*np.hypot(1,k)-.25*k,color=orange,lw=2,ls="-.",label=r"$E_-$")
ax[0].set(xlabel=r"$|k|$  (mass units)",ylabel="Excitation energy",xlim=(0,6),ylim=(0,6.35))
ax[0].legend(loc="upper left",ncols=2,frameon=False,fontsize=9)
ax[0].set_title("Excitations in the same vacuum",loc="left",color=ink,weight="bold",fontsize=12,pad=10)
N,L=32768,16.
xx=np.arange(N)*L/N
prof=[]
for name,a,l,color in [("Standard Dirac",1.,0.,blue),("Helicity split",.75,.25,orange)]:
    k,w=fourier(1.,a,l,N,L)
    z=np.fft.irfft(w,n=N)*N/L
    mask=(xx<=1.25)
    ax[1].plot(xx[mask],z[mask],lw=2.,color=color,label=name)
    prof.append(z[mask])
table("profile","x standard helicity",zip(xx[mask],*prof))
ax[1].set(xlabel=r"Detector center $x$  at $t=1$",ylabel="Smeared CAR trace / 4",xlim=(0,1.25),ylim=(-.06,.55))
ax[1].set_title("Two fronts inside one causal cone",loc="left",color=ink,weight="bold",fontsize=12,pad=10)
ax[1].set_xticks([0,.25,.5,.75,1.,1.25])
ax[1].legend(loc="upper left",frameon=False,fontsize=9)
for a in ax:
    a.spines[["top","right"]].set_visible(False)
    a.grid(True,color="#dfe5ed",lw=.65)
    a.set_axisbelow(True)
    a.tick_params(colors=ink)
fig.savefig(out/"front.png",dpi=185,bbox_inches="tight")
plt.close(fig)
summary={"seed":seed,"checks":checks,"metrics":metrics,
         "caution":"at m2=1.001, relative SVD threshold 1e-8 can overcount; use exact cross-block rank"}
(out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
say("Checks passed",sum(checks.values()),"/",len(checks),"elapsed_seconds",round(time.perf_counter()-start,4))
log.close()
if not all(checks.values()): raise SystemExit(1)
