"""Multiple real scalar Gaussian fields in three spatial dimensions. Pass a new output directory."""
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
from scipy.linalg import eigvalsh
from scipy.special import j1
from numpy.polynomial.legendre import leggauss
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
np.seterr(divide="raise", over="raise", invalid="raise")
start=time.perf_counter()
seed=520421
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
from scipy.special import gamma,jv,hyp0f1
from scipy.linalg import expm
say("BLAS requested one thread, float64, complex128 and exact symbolic algebra",np.geterr(),"seed",seed)
from scipy.linalg import block_diag
x,y,z,lam=sp.symbols("x y z lam",real=True)
xyz=(x,y,z)
s=x*x+y*y+z*z
j2=sp.Matrix([[0,1],[-1,0]])
i2=sp.eye(2)
o2=sp.zeros(2)
def sb(a,b,c,d):
    return a.row_join(b).col_join(c.row_join(d))
def canonical(A,Z,L):
    return sb(Z+L.H*A.inv()*L,L.H,L,A)
def simp(M):
    return M.applyfunc(sp.cancel)
def deg(e):
    e=sp.cancel(e)
    if e==0: return -1
    if not e.is_polynomial(*xyz):return -2
    return int(sp.Poly(e,*xyz).total_degree())
def mdeg(M):
    d=[deg(e) for e in M]
    return -2 if -2 in d else max(d)
def transform(H,T):
    inv=T.inv()
    return simp(inv.H*H*inv)
def Xmom(H,order):
    n=H.rows//2
    cc=sp.I*sb(sp.zeros(n),sp.eye(n),-sp.eye(n),sp.zeros(n))
    D=simp(cc*H)
    m=cc
    seq=[]
    for k in range(order+1):
        seq.append(m[:n,:n])
        if k<order: m=simp(D*m)
    return D,seq
def ident(M):return all(sp.cancel(q)==0 for q in M)
def hankel(m,j):return sb(m[j],m[j+1],m[j+1],m[j+2])
def test_exact(name,H,qq,full):
    n=H.rows//2
    D,m=Xmom(H,max(2*n-1,3))
    H0=hankel(m,0)
    F=simp(hankel(m,1)*H0.inv())
    tr2=sp.cancel(sp.trace(D*D))
    # Independent characteristic polynomials from first-order and reconstructed systems.
    cp=sp.Poly(sp.cancel((lam*sp.eye(2*n)-D).det(method="berkowitz")),lam)
    c=cp.all_coeffs()
    eq=sp.cancel((lam*sp.eye(2*n)-F).det(method="berkowitz")-cp.as_expr())==0
    d=[deg(q) for q in c[1:]]
    ok=all(-1<=r<=j for j,r in enumerate(d,1))
    obsok=all(mdeg(q)!=-2 for q in m[:2*n])
    fulltrace=mdeg(D)!=-2 and -1<=deg(tr2)<=2
    assert fulltrace==(ok and mdeg(D)!=-2)
    verdict=(ok and obsok,fulltrace)
    say("exact",name,"D",mdeg(D),"companion",mdeg(F),"M0..",*[mdeg(q) for q in m[:2*n]],
        "chi",d,"tr D^2",tr2,"qq/full",*verdict)
    return [name,n,mdeg(D),mdeg(F),",".join(str(mdeg(q)) for q in m[:2*n]),
            ",".join(map(str,d)),deg(tr2),eq,*verdict,qq,full,str(sp.factor(cp.as_expr()))]
P=sp.Matrix([[1+2*s,s],[s,4+2*s]])
P0=sp.diag(1+s,4+s)
mixed=sp.diag(P,i2)
std=sp.diag(P0,i2)
B=sp.I*j2/2+sp.diag(x/3,-z/5)
Z=sp.diag(1+s,4+s)+sp.I*y*j2/3
gyro=canonical(i2,Z,-sp.I*B/2)
W=sp.Matrix([[1,x*y],[0,1]])
R=sp.diag(1+s,1)
# A nonunimodular transformation hides a rational pole from q-commutators.
polymix=transform(mixed,sp.diag(W,W.inv().T))
hidden=transform(mixed,sp.diag(R,R.inv()))
hshift=transform(std,sb(i2,o2,sp.diag(1/(s+4),0),i2))
bad_q=transform(std,sp.diag(R.inv(),R))
fast=sp.diag(sp.diag(1+s+s*s,4+s),i2)
# First two nonzero scalar qq moments can look polynomial while the third fails.
late=sp.diag(sp.diag(1/(1+s)**2,4+s),sp.diag(1+s,1))
matches=transform(std,sp.diag(W,W.inv().T))
triple=sp.diag(sp.diag(1+s,4+s,9+s),sp.eye(3))
T3=sp.eye(3)
# reality and locality require the coefficient of an odd momentum to be imaginary
T3[0,1]=sp.I*x
triple=transform(triple,sp.diag(T3,T3.inv().H))
models=[("mixed",mixed,1,1),("gyro",gyro,1,1),("unimodular",polymix,1,1),
    ("hidden_pole",hidden,1,0),("rational_shear",hshift,1,0),
    ("bad_first",bad_q,0,0),("late_failure",late,0,0),("quartic",fast,0,0),
    ("matched",matches,1,1),("three",triple,1,1)]
exact=[test_exact(*row) for row in models]
table("symbolic","model N deg_D deg_companion moment_degrees chi_degrees deg_trace2 equivalent_char q_local all_local q_expected all_expected charpoly",exact)
check("exact characteristic equals Hankel reconstruction",all(row[7] for row in exact))
check("finite propagation criteria vs controls",all(tuple(row[8:10])==tuple(row[10:12]) for row in exact))
# Deliberately try to extend the scalar determinant identity by preserving order.
_,mom=Xmom(polymix,5)
# At n=2 derive a putative right factor, compare n=3
putative=simp((mom[1]**2).inv()*(mom[2]**2-mom[1]*mom[3]))
test=simp(mom[3]**2-mom[2]*mom[4]-mom[1]**2*putative**2)
witness=test.subs({x:1,y:1,z:0})
say("failure of ordered scalar recurrence at (1,1,0)",witness)
check("noncommuting counterexample detected",not ident(witness))
_,late_m=Xmom(late,5)
say("late M1,M3,M5 first entry",late_m[1][0,0],late_m[3][0,0],late_m[5][0,0])
check("later moment detects hidden pole",mdeg(late_m[3])>=0 and mdeg(late_m[5])==-2)

# Constant mass shells do not determine locality of the field residues.
# A rotated 3-component arrow matrix. Avoid factoring the 6x6 determinant:
# at zero L the characteristic is det(lam**2 I - A Hqq).
d=1+x**2
u=sp.Matrix([1-x*x,2*sp.I*x])/d
p3=sb(sp.Matrix([[3+s]]),u.H,u,(s+3)*i2)
r3=sp.diag(d,1,1)
w3=sp.diag(1/d,1,1)
q3=simp(w3*p3*w3)
h3=sp.diag(q3,r3**2)
_,m3=Xmom(h3,5)
masspoly=sp.prod(lam**2-s-j for j in [2,3,4])
fullchar=sp.cancel((lam**2*sp.eye(3)-r3**2*q3).det())
md=[mdeg(t) for t in m3]
say("three matched but nonlocal",sp.factor(fullchar),"M0..M5",md,
    "M5_22 minus diagonal",sp.factor(m3[5][1,1]-(s+3)**2))
check("three matching mass shells, first missed q pole at M5",
      fullchar.expand()==masspoly.expand() and min(md[:-1])>=-1 and
      md[-1]==-2 and sp.cancel((u.H*u)[0]-1)==0)
# Local shears can generate a nonstandard vacuum even with fixed spectral data.
# Nonzero common drift; test exact anisotropic cones and mass projectors.
g=x*x+2*y*y+3*z*z
drift=x/3+y/4
Dc=sp.I*sb(o2,i2,-sp.diag(1+g,4+g),o2)+drift*sp.eye(4)
tw=sp.diag(W,W.inv().T)
Dc=simp(tw*Dc*tw.inv())
Db=Dc-drift*sp.eye(4)
Jm=simp(Db**2-g*sp.eye(4))
proj=simp((4*sp.eye(4)-Jm)/3)
say("matched anisotropic with drift: centered trace defect",sp.trace(Jm),
    "projector degree",mdeg(proj))
check("matched anisotropic cone and local projectors",
      sp.trace(Jm)==10 and ident(proj*proj-proj) and ident(proj*Dc-Dc*proj)
      and sp.trace(proj)==2 and ident(Jm*proj-proj) and ident(Jm*(sp.eye(4)-proj)-4*(sp.eye(4)-proj)))

# Symmetric and skew matrices, with the spatial conjugation rule built in.
def mm(a,*rest):
    for b in rest: a=np.einsum("ij,jk->ik",a,b)
    return a
def norm(a): return float(np.linalg.norm(a))
def rel(a,b): return norm(a-b)/max(1.,norm(b))
def herm(a): return (a+a.conj().T)/2
def rmat(n): return rng.normal(size=(n,n))/np.sqrt(n)
def linear(n,k): return sum(rmat(n)*v for v in k)
def base(n,k):
    I=np.eye(n)
    L0=rmat(n)
    B=.35j*(L0-L0.T)+.3*herm(linear(n,k))
    L=-.5j*B
    m=rmat(n)+1j*linear(n,k)
    Z=(1+.6*sum(k*k))*I+.4*mm(m.conj().T,m)
    return np.block([[Z+mm(L.conj().T,L),L.conj().T],[L,I]]),Z,B
def pair(n):
    I=np.eye(n)
    return 1j*np.kron(np.array([[0.,1.],[-1.,0.]]),I)
def spectral(H,C):
    val,e=np.linalg.eigh(H)
    root=mm(e*np.sqrt(val),e.conj().T)
    inv=mm(e/np.sqrt(val),e.conj().T)
    w,Q=np.linalg.eigh(herm(mm(root,C,root)))
    modes=mm(inv,Q)
    V=mm(modes*(np.abs(w)/2),modes.conj().T)
    return w,V,modes
def moments(D,C,n):
    dc=C
    a=[]
    for j in range(4):
        a.append(dc[:n,:n])
        dc=mm(D,dc)
    return a
def rec(m):
    z,a,b,c=m
    return mm(np.block([[a,b],[b,c]]),np.linalg.inv(np.block([[z,a],[a,b]])))
def hamiltonian(n,k,cross):
    I=np.eye(n)
    O=np.zeros_like(I)
    H,Z,B=base(n,k)
    F=np.block([[O,I],[Z,B]])
    if cross:
        # Inverse of two polynomial triangular canonical shears at the sampled k.
        lo=.12*herm(rmat(n)+1j*linear(n,k))
        hi=.08*herm(rmat(n)*sum(k*k)+1j*linear(n,k))
        Tinv=mm(np.block([[I,O],[lo,I]]),np.block([[I,hi],[O,I]]))
        H=mm(Tinv.conj().T,H,Tinv)
    return herm(H),F
trials=[]
for n in (2,3,4,6):
    I=np.eye(n)
    C=pair(n)
    for cross in (False,True):
        sub=[]
        for _ in range(80):
            k=rng.uniform(-2.5,2.5,size=3)
            t=rng.uniform(.01,1.5)
            H0,F0=hamiltonian(n,k,cross)
            D=mm(C,H0)
            w,V,mode=spectral(H0,C)
            U=expm(-1j*t*D)
            qq=1j*mm(U,C)[:n,:n]
            u2=mm(mode*(w*np.exp(-1j*t*w)),mode.conj().T,C)
            F=rec(moments(D,C,n))
            O=np.vstack([np.eye(2*n)[:n],D[:n]])
            K0=mm(O,D,np.linalg.inv(O))
            pred=mm(expm(-1j*t*F),O,C)[:n,:n]*1j
            sort=lambda a:a[np.argsort(a.real)]
            sub.append([*k,t,eigvalsh(H0)[0],min(-w[n-1],w[n]),
                       rel(mm(V,C,V),C/4),rel(mm(U,C,U.conj().T),C),rel(mm(U,V,U.conj().T),V),
                       rel(U,u2),rel(F,K0),rel(qq,pred),rel(sort(np.linalg.eigvals(F0)),w),
                       norm(V[:n,n:])])
        v=np.asarray(sub)
        trials.extend([[n,int(cross),*t] for t in sub])
        say("modes",n,"shears",cross,"min H,|E|",*v[:,4:6].min(0),"max residuals",*v[:,6:-1].max(0))
table("modes","N shears x y z t min_H min_abs_E purity CCR V_stationary modes F_similar qq_rebuilt eig_original cross_norm",trials)
v=np.array(trials)
record("max_mode_residual",np.max(v[:,8:-1]))
check("640 positive 3D tests: purity, CCR, flow and Hankel",np.min(v[:,6:8])>0 and metrics["max_mode_residual"]<1e-9)
# Zero q-p covariance and uniform K still allow a nonlocal p equation.
gamma0=1.25
J=np.array([[0.,1.],[-1.,0.]])
C=pair(2)
special=[]
for r in np.r_[0.,np.geomspace(.01,100.,100)]:
    w=np.sqrt(np.array([1.,4.])+r*r)
    a,b=gamma0*w[::-1]/sum(w)
    L=np.array([[0.,a],[-b,0.]])
    K=np.diag(w*np.sqrt(1+(gamma0/sum(w))**2))
    calcH=np.block([[K**2,L.T],[L,np.eye(2)]])
    V=block_diag(np.linalg.inv(K),K)/2
    ev,V2,_=spectral(calcH,C)
    F=rec(moments(mm(C,calcH),C,2))
    G=np.block([[np.zeros((2,2)),np.eye(2)],[np.diag(w*w),1j*gamma0*J]])
    special.append([r,a,b,K[0,0],min(abs(ev)),rel(V2,V),rel(F,G)])
table("zero_cross","r a b K11 min_abs_E V_residual F_residual",special)
record("zero_cross_max_residual",np.max(np.array(special)[:,5:]))
check("nonpolynomial L, diagonal K and local q",metrics["zero_cross_max_residual"]<1e-10 and
      np.min(np.array(special)[:,3])>=1 and special[0][1]-special[-1][1]>.1)
# Fixed W. A and U_i need not commute. Compare direction-dependent characteristics
# to the normal flux of the 5N by 5N symmetric hyperbolic system in 3+1.
A=np.diag([1.,1.3])
Us=.18*np.array([[[0.,1.],[1.,0.]],[[1.,0.],[0.,-1.]],[[.6,.8],[.8,-.6]]])
R0=.12*J
fdirs=[]
for d in [*np.eye(3),*rng.normal(size=(157,3))]:
    d=d/norm(d)
    ud=np.einsum("i,ijk->jk",d,Us)
    flux=np.kron(np.eye(5),ud)
    for i in range(3):
        flux[:2,2+2*i:4+2*i]=-d[i]*A
        flux[2+2*i:4+2*i,:2]=-d[i]*A
    lo,hi=eigvalsh(ud-A)[0],eigvalsh(ud+A)[-1]
    el=eigvalsh(flux)
    rr=1.e5
    h=np.hypot(1.,rr)*A+rr*ud+1j*R0
    hn=np.hypot(1.,rr)*A-rr*ud+1j*R0
    fdirs.append([*d,lo,hi,max(abs(el[0]-lo),abs(el[-1]-hi)),
                  max(abs(eigvalsh(h)[-1]/rr-hi),abs(-eigvalsh(hn)[-1]/rr-lo))])
table("fixed_flux","nx ny nz lo hi flux_error high_k_error",fdirs)
record("fixed_flux_max_error",np.max(np.array(fdirs)[:,5]))
record("fixed_speed_max_error",np.max(np.array(fdirs)[:,6]))
check("noncommuting normal flux, 160 directions",metrics["fixed_flux_max_error"]<5.e-14 and metrics["fixed_speed_max_error"]<1.e-8)
# Unknown K and unequal limiting speeds.
G0=np.array([[2.,1.],[1.,2.]])
mass=np.diag([1.,4.])
slopes=[]
for r in np.geomspace(1.e-3,1.e5,129):
    eig=eigvalsh(mass+r*r*G0)
    analytic=(5+4*r*r+np.array([-1,1])*np.hypot(3,2*r*r))/2
    slopes.append([r,*np.sqrt(eig)/r,rel(analytic,eig)])
table("mixed_slopes","radius slow fast formula_residual",slopes)
record("mass_gradient_commutator",norm(mm(mass,G0)-mm(G0,mass)))
record("mixed_slow_high_k",slopes[-1][1])
record("mixed_fast_high_k",slopes[-1][2])
check("distinct speeds and no constant orthogonal diagonalizer",
      abs(slopes[-1][1]-1)<1.e-8 and abs(slopes[-1][2]-np.sqrt(3))<1.e-8 and
      max(row[-1] for row in slopes)<1.e-13 and metrics["mass_gradient_commutator"]>1.)
Rdet=.30
nu=12
def H(p):
    a=nu+1.5
    q=p*Rdet
    out=np.empty_like(q)
    low=q<1.
    out[low]=gamma(nu+1)/gamma(a+1)*hyp0f1(a+1,-q[low]**2/4)
    out[~low]=gamma(nu+1)*(2/q[~low])**a*jv(a,q[~low])
    return np.pi**1.5*Rdet**3*out
def avg(r,d):
    den=4*r*d*(nu+1)
    return Rdet**2*(np.maximum(0,1-((r-d)/Rdet)**2)**(nu+1)-
                     np.maximum(0,1-((r+d)/Rdet)**2)**(nu+1))/den
nodes,weights=leggauss(80)
def quad(func,a,b):
    if a>=b:return 0.
    return (b-a)/2*np.sum(weights*func((b+a)/2+(b-a)*nodes/2))
def real_kg(t,d):
    def inside(r):
        a=np.sqrt(np.maximum(0,t*t-r*r))
        return r*r*avg(r,d)*j1(a)/a
    return t*avg(t,d)-quad(inside,max(0,d-Rdet),min(t,d+Rdet))
def grid(limit,step):
    a,w=leggauss(32)
    p=(np.arange(0.,limit,step)[:,None]+(a[None,:]+1)*step/2).ravel()
    weights=np.tile(w,int(round(limit/step)))*step/2
    return p,weights
# Three-dimensional detector of the first initial velocity with all other data zero.
def smoothed(d,p,w):
    p2=p*p
    base=w*p2*H(p)/(2*np.pi**2)
    gap=np.hypot(3,2*p2)
    a=np.sqrt((5+4*p2-gap)/2)
    b=np.sqrt((5+4*p2+gap)/2)
    fa=np.sin(a)/a
    fb=np.sin(b)/b
    omega=np.sqrt(1+p2)
    f=np.sin(omega)/omega
    arr=base*np.array([.5*(fa+fb+3*(fa-fb)/gap),p2*(fb-fa)/gap,f,
                       -np.cos(omega)+f/(p2+4)])
    return np.array([np.sum(arr*np.sinc(p*r/np.pi),axis=1) for r in d])
def outside(d):
    assert d>1+Rdet
    h2=quad(lambda r:4*np.pi*r*r*(1-(r/Rdet)**2)**nu*np.sinh(2*r)/(2*r),0,Rdet)
    return h2*np.exp(-2*d)/(4*np.pi*d)*np.sinh(np.sqrt(3))/np.sqrt(3)
radii=np.array([.6,.95,1.,1.15,1.4,1.65,1.7,1.75,1.85,2.1,2.2,2.5])
data=[]
refs=[]
for cutoff,step in [(192,1.),(384,.5),(768,.25)]:
    vals=smoothed(radii,*grid(cutoff,step))
    refs.append(vals)
    data.extend([[cutoff,step,r,*q,real_kg(1.,r),outside(r) if r>1+Rdet else ""] for r,q in zip(radii,vals)])
table("detector","cutoff step d mixed11 mixed21 kg11 shear_qp11 kg_exact exterior_qp_exact",data)
ref=refs[-1]
record("detector_coarse_refine",np.max(abs(refs[0]-ref)))
record("detector_fine_refine",np.max(abs(refs[1]-ref)))
record("detector_kg_max_error",max(abs(row[2]-real_kg(1.,d)) for row,d in zip(ref,radii)))
record("detector_yukawa_max_error",max(abs(row[3]-outside(d)) for row,d in zip(ref,radii) if d>1+Rdet))
record("detector_mixed_exterior_max",np.max(abs(ref[radii>Rdet+np.sqrt(3),:2])))
for r,row in zip(radii,ref):say("3D detector",r,*row)
check("Fourier refinement, KG and exterior Yukawa independent controls",
      max(metrics[k] for k in ("detector_fine_refine","detector_kg_max_error","detector_yukawa_max_error"))<1.e-13)
check("finite mixed front, fast component and exterior shear tail",
      metrics["detector_mixed_exterior_max"]<1.e-13 and min(abs(ref[6,:2]))>1.e-4 and abs(ref[-2,3])>1.e-9)

# Independent radial PDE for w=r*q, a 3D spherically symmetric solution.
# Use odd data on [-4,4]. Fourth order space and Taylor-corrected centered time.
def solve_radial(h):
    nstep=round(2/h)
    dt=1./nstep
    n=round(4/h)
    xx=h*np.arange(-n,n+1)
    vel=np.zeros((2,len(xx)))
    vel[0]=xx*np.maximum(0.,1-(xx/Rdet)**2)**nu
    def scaled(w):
        a=np.zeros_like(w)
        a[:,2:-2]=(-w[:,:-4]+16*w[:,1:-3]-30*w[:,2:-2]+16*w[:,3:-1]-w[:,4:])*(dt/h)**2/12
        return mm(G0,a)-dt**2*mm(mass,w)
    v0=np.zeros_like(vel)
    v1=dt*(vel+scaled(vel)/6)
    for j in range(1,nstep):
        aa=scaled(v1)
        v0,v1=v1,2*v1-v0+aa+scaled(aa)/12
    return v1[:,n+np.rint(radii/h).astype(int)].T/radii[:,None]
conv=[]
errs=[]
for dx in (.01,.005,.0025,.00125):
    outfd=solve_radial(dx)
    errs.append(np.max(abs(outfd-ref[:,:2])))
    say("radial FD",dx,"max abs error",errs[-1])
    for r,rr,uu in zip(radii,ref,outfd):
        conv.append([dx,dx/2,r,*rr[:2],*uu,*abs(uu-rr[:2])])
table("radial","dx dt d fourier11 fourier21 fd11 fd21 err11 err21",conv)
record("fd_finest_error",errs[-1])
check("independent radial PDE converges to Fourier",errs[-1]<1.e-7 and min(np.array(errs[:-1])/errs[1:])>6)
# Plot physical and detector support separately.
plt.rcParams.update({"font.size":10,"axes.spines.right":False,"axes.spines.top":False})
fig,axs=plt.subplots(1,2,figsize=(11,4.1),layout="constrained")
ax=axs[0]
p=np.geomspace(.15,40.,200)
sq=np.hypot(3,2*p*p)
for sign,col,txt in [(-1,"#15656d","Slow branch"),(1,"#b85123","Fast branch")]:
    ax.plot(p,np.sqrt((5+4*p*p+sign*sq)/2)/p,color=col,label=txt,lw=2)
    ax.axhline(np.sqrt(2+sign),ls=":",color=col)
ax.set(xscale="log",ylim=(.7,4.8),xlabel="Momentum magnitude",ylabel=r"$E/|k|$",title="Two asymptotic speeds")
ax.legend(frameon=False)
ax=axs[1]
rr=np.linspace(.53,2.32,400)
outplot=smoothed(rr,*grid(384,.5))
ax.axvspan(1+Rdet,np.sqrt(3)+Rdet,alpha=.085,color="#b85123")
for j,col,txt in [(0,"#15656d",r"$q_1$"),(1,"#b85123",r"$q_2$")]:
    ax.plot(rr,1e3*outplot[:,j],color=col,label=txt,lw=2)
    ax.plot(radii,1e3*outfd[:,j],"o",color=col,mfc="white",ms=4)
for xx in (1+Rdet,np.sqrt(3)+Rdet):ax.axvline(xx,color="#626f79",lw=1.,ls="--")
ax.plot([],[],"o",ms=4,mec="#59636a",mfc="white",label="Radial PDE")
ax.set(xlim=(.53,2.32),xlabel=r"Radius at $t=1$",ylabel=r"Response $\times\,10^3$",title="Compact pulse in the first field")
ax.legend(frameon=False,loc="upper left")
fig.savefig(out/"mixed.png",dpi=160)
plt.close(fig)
say("checks",sum(checks.values()),"/",len(checks))
say("elapsed_seconds",round(time.perf_counter()-start,4))
(out/"summary.json").write_text(json.dumps(dict(seed=seed,checks=checks,metrics=metrics),indent=2,allow_nan=False)+"\n")
log.close()
if not all(checks.values()):raise SystemExit("at least one check failed")
