"""Free Maxwell and Proca generators in three spatial dimensions. Pass a new output directory."""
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
seed=419013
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
from scipy.linalg import expm
from itertools import combinations_with_replacement

# Exact coefficient-matching, with no ansatz for the coefficients of Q.
x=sp.Matrix(sp.symbols("x y z",real=True))
unit=sp.eye(3)
K=sp.Matrix([[0,-x[2],x[1]],[x[2],0,-x[0]],[-x[1],x[0],0]])
def both(C): return sp.diag(C,C)
def exact_constraints(proca, mass=1):
    variables=[]
    Q=sp.zeros(6)
    # Real symmetric coefficients at even degree, imaginary antisymmetric at odd.
    for degree in ([0,1,2] if proca else [2]):
        for indices in combinations_with_replacement(range(3),degree):
            mon=sp.prod(x[i] for i in indices)
            for i in range(6):
                for j in range(i+degree%2,6):
                    a=sp.Symbol('q'+str(len(variables)),real=True)
                    variables.append(a)
                    if degree%2:
                        Q[i,j]+=sp.I*a*mon
                        Q[j,i]-=sp.I*a*mon
                    else:
                        Q[i,j]+=a*mon
                        if i!=j: Q[j,i]+=a*mon
    rows=[]
    def add(expr,above=-1):
        for e in expr:
            if not e: continue
            for powers,c in sp.Poly(e,*x).terms():
                if sum(powers)>above:
                    for part in c.as_real_imag():
                        if part!=0: rows.append(part)
    if proca:
        m=sp.Integer(mass)
        U=(m*unit).col_join(sp.I*K)
        V=unit.col_join(sp.I*x.T/m)
        L=sp.diag(U,V)
        J=sp.zeros(6)
        J[:3,3:]=unit
        J[3:,:3]=-unit
        G=L.H*L
        add(Q*G*J-J*G*Q)
        add(L*Q*L.H,above=2)
    else:
        C=sp.zeros(6)
        C[:3,3:]=-K
        C[3:,:3]=K
        add(sp.diag(x.T,x.T)*Q)
        add(Q*C-C*Q)
    def dimension():
        A,y=sp.linear_eq_to_matrix(rows,variables)
        assert y.is_zero_matrix
        r=A.to_DM().rank()
        return [len(rows),len(variables),r,len(variables)-r]
    unconstrained=dimension()
    for R in (sp.Matrix([[1,0,0],[0,0,-1],[0,1,0]]),
              sp.Matrix([[0,-1,0],[1,0,0],[0,0,1]])):
        add(Q.xreplace(dict(zip(x,R*x)))-both(R)*Q*both(R.T))
    return unconstrained,dimension()
ranks=[]
for pro,mass in [(False,0),(True,1),(True,2)]:
    for rotations,vals in enumerate(exact_constraints(pro,mass)):
        tag="Proca" if pro else "Maxwell"
        row=[tag,mass,rotations,*vals,1 if rotations else (10 if pro else 4)]
        ranks.append(row)
        say("exact",*row)
table("rank","field mass cubic_symmetry equations unknowns rank nullity predicted",ranks)
check("exact dimensions and proper rotation restrictions",all(row[-2]==row[-1] for row in ranks))
# On a ray the equations for an unequal mass pair read p f(r)=g(r),
# p=omega_b/omega_a, f,g cubic. Separate even and odd with +/-r.
sep=[]
for a,b in [(0,1),(1,2),(1,sp.Rational(1001,1000))]:
    rows=[]
    for j in range(1,5):
        p=1+sp.Rational(j,5)*((b-a)/sp.Integer(a) if a else 1)
        r2=(b*b-p*p*a*a)/(p*p-1)
        assert r2>0 and p*p*(r2+a*a)==r2+b*b
        rows.append([p,p*r2,-1,-r2])
    det=sp.Matrix(rows).det()
    sep.append([a,b,det])
    say("exact unequal-mass det",a,b,det)
table("separation","m1 m2 determinant",sep)
check("no unequal mass mixing on any ray",all(row[-1]!=0 for row in sep))

def mm(*args):
    a=args[0]
    for b in args[1:]:
        a=np.einsum("ij,jk->ik",a,b,optimize=False)
    if not np.all(np.isfinite(a)): raise FloatingPointError("nonfinite product")
    return a
def ad(a): return a.conj().T
def norm(v): return float(np.linalg.norm(v))
def err(a): return float(np.max(np.abs(a)))
def scaled(delta,ref): return err(delta)/max(1.,err(ref))
def dot(x,y): return np.sum(x*y)
def cross(k):
    i,j,l=k
    return np.array([[0,-l,j],[l,0,-i],[-j,i,0]])
def randdir():
    n=rng.normal(size=3)
    return n/norm(n)
def block(a,b,c,d): return np.block([[a,b],[c,d]])
I=np.eye(3)
ex,ey,ez=I
O=np.zeros((3,3))
zero=np.zeros(3)
CJ=1j*block(O,I,-I,O)
def embedding(k,m):
    U=np.vstack([m*I,1j*cross(k)])
    V=np.vstack([I,1j*k[None,:]/m])
    return block_diag(U,V)
def proca(k,m,a,u,b,v):
    w=np.hypot(m,norm(k))
    kk=np.outer(k,k)
    R=I+kk/m**2
    S=w*w*I-kk
    T=1j*(np.outer(k,v)-np.outer(v,k))/m
    A=a*R+T
    B=-m*mm(R,cross(b))+1j*dot(u,k)*I
    P=a*S+m*m*T
    Q=block(A,B,ad(B),P)
    D=mm(Q,CJ)
    # Positive-frequency formula from normalized creation/annihilation operators.
    W=np.cross(v,k)+w*b-k*dot(k,b)/(w+m)
    h=(a*w+dot(u,k))*I+1j*cross(W)
    return Q,D,h
def normalized(k,m):
    w=np.hypot(m,norm(k))
    rp=I+np.outer(k,k)/(m*(w+m))
    rm=I-np.outer(k,k)/(w*(w+m))
    r=np.sqrt(w/2)
    T=block(r*rm,1j*rp/(2*r),r*rm,-1j*rp/(2*r))
    Ti=block(rp/(2*r),rp/(2*r),-1j*r*rm,1j*r*rm)
    return T,Ti
def unitary(h,t):
    l,U=eigh(h)
    return mm(U*np.exp(-1j*t*l),ad(U))
def splitting(k,m,b,v):
    w=np.hypot(m,norm(k))
    return np.sqrt(max(0.,norm(w*b+np.cross(v,k))**2-dot(b,k)**2))
def vmax_n(n,a,u,b,v):
    return a+dot(u,n)+norm(b-dot(b,n)*n+np.cross(v,n))
def reference_cov(k,m):
    w=np.hypot(m,norm(k))
    return block_diag((I+np.outer(k,k)/m**2)/(2*w),(w*w*I-np.outer(k,k))/(2*w))

# Mixed linear perturbations with a guaranteed stability margin, and the exact
# spherical-front counterexample. Each of 3 polarizations is retained.
lam=.2
model=(1-lam,-lam*ez,lam*ex,lam*ey)
base=(1.,zero,zero,zero)
samples=[]
for j in range(34):
    if j==0: par=base
    elif j==1: par=model
    else: par=(1.,.12*randdir(),.24*randdir(),.22*randdir())
    a,u,b,v=par
    m=[1.,.7,2.][j%3] if j>1 else 1.
    errors=np.zeros(10)
    margin=5.
    for k in [zero,*[r*m*randdir() for r in np.geomspace(.005,18.,16)],m*ez,-m*ez]:
        Q,D,h=proca(k,m,*par)
        _,Dm,hm=proca(-k,m,*par)
        L=embedding(k,m)
        C=mm(L,CJ,ad(L))
        H=mm(L,Q,ad(L))
        w=np.hypot(m,norm(k))
        T,Ti=normalized(k,m)
        target=block_diag(h,-hm.T)
        prop=expm(-.37j*D)
        checkprop=mm(Ti,block_diag(unitary(h,.37),unitary(-hm.T,.37)),T)
        cov=reference_cov(k,m)
        shifted=mm(prop,cov,ad(prop))
        eta=splitting(k,m,b,v)
        energies=eigvalsh(h)
        margin=min(margin,energies[0]/w)
        dev=[scaled(mm(C,C,C)-w*w*C,w*w*C),
             scaled(mm(H,C)-mm(C,H),w*H),
             scaled(mm(T,D,Ti)-target,target),
             scaled(Dm+D.conj(),D),
             scaled(prop-checkprop,prop),
             scaled(shifted-cov,cov),
             scaled(mm(prop,CJ,ad(prop))-CJ,CJ),
             scaled(energies-(a*w+dot(u,k)+np.arange(-1,2)*eta),energies),
             scaled(mm(L,cov,ad(L))-mm(C,C)/(2*w),C),
             max(0.,-eigvalsh(H)[0])/max(1.,err(H))]
        errors=np.maximum(errors,dev)
    samples.append([j,m,*u,*b,*v,margin,*errors])
table("proca_random","trial m ux uy uz bx by bz vx vy vz min_E_over_w C3 commute normal_modes reality propagation covariance CCR energy physical_cov Q_negative",samples)
record("proca_points",len(samples)*19)
for i,key in enumerate("C3 commute normal_modes reality propagation covariance CCR energy physical_cov Q_negative".split()):
    record("proca_max_"+key,max(row[12+i] for row in samples))
check("Proca 10-component embedding, CCR, covariance and independent propagation",
      max(max(row[12:]) for row in samples)<3e-10)
check("Proca stable lower bounds",all(row[11]>(.199999 if row[0]==1 else .419999) for row in samples))

# Cone saturation everywhere. Tilted branches have known global lower bounds.
spheres=[]
for n in [ex,ey,ez,-ez,*[randdir() for _ in range(196)]]:
    a,u,b,v=model
    c=vmax_n(n,*model)
    split=splitting(n,0,b,v)
    gap=0.
    for r in [.01,.5,1.,8.,64.]:
        k=r*n
        h=proca(k,1,*model)[2]
        w=np.hypot(r,1.)
        exact=np.sort([w-j*lam*(w+k[2]) for j in range(3)])
        gap=max(gap,err(eigvalsh(h)-exact)/w)
    spheres.append([*n,c,split,lam*(1+n[2]),gap])
table("directions","nx ny nz vmax splitting analytic_splitting E_error",spheres)
record("speed_sphere_err",max(abs(row[3]-1) for row in spheres))
record("three_branch_err",max(row[6] for row in spheres))
check("single Proca all-direction spherical outer front",
      max(max(abs(row[3]-1),abs(row[4]-row[5]),row[6]) for row in spheres)<1.e-12)
gaps=[]
for j in range(3):
    c=1-j*lam
    tilt=j*lam
    low=np.sqrt(c*c-tilt*tilt)
    kz=tilt/low
    e=eigvalsh(proca(kz*ez,1,*model)[2])[2-j]
    at8=eigvalsh(proca(8*ez,1,*model)[2])[2-j]
    gaps.append([j,kz,low,e,at8,at8-8,1-2*j*lam,-1.])
    say("branch",*gaps[-1])
table("branches","j kz_at_min exact_min observed_min E_at_8 E_minus_8 right_front left_front",gaps)
check("exact gaps and violation of forward bound",all(abs(z[2]-z[3])<1.e-12 for z in gaps)
      and gaps[-1][5]<-6 and gaps[0][5]>0)
# Test stability and speed separately on an example with a large axial spin.
controls=[]
for tag,par in [("standard",base),("spherical",model),("superluminal",(1.1,zero,zero,zero)),
                ("unstable",(.55,zero,.7*ez,zero)),("subluminal",(.7,zero,zero,zero))]:
    ns=[ex,ey,ez,-ez,*[randdir() for _ in range(16)]]
    outer=max(vmax_n(n,*par) for n in ns)
    lo=min(eigvalsh(proca(r*n,1,*par)[2])[0] for n in ns for r in [0,1,8])
    forward=min(eigvalsh(proca(8*n,1,*par)[2])[0]-8 for n in ns)
    controls.append([tag,outer,lo,forward])
table("controls","model max_speed sampled_min_E sampled_min_E_minus_8",controls)
check("separate cone and stability controls",controls[2][1]>1 and controls[2][3]>0
      and controls[3][2]<0 and controls[4][3]<0)

# Real Maxwell: B and canonical momentum p=-E. A_T is not part of the local test.
def maxwell(k,c=.75,delta=.25):
    r=norm(k)
    M=cross(k)
    PT=I-np.outer(k,k)/r**2
    C=block(O,-M,M,O)
    helicity=block_diag(1j*M/r,1j*M/r)
    D=mm(c*np.eye(6)+delta*helicity,C)
    Q=mm(D,C)
    return C,D,Q,block_diag(PT,PT)
mx=[]
for n in [ex,ey,ez,*[randdir() for _ in range(37)]]:
    for r in [.04,1.,9.]:
        k=r*n
        C,D,Q,P=maxwell(k)
        t=.63
        U=unitary(D,t)
        heights=eigvalsh(D)
        E=eigvalsh(Q)/(r*r)
        dual=1j*block(O,I,-I,O)
        Hdual=mm(C+.2*dual,C)
        _,D0,_,_=maxwell(k,1.,0.)
        U0=unitary(D0,t)
        analytic=np.cos(r*t)*C-1j*r*np.sin(r*t)*P
        mx.append([r,*n,err(mm(C,C)/r**2-P),err(mm(P,D)-D),
                   err(mm(U,P,ad(U))-P),err(mm(U,C,ad(U))-C),
                   err(mm(U0,C)-analytic),err(heights/r-[-1.,-.5,0.,0.,.5,1.]),
                   E[2],eigvalsh(Hdual)[0]/r])
table("maxwell","r nx ny nz C2 transversality covariance CCR standard_kernel helicity_spectrum pos_min dual_Q_min_over_r",mx)
record("maxwell_max_err",max(max(row[4:10]) for row in mx))
check("Maxwell constraints, vacuum and helicity spectrum",metrics["maxwell_max_err"]<1e-11 and min(z[-2] for z in mx)>.49)
check("Maxwell constant duality shift fails positivity near k=0",min(z[-1] for z in mx)<-.15)
# Helicity splitting is stable but not analytic at k=0.
def odd_difference(p):
    def q(k): return maxwell(k*ez)[2]
    return err(q(2*p)-2*q(p)+2*q(-p)-q(-2*p))/p**2
record("maxwell_normalized_odd_defect",odd_difference(.5))
check("Maxwell odd quadratic defect",all(abs(odd_difference(r)-1)<1.e-12 for r in [.01,.5,3.]))
for p in [.01,1.,7.,-1.1,-8.]:
    C,D,_,_=maxwell(p*ez)
    for t in [.4,1.]:
        val=mm(unitary(D,t),C)[0,1]
        pred=-p*np.cos(.75*abs(p)*t)*np.sin(.25*abs(p)*t)
        if abs(val-pred)>1e-12: raise ArithmeticError("Maxwell xy convention")

# A compact normalized detector, based on eight convolutions of uniform densities.
Rdet=.08
curve=BSpline.basis_element(np.arange(9.),extrapolate=False)
peak=float(curve(4)*4/Rdet)
def kernel(y):
    return np.nan_to_num(curve(4+4*y/Rdet),nan=0.)*4/Rdet
def weight(p):
    return np.sinc(p*Rdet/(8*np.pi))**8
nodes,weights=leggauss(24)
def integrate_det(f,x,start=-np.inf,end=np.inf):
    breaks=np.clip(x+np.linspace(-Rdet,Rdet,9),start,end)
    total=0.
    for aa,bb in zip(breaks[:-1],breaks[1:]):
        if bb<=aa: continue
        z=(aa+bb)/2+(bb-aa)/2*nodes
        total+=(bb-aa)/2*np.sum(weights*kernel(z-x)*f(z))
    return float(total)
check("compact detector normalization",abs(integrate_det(lambda y:1.,1.)-1)<1e-13)
def quadrature(end,step=4):
    z=np.arange(0,end,step)[:,None]+step*(1+nodes[None,:])/2
    return z.ravel(),(np.ones_like(z)*weights[None,:]*step/2).ravel()
# Outside the putative cone, use a continuous p-integral to avoid periodic images.
tails=[]
for cutoff in (4096,8192):
    p,wt=quadrature(cutoff)
    wt*=weight(p)/np.pi
    w=np.hypot(1,p)
    for x0 in [1.2,1.5,2.0]:
        t=1.
        M=-p*np.cos(.75*p*t)*np.sin(.25*p*t)
        mf=np.sum(wt*M*np.sin(x0*p))
        ma=integrate_det(lambda z:z/np.pi*(1/(1-z*z)**2-.5/(.25-z*z)**2),x0)
        # Standard Maxwell commutator at the same point in its xx component, times i.
        mc=np.sum(wt*p*np.sin(p)*np.cos(x0*p))
        # Smooth Proca longitudinal-speed deformation. Test i K_pp(t)/t, or
        # its exact t=0 limit. Q_pp,zz = 1 - .5 p^2/(p^2+1) on the z axis.
        g=1-.5*p*p/(1+p*p)
        pp=wt*np.cos(x0*p)
        limit=integrate_det(lambda z:.25*np.exp(-np.abs(z)),x0)
        val0=np.sum(pp*g)
        ratios=[np.sum(pp*g*np.sinc(g*w*tau/np.pi)) for tau in (.5,.1,.01,.001)]
        tails.append([cutoff,x0,ma,mf,abs(ma-mf),mc,limit,val0,abs(limit-val0),*ratios])
        if cutoff==8192: say("outside",*tails[-1])
table("tails","cutoff center Maxwell_exact_ImKxy Maxwell_p error Maxwell_standard_iKxx Proca_exact_limit Proca_p_limit error_limit iKpp_over_t_0.5 t0.1 t0.01 t0.001",tails)
record("tail_maxwell_err",max(z[4] for z in tails))
record("tail_proca_err",max(z[8] for z in tails))
record("tail_standard_maxwell",max(abs(z[5]) for z in tails))
check("stable Maxwell split has nonzero exterior response",max(z[4] for z in tails)<1e-9 and min(z[3] for z in tails)>.01)
check("standard Maxwell exterior zero control",metrics["tail_standard_maxwell"]<1.e-9)
check("isotropic Proca deformation exterior and t->0 limit",max(z[8] for z in tails)<1.e-10
      and all(abs(z[-1]-z[6])<1.e-7 and z[-1]>.02 for z in tails))
# A compact check of the spurious nonlocality of A_T at equal time.
# Along the outer z axis, the off-origin inverse transform of P_T,zz is 2/(4 pi z^3).
gauge=[]
for z in [.6,1.,1.8]:
    for h in [.005,.001,.0002]:
        f=lambda z:1/(4*np.pi*z)
        estimate=(f(z+h)+f(z-h)-2*f(z))/(h*h)
        expected=1/(2*np.pi*z**3)
        gauge.append([z,h,estimate,expected,abs(estimate/expected-1)])
table("gauge","z h finite_difference exact relative_err",gauge)
check("transverse delta tail orientation",max(z[-1] for z in gauge if z[1]==.0002)<1e-6)

# Trace of the canonical commutator times CJ, divided by six.
# The projected observable is a constant linear combination of local commutators.
def p_trace(p,t,l):
    w=np.hypot(1.,p)
    return sum(np.exp(1j*j*l*t*p)*np.cos((1-j*l)*t*w) for j in range(3))/3
tr_err=0.
for p in np.linspace(-12,12,49):
    for l,par in [(0.,base),(lam,model)]:
        D=proca(p*ez,1,*par)[1]
        tr_err=max(tr_err,abs(np.trace(expm(-.77j*D))/6-p_trace(p,.77,l)))
record("canonical_trace_max_err",tr_err)
check("canonical matrix exponential vs three branch trace",tr_err<1e-10)
def kg(t,y):
    def tail(z):
        d=np.sqrt(np.maximum(0.,t*t-z*z))
        f=np.divide(j1(d),d,out=np.full_like(d,.5),where=d!=0)
        return -.5*t*f
    return (.5*(kernel(y-t)+kernel(y+t))+integrate_det(tail,y,-t,t))/peak
def p_exact(t,x,l):
    return sum(kg((1-j*l)*t,x+j*l*t) for j in range(3))/3
def p_hat(t,l,N,L):
    p=2*np.pi*np.fft.rfftfreq(N,L/N)
    return p,p_trace(p,t,l)*weight(p)/peak
def p_fft_at(x,L,p,w):
    z=(w*np.exp(1j*p*x)).real
    return (2*np.sum(z)-z[0]-z[-1])/L
front=[]
for tag,l in [("standard",0.),("spherical",lam)]:
    for t in [.5,1.,1.5]:
        for N,L in [(16384,16.),(32768,16.),(65536,32.)]:
            p,w=p_hat(t,l,N,L)
            for ratio in [-1.2,-1.,-.4,.2,.4,.6,.8,1.,1.2]:
                center=t*ratio
                real=p_exact(t,center,l)
                freq=p_fft_at(center,L,p,w)
                front.append([tag,t,ratio,N,L,p[-1],real,freq,abs(real-freq)])
                if t==1 and N==65536: say("front",tag,"x/t",ratio,"Bessel",real,"Fourier",freq)
table("front","model t x_over_t N L cutoff Bessel Fourier abs_err",front)
record("max_front_err",max(z[-1] for z in front))
record("max_front_exterior",max(abs(z[-2]) for z in front if abs(z[2])>1))
check("compact Bessel vs Fourier, all projected Proca profiles",metrics["max_front_err"]<1.e-10)
check("inside and outside Proca cone",metrics["max_front_exterior"]<1.e-10
      and all(z[-2]>.14 for z in front if z[0]=="spherical" and z[2] in [-1.,.2,.6,1.]))

# Euclidean two-sided correlators. Construct from annihilation and creation
# blocks independently and invert only on the physical rank-six subspace.
tau=.65
eu=[]
for tag,par in [("standard",base),("spherical",model)]:
    for k in [zero,ex,ez,-ez,8*ez,-8*ez,4*ey,*[randdir()*3 for _ in range(10)]]:
        Q,D,h=proca(k,1,*par)
        hm=proca(-k,1,*par)[2]
        w=np.hypot(1,norm(k))
        L=embedding(k,1)
        C=mm(L,CJ,ad(L))
        proj=mm(C,C)/(w*w)
        Ti=normalized(k,1)[1]
        F=mm(L,Ti)
        gram=mm(ad(F),F)/w
        def damp(g):
            dg,ug=eigh(g)
            return mm(ug*np.exp(-tau*dg),ad(ug))
        pos,neg=F[:,:3],F[:,3:]
        T=(mm(pos,damp(h),ad(pos))+mm(neg,damp(hm.T),ad(neg)))/w
        vals,U=eigh(T)
        keep=vals>1.e-10
        if keep.sum()!=6: raise ArithmeticError("wrong physical rank")
        U=U[:,keep]
        absolute=mm(U*(-np.log(vals[keep])/tau),ad(U))
        Qest=mm(absolute,C,C)/w
        target=mm(L,Q,ad(L))
        eu.append([tag,*k,err(gram-np.eye(6)),err(mm(F,ad(F))/w-proj),
                   err(vals[:4]),vals[-1],np.exp(-tau*norm(k)),scaled(Qest-target,target)])
        if k[2]==8.: say("Euclidean",tag,"Tmax bound reconstruction",*eu[-1][-3:])
table("euclidean","model kx ky kz gram equal_time null_max Tmax upper_bound Q_relative_error",eu)
record("max_Euclidean_recovery",max(z[-1] for z in eu))
check("Euclidean physical projection and Q recovery",all(max(z[4:7])<1.e-11 and z[-1]<1.e-10 for z in eu))
check("Euclidean forward bound, standard vs spherical example at k=8",
      all((row[7]<=row[8])==(row[0]=="standard") for row in eu if row[3]==8.))

# A compact two-panel summary of two different locality tests.
blue,orange,ink="#135C83","#B94720","#172D43"
fig,ax=plt.subplots(1,2,figsize=(11.2,4.1),layout="constrained")
N,L=32768,16.
xx=(np.arange(N)-N//2)*L/N
mask=abs(xx)<1.28
prof=[]
for name,l,c in [("Standard",0.,blue),("Split modes",lam,orange)]:
    p,w=p_hat(1.,l,N,L)
    z=np.fft.fftshift(np.fft.irfft(w,n=N))*N/L
    ax[0].plot(xx[mask],z[mask],lw=2.2,color=c,label=name)
    prof.append(z[mask])
table("profile","z standard spherical",zip(xx[mask],*prof))
ax[0].set(xlim=(-1.25,1.25),ylim=(-.06,.57),xlabel=r"Detector center $z$ at $t=1$",ylabel="Smeared trace / 6")
ax[0].set_xticks([-1.,-.6,-.2,.2,.6,1.])
ax[0].legend(frameon=False,loc="upper center",fontsize=9)
ax[0].set_title("Proca   |   Same outer cone",loc="left",color=ink,weight="bold",fontsize=12,pad=10)
zz=np.linspace(1.15,2.2,201)
yy=[integrate_det(lambda z:z/np.pi*(1/(1-z*z)**2-.5/(.25-z*z)**2),zz0) for zz0 in zz]
ax[1].plot(zz,yy,c=orange,lw=2,label="Split helicities, exact")
ax[1].scatter([z[1] for z in tails[-3:]],[z[3] for z in tails[-3:]],facecolors="white",
               edgecolors=ink,s=34,zorder=3,label="Fourier integral")
ax[1].set(yscale="log",xlim=(1.13,2.22),ylim=(.018,6.5),xlabel=r"Exterior detector center $z$ at $t=1$",
          ylabel=r"Smeared Im $K_{B_x B_y}$")
ax[1].legend(frameon=False,loc="upper right",fontsize=9)
ax[1].set_title("Maxwell   |   Leakage outside the cone",loc="left",color=ink,weight="bold",fontsize=12,pad=10)
for a in ax:
    a.grid(True,color="#dce3e9",lw=.65)
    a.set_axisbelow(True)
    a.spines[["top","right"]].set_visible(False)
    a.tick_params(colors=ink)
fig.savefig(out/"front.png",dpi=170,bbox_inches="tight")
plt.close(fig)
(out/"summary.json").write_text(json.dumps({"seed":seed,"checks":checks,"metrics":metrics},
                                           indent=2,allow_nan=False)+"\n")
say("Checks passed",sum(checks.values()),"/",len(checks),"elapsed_seconds",round(time.perf_counter()-start,4))
log.close()
if not all(checks.values()): raise SystemExit(1)
