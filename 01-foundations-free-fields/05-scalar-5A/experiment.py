"""Single real scalar Gaussian states in three spatial dimensions. Pass a new output directory."""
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
seed=510421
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

# Exact checks in three indeterminates, with a drift not parallel to a principal axis.
x,y,z=sp.symbols('x y z',real=True)
xyz=(x,y,z)
P=1+(x+y/3)**2+(y-z/4)**2+(2*z)**2
P=sp.expand(P)
b=x/5-y/7+z/9
D=sp.expand(b**2-P)
f=1+x**4+(y*z+x**2)**2
# M_n from binomial expansion, independent of the recurrence
M=[sp.Poly(f*sum(sp.binomial(n,j)*b**(n-j)*P**((j-1)//2)
       for j in range(1,n+1,2)),*xyz,domain=sp.QQ) for n in range(11)]
Bp=sp.Poly(2*b,*xyz,domain=sp.QQ)
Dp=sp.Poly(D,*xyz,domain=sp.QQ)
mom=[]
for n in range(1,10):
    rec=M[n+1]-Bp*M[n]+Dp*M[n-1]
    cas=M[n]**2-M[n-1]*M[n+1]-M[1]**2*Dp**(n-1)
    mom.append([n,M[n].total_degree(),len(M[n].terms()),int(rec.is_zero),int(cas.is_zero)])
table("moments","n degree terms recurrence_zero determinant_zero",mom)
say("exact moment rows",mom)
check("recurrence and determinant polynomials in 3 variables",all(r[-2:]==[1,1] for r in mom))

# Multipliers of sin(t sqrt(P))/sqrt(P). Denominator tests with exact cancellation.
J=sp.Matrix([[0,1],[-1,0]])
def test_matrix(a,g):
    return sp.Matrix([[a,g],[g,sp.cancel((P+g**2)/a)]])
T=sp.Matrix([[1,x*y+z**2],[0,1]])*sp.Matrix([[1,0],[x**2-z*y,1]])
standard=sp.diag(1,P)
rev=sp.diag(P,1)
cases=[
 ("KG",standard,1),("swap",rev,1),("shear_8",test_matrix(1,(x*x+2*y*y+z*z)**4),1),
 ("rational_shear",test_matrix(P+1,1),1),
 ("phi_only",test_matrix((P+3)/4,0),0),("bad_shear",test_matrix(1,1/(1+x*x+y*y+z*z)),0),
 ("two_shears",T*standard*T.T,1)]
def degree(q):
    a=sp.cancel(q)
    if not a.is_polynomial(*xyz): return -2
    if a==0: return -1
    return int(sp.Poly(a,*xyz).total_degree())
case_rows=[]
for tag,A,ans in cases:
    d=[degree(A[0,0]),degree(A[0,1]),degree(A[1,1])]
    det0=int(sp.cancel(A.det()-P)==0)
    L=A*J
    kg0=int(all(sp.cancel(w)==0 for w in L*L+P*sp.eye(2)))
    case_rows.append([tag,*d,degree(A[0,1]/A[0,0]),det0,kg0,int(min(d)>=-1),ans])
    say("coefficients",*case_rows[-1])
table("locality","model degree_f degree_g degree_h degree_shear determinant KG full_polynomial predicted",case_rows)
check("locality incl rational cancellation, shear degree 8 and phi-only control",
      all(r[5:7]==[1,1] and r[-1]==r[-2] for r in case_rows))
check("explicit rational shear is polynomially congruent by a different transform",
      sp.Matrix([[1,-1],[1,0]])*standard*sp.Matrix([[1,-1],[1,0]]).T==test_matrix(P+1,1))
# Use the singular variety to test rank-two obstructions.
# Taylor truncation a_n and exact sum-of-two-squares factorization for n=1,2,3
r2=x*x+y*y
s=sp.Symbol('s',real=True)
def poly1(q): return sp.Poly(q,s,domain=sp.QQ)
def factor_orbit(n):
    a=poly1(sum(sp.binomial(sp.Rational(1,2),j)*s**j for j in range(2*n)))
    R=sp.exquo(a*a-poly1(1+s),poly1(s**(2*n)))
    return a,R
for n in (1,2,3):
    a,R=factor_orbit(n)
    say("factor orbit",n,"a",a.as_expr(),"R",R.as_expr())
# Explicit exact representatives of winding 2 and 4. A real polynomial lifted
# from its traceless part and checked independent of the real-frequency tests.
for n in [1,2]:
    a,R=factor_orbit(n)
    F=sp.Rational(1,2) if n==1 else (s-2+4*sp.I)/16
    val=(x+sp.I*y)**(2*n)*sp.sympify(F).subs(s,r2)
    c,d=sp.expand(val).as_real_imag()
    aa=a.as_expr().subs(s,r2)
    detres=sp.expand(aa**2-c**2-d**2-1-r2)
    check("exact rank-two determinant n="+str(n),detres==0)
def wind(v):
    delta=np.angle(np.roll(v,-1)*v.conj())
    return float(np.sum(delta)/(2*np.pi)),float(np.max(np.abs(delta)))
theta=np.arange(4096)*2*np.pi/4096
circ=np.exp(1j*theta)
orbits=[]
trajectories={}
for n in range(-5,6):
    if n==0:
        a0=.5; ph=.5*np.ones_like(circ)
        residual=0.
    else:
        a,R=factor_orbit(abs(n))
        # Spectral factor F for R = F F* on the real s axis.
        co=np.array(R.all_coeffs(),float)
        roots=np.roots(co)
        F=np.sqrt(co[0])*np.atleast_1d(np.poly(roots[roots.imag>0]))
        if len(F)!=abs(n): raise ValueError("factor root split")
        residual=np.max(abs(np.convolve(F,F.conj())-co))/np.max(abs(co))
        a0=float(a.eval(-1))
        phase=(-1)**abs(n)*np.polyval(F,-1)*circ**(2*abs(n))
        ph=phase if n>0 else phase.conj()
    w0,step=wind(ph)
    # real, even, determinant-one transform on imaginary equator:
    # [[1+r*s,r],[s,1]], r=xy+z^2 and s=x^2-yz at (i cos,i sin,0).
    r=-np.cos(theta)*np.sin(theta)
    ss=-np.cos(theta)**2
    aa,bb,dd=a0+ph.real,ph.imag,a0-ph.real
    t11,t12,t21,t22=1+r*ss,r,ss,1.
    pp=t11**2*aa+2*t11*t12*bb+t12**2*dd
    qq=t21**2*aa+2*t21*t22*bb+t22**2*dd
    pq=t11*t21*aa+(t11*t22+t12*t21)*bb+t12*t22*dd
    wp,st=wind(pp-qq+2j*pq)
    def turns(q):
        angle=np.unwrap(np.angle(np.r_[q,q[0]]))
        return (angle-angle[0])/(2*np.pi)
    trajectories[n]=(turns(ph),turns(pp-qq+2j*pq))
    orbits.append([n,residual,np.max(abs(abs(ph)-a0)),w0,wp,max(step,st)])
    say("winding",*orbits[-1])
table("winding","class factor_rel_error circle_amplitude_error winding transformed max_step",orbits)
check("eleven winding classes and invariance under local shears",
      all(max(q[1],q[2],abs(q[3]-2*q[0]),abs(q[4]-2*q[0]))<1.e-8 and q[-1]<.2 for q in orbits))

# Hamilton equations vs explicit real scalar commutator matrix at general k.
def mm(*xs):
    a=xs[0]
    for b0 in xs[1:]: a=np.einsum('ij,jk->ik',a,b0,optimize=False)
    return a
def err(x): return float(np.max(abs(x)))
def rel(x,a): return err(x)/max(1.,err(a))
def randdir():
    x=rng.normal(size=3)
    return x/np.linalg.norm(x)
def dot(x,y):return float(np.sum(x*y))
J0=np.array([[0.,1.],[-1.,0.]])
unit=np.eye(2)
L=np.array([[1.,1/3,0],[0,1.,-.25],[0,0,2.]])
u=np.array([.2,-1/7,1/9])
G=mm(L.T,L)
say("G",G.tolist(),"u",u.tolist())
record("min_G_minus_uu",eigvalsh(G-np.outer(u,u))[0])
check("stable anisotropic dispersion",metrics["min_G_minus_uu"]>0)
data=[]
for name in ("KG","swap","rational","shear8","two_shears","rank2","rank1","rank0","critical"):
    trials=[]
    for _ in range(90):
        k=randdir()*rng.uniform(.02,2.)
        r=dot(k,k)
        a,b0,c=k
        P0=1+dot(k,mm(G,k[:,None]).ravel())
        drift=dot(u,k)
        if name in ("rank2","rank1","rank0","critical"):
            rank=3 if name=="critical" else int(name[-1])
            P0=1+dot(k[:rank],k[:rank])
            drift=k[0]*(1 if name=="critical" else (.14 if rank else 0))
        N=np.diag([1.,P0])
        if name=="rank2": N=np.eye(2)+np.outer(k[:2],k[:2])
        if name=="swap": N=N[::-1,::-1]
        if name=="rational": N=np.array([[P0+1,1],[1,1]])
        if name in ("two_shears","shear8"):
            R=np.array([[1.,0.],[(r/4)**4,1.]])
            if name=="two_shears":
                R=mm(np.array([[1.,(a*b0+c*c)/4],[0.,1.]]),np.array([[1.,0.],[(a*a-b0*c)/4,1.]]))
            N=mm(R,N,R.T)
        omega=np.sqrt(P0)
        V=N/(2*omega)
        t=rng.uniform(.05,1.5)
        B=-mm(J0,N,J0)+1j*drift*J0
        U=expm(t*mm(J0,B))
        F=-mm(U,J0)
        pred=np.exp(-1j*t*drift)*(N*np.sin(omega*t)/omega-J0*np.cos(omega*t))
        trials.append([abs(np.linalg.det(V)-.25),err(mm(U,J0,U.conj().T)-J0),
                       rel(mm(U,V,U.conj().T)-V,V),rel(F-pred,pred),
                       eigvalsh(B)[0],omega-abs(drift)])
    trials=np.array(trials)
    data.append([name,len(trials),*np.max(trials[:,:4],axis=0),*np.min(trials[:,4:],axis=0)])
    say("3D",*data[-1])
table("dynamics","model points purity CCR covariance commutator H_min E_min",data)
check("all random 3D modes, canonical flow and positivity",all(max(row[2:6])<1e-10 and min(row[6:])>0 for row in data))
dirs=[]
for n in [*np.eye(3),*[randdir() for _ in range(97)]]:
    a=np.linalg.norm(mm(L,n[:,None]))
    pred=dot(u,n)+a
    k=1e4*n
    measured=(dot(u,k)+np.hypot(1,1e4*a))/1e4
    dirs.append([*n,pred,measured,abs(pred-measured)])
table("directions","nx ny nz velocity asymptotic abs_diff",dirs)
record("velocity_asymptotic_err",max(r[-1] for r in dirs))
check("100 directional slopes",metrics["velocity_asymptotic_err"]<1e-8)
# sharp failure when drift exceeds the quadratic form in a single direction
boundary=[]
for speed in (.8,1.,1.001):
    for r in (1.,10.,100.,1.e4):
        lo=np.hypot(1,r)-speed*r
        boundary.append([speed,r,lo])
table("stability","velocity r E_backward",boundary)
check("supercritical drift can fail at large momentum",boundary[-1][-1]<0 and min(q[-1] for q in boundary[:8])>0)

# Fourier detector in three dimensions. y=L^{-T}(x-ut), p=Lk.
# g(r)=(1-r^2/R^2)_+^nu with exact 3D transform H and spherical average.
Rdet=.36
nu=18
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
def real_quartic(t,d):
    return -quad(lambda r:4*np.pi*r*r*avg(r,d)*np.real(
        np.exp(-1j*t+1j*r*r/(2*t))/(2*np.pi*1j*t)**1.5),max(0,d-Rdet),d+Rdet)
def yukawa(t,d):
    assert d>t+Rdet
    H2=quad(lambda r:4*np.pi*r*r*(1-(r/Rdet)**2)**nu*np.sinh(2*r)/(2*r),0,Rdet)
    return -12*H2*np.exp(-2*d)/(4*np.pi*d)*np.sinh(np.sqrt(3)*t)/np.sqrt(3)
def grid(limit,step):
    a,w=leggauss(32)
    p=(np.arange(0.,limit,step)[:,None]+(a[None,:]+1)*step/2).ravel()
    weights=np.tile(w,int(round(limit/step)))*step/2
    return p,weights
def responses(p,t):
    P=1+p*p
    D=np.sin(t*np.sqrt(P))/np.sqrt(P)
    return {"KG":D,"phi_only_qq":(P+3)/4*D,"phi_only_pp":4*P/(P+3)*D,
            "shear8_pp":(P+(p/30)**16)*D,"quartic_qp":-np.cos(t*(1+.5*p*p))}
runs={}
for nu in [18,32]:
    front=[]
    for cutoff,step in [(192,1.),(384,.5),(768,.25)]:
        p,weights_p=grid(cutoff,step)
        basew=weights_p*H(p)*p**2/(2*np.pi**2)
        for t in (.5,1.):
            for d in (.28,t,t+.45,t+.8):
                W=basew*np.sinc(p*d/np.pi)
                for name,kern in responses(p,t).items():
                    val=np.sum(W*kern)
                    if name=="KG": exact=real_kg(t,d)
                    elif name=="quartic_qp": exact=real_quartic(t,d)
                    elif d>t+Rdet: exact=yukawa(t,d) if name=="phi_only_pp" else 0.
                    else: exact=None
                    front.append([cutoff,t,d,name,val,exact,abs(val-exact) if exact is not None else None])
                    if cutoff==768 and d==t+.45: say("detector",nu,*front[-1])
    table("detector_"+str(nu),"cutoff t distance observable Fourier real_space abs_error",front)
    for lim in (192,384,768):
        for name in responses(p,1.):
            emax=max(z[-1] for z in front if z[0]==lim and z[3]==name and z[-1]!=None)
            say("convergence",nu,lim,name,emax)
    runs[nu]=front
smooth=[z for z in runs[32] if z[0]==768]
record("detector_max_error_smooth",max(z[-1] for z in smooth if z[-1]!=None))
record("detector_shear_rough_max",max(z[-1] for z in runs[18] if z[0]==768 and z[3]=="shear8_pp" and z[-1]!=None))
say("WARNING nu=18, cutoff 768: a spurious exterior response remains for degree-8 shear; inspect convergence table.")
check("smooth detector, 3D KG, shear, Yukawa and Schrodinger kernels",metrics["detector_max_error_smooth"]<1.e-10)
check("genuine exterior signals in two negative controls",
      all(abs(z[4])>1.e-6 for z in smooth if z[2]==z[1]+.45 and z[3] in ("phi_only_pp","quartic_qp")))
# Exact finite linear search for the standard representative. T*L0=L*T,
# M=T diag(1,P) T^t. The second column fixes the first. Rowwise degree
# bounds follow from a sum of real squares in each diagonal entry.
def monomials(n):
    return [x**i*y**j*z**k for i in range(n+1) for j in range(n+1-i)
            for k in range(n+1-i-j) if (i+j+k)%2==0]
def find_T(V,P):
    lim=[degree(V[i,i])//2 for i in (0,1)]
    vs=[monomials(t-1) for t in lim]
    sy=sp.symbols("s0:"+str(sum(map(len,vs))))
    if not sy: return 0,0,False
    second=sp.Matrix([sum(a*q for a,q in zip(sy,vs[0])),
                      sum(a*q for a,q in zip(sy[len(vs[0]):],vs[1]))])
    first=V*J*second
    rows=[]
    for i in (0,1):
        rows.extend(coef for powers,coef in sp.Poly(first[i],x,y,z).terms() if sum(powers)>lim[i])
    W=sp.linear_eq_to_matrix(rows,sy)[0] if rows else sp.zeros(0,len(sy))
    null=W.nullspace()
    if not null: return len(sy),0,False
    TT=first.row_join(second).subs(dict(zip(sy,null[0])))
    det=sp.expand(TT.det())
    verified=(degree(det)==0 and bool(det>0) and
              all(sp.expand(vv)==0 for vv in TT*sp.diag(1,P)*TT.T-det*V))
    return len(sy),len(null),verified
tr=[]
for tag,V,expected in cases:
    if not expected: continue
    tr.append([tag,*find_T(V,P),True])
for tag,V in [("rank2_std",sp.diag(1,1+r2)),("rank2_twisted",sp.Matrix([[1+x*x,x*y],[x*y,1+y*y]]))]:
    tr.append([tag,*find_T(V,1+r2),tag=="rank2_std"])
for row in tr: say("exact T",*row)
table("canonical","model candidates nullity equivalent expected",tr)
check("exact polynomial reconstruction or obstruction",all(q[3]==q[4] for q in tr))
# A fixed-volume box mode sum for three shears. A diagnostic only;
# in the infinite-volume space multiplication is never nonzero Hilbert-Schmidt.
uv=[]
for power in [0,1,4]:
    for cutoff in (8,16,32,64):
        vals=np.arange(-cutoff,cutoff+1,dtype=float)
        rr=vals[:,None]**2+vals[None,:]**2
        qsum=0.
        for a in vals:
            rr3=rr+a*a
            ids=rr3[rr3<=cutoff**2]
            qsum+=np.sum(ids**(2*power)/(4*(1+ids)))
        uv.append([2*power,cutoff,qsum,qsum/cutoff**(4*power+1),
                   (1+cutoff**2+cutoff**(4*power))/(1+cutoff**2)])
table("uv","degree cutoff beta_sum rescaled_sum h_over_P",uv)
for i in range(3): say("UV",*uv[4*i+3])
check("UV power law in a finite box, high cutoff",all(abs(uv[4*i+3][3]/uv[4*i+2][3]-1)<.1 for i in range(3)))

# Plot the loss of strict locality in one canonical component and the
# winding diagnostic for a family with fixed rank-two dispersion.
fig,ax=plt.subplots(1,2,figsize=(10.4,4.1),layout="constrained")
blue,orange,ink="#105D85","#AF481E","#1E3048"
dvals=np.linspace(.88,1.55,100)
p,w=grid(384.,.5)
wt=w*H(p)*p*p/(2*np.pi**2)
modes=responses(p,.5)
ys=np.array([[np.sum(wt*np.sinc(p*d/np.pi)*modes[name]) for name in ("phi_only_qq","phi_only_pp")] for d in dvals])
yexact=np.array([yukawa(.5,d) for d in dvals])
table("exterior_profile","distance phi_phi pi_pi exact_pi_pi",zip(dvals,*ys.T,yexact))
check("independent exterior profile",max(err(ys[:,0]),err(ys[:,1]-yexact))<1.e-11)
ax[0].plot(dvals,ys[:,0]*1e4,c=blue,lw=2,label=r"$\phi,\phi$")
ax[0].plot(dvals,yexact*1e4,c=orange,lw=2,label=r"$\pi,\pi$  exact")
ax[0].scatter(dvals[::9],ys[::9,1]*1e4,edgecolor=ink,facecolor="white",s=28,label="Fourier integral",zorder=3)
ax[0].set(xlabel="Detector center distance,  t = 0.5",ylabel=r"Exterior response  $\times 10^4$",ylim=(-1.55,.16))
ax[0].set_title("Testing both canonical fields",loc="left",weight="bold",color=ink,fontsize=12)
ax[0].legend(loc="lower right",frameon=False)
for n,col in [(2,"#399476"),(1,orange),(0,blue),(-1,"#7D54A3")]:
    angle=np.linspace(0,1,4097)
    ax[1].plot(angle,trajectories[n][0],c=col,ls=":",alpha=.8,lw=1.6)
    ax[1].plot(angle,trajectories[n][1],c=col,lw=2)
    ax[1].text(1.02,2*n,f"{n:+d}" if n else "0",color=col,va="center")
ax[1].plot([],[],color=ink,ls=":",label="Original")
ax[1].plot([],[],color=ink,label="After local shears")
ax[1].legend(frameon=False,loc="upper left",fontsize=9)
ax[1].set(xlabel=r"Imaginary equator  $\theta/(2\pi)$",ylabel="Phase change in turns",xlim=(0,1.13),ylim=(-2.4,4.4))
ax[1].set_title("Rank two: distinct canonical classes",loc="left",weight="bold",color=ink,fontsize=12)
for a in ax:
    a.spines[["top","right"]].set_visible(False)
    a.grid(True,color="#e3e7ee",lw=.65)
    a.set_axisbelow(True)
fig.savefig(out/"diagnostics.png",dpi=170,bbox_inches="tight")
plt.close(fig)
(out/"summary.json").write_text(json.dumps({"seed":seed,"checks":checks,"metrics":metrics},
    indent=2,allow_nan=False)+"\n")
say("Checks passed",sum(checks.values()),"/",len(checks),"elapsed_seconds",round(time.perf_counter()-start,4))
log.close()
if not all(checks.values()):raise SystemExit(1)
