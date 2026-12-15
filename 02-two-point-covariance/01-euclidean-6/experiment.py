"""Stage 6. Real Gaussian fields on R^4. Run with a NEW output directory.
All angles in this file are in degrees unless converted by deg2rad or pi/180.
No external data files or network access. CSV values are raw tests, not proofs.
"""
from pathlib import Path
import sys, os, csv, time, hashlib, json, platform, tempfile
from datetime import datetime, timezone
if len(sys.argv)!=2:
    raise SystemExit("python3 -W error::RuntimeWarning experiment.py NEW_DIRECTORY")
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=False)
for field in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[field]="1"
cache=tempfile.TemporaryDirectory()
os.environ.setdefault("MPLCONFIGDIR",cache.name)
import numpy as np
import scipy
from scipy.linalg import eigh,eigvalsh,expm
from scipy.integrate import quad,IntegrationWarning
import warnings
warnings.simplefilter('error',IntegrationWarning)
from scipy.special import gamma, jv, hyp0f1, roots_legendre
import sympy as sy
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
np.seterr(invalid="raise",divide="raise",over="raise")
mp.mp.dps=85
seed=6204614
rng=np.random.default_rng(seed)
start=time.perf_counter()
log=(out/"run.log").open("w",buffering=1)
checks={}
metrics={}
def say(*args):
    print(*args,file=log)
    print(*args,flush=True)
def record(name,x):
    metrics[name]=float(x)
    say(name,metrics[name])
def check(name,ok):
    if name in checks: raise ValueError(name)
    checks[name]=bool(ok)
    say("PASS" if ok else "FAIL",name)
def save(name,head,rows):
    with (out/(name+".csv")).open("w",newline="") as f:
        w=csv.writer(f)
        cols=head.split()
        w.writerow(cols)
        for row in rows:
            assert len(row)==len(cols),(name,len(row),len(cols))
            w.writerow(row)
def mm(a,*rest):
    for b in rest: a=np.einsum("ij,jk->ik",a,b)
    return a
def norm(x):return float(np.linalg.norm(x))
def rel(a,b):return norm(a-b)/max(1.,norm(b))
def unit(n):
    z=rng.normal(size=n)
    return z/norm(z)
def orth(n):
    return np.linalg.qr(rng.normal(size=(n,n)))[0]
def refl(n):
    return np.eye(len(n))-2*np.outer(n,n)/np.dot(n,n)
def sc(d):
    if d==90:return 1.,0.
    x=np.deg2rad(d)
    return np.sin(x),np.cos(x)
def norm_eig(a):
    assert rel(a,a.T.conj())<1.e-10
    return eigvalsh((a+a.T.conj())/2)[0]/max(1.e-30,norm(a))
def fourier(func,u,atol=2.e-13):
    """Direct complex transform int e^(-i*q*u) f(q) dq/(2*pi) for real f."""
    # Separate the low frequencies from the oscillatory tail to avoid a roundoff
    # warning in the first QAWFE cycle for exactly even low-mass controls.
    a=quad(lambda q:(func(q)+func(-q))*np.cos(u*q),0,4,epsabs=atol,epsrel=atol)[0]
    a+=quad(lambda q:func(q)+func(-q),4,np.inf,weight="cos",wvar=u,epsabs=atol,limit=200,limlst=200)[0]
    b=quad(lambda q:(func(-q)-func(q))*np.sin(u*q),0,4,epsabs=atol,epsrel=atol)[0]
    b+=quad(lambda q:func(-q)-func(q),4,np.inf,weight="sin",wvar=u,epsabs=atol,limit=200,limlst=200)[0]
    return (a+1j*b)/(2*np.pi)
say("UTC",datetime.now(timezone.utc).isoformat())
say("command",sys.executable,*getattr(sys,"orig_argv",sys.argv)[1:])
say("script_sha256",hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
say("platform",platform.platform(),"Python",platform.python_version())
say("versions",*[a.__name__+"="+a.__version__ for a in (np,scipy,sy,mp,matplotlib)])
say("seed",seed,"mp.dps",mp.mp.dps,"float64 and complex128, requested 1 BLAS thread")

# 6A. Principal speed basis, q normal momentum, h first tangential momentum.
say("--- A | mixing, projection, reflection form ---")
eps,a,bp,bm,v1,v2=sy.symbols("eps a bp bm v1 v2",real=True)
def cv(b):
    return (b*v1**2+2*eps*v1*v2+a*v2**2)/(a*b-eps**2)
dd=sy.factor(cv(bp)-cv(bm))
say("exact projected difference",dd)
check("A1 projected inverse identity",sy.cancel(dd+(bp-bm)*(eps*v1+a*v2)**2/
                                             ((a*bp-eps**2)*(a*bm-eps**2)))==0)
O=sy.Matrix([[1,1],[-1,1]])/sy.sqrt(2)
check("A2 exact change from 5B",O.T*sy.diag(1,4)*O==sy.Matrix([[5,-3],[-3,5]])/2
      and O.T*sy.Matrix([[2,1],[1,2]])*O==sy.diag(1,3))
def ab(q,h,d,perp=0.):
    sn,cs=sc(d)
    a=q*q+h*h+perp+2.5
    return a,a+2*((sn*q+cs*h)**2+perp)
def c11(q,h,d,e,perp=0.):
    a,b=ab(q,h,d,perp)
    return b/(a*b-e*e)
def polesA(h,d,e,perp=0.):
    sn,cs=sc(d)
    a=np.poly1d([1.,0.,2.5+h*h+perp])
    b=a+np.poly1d([2*sn*sn,4*sn*cs*h,2*cs*cs*h*h+2*perp])
    den=a*b-e*e
    roots=np.roots(den)
    p=roots[roots.imag<0]
    assert len(p)==2
    return p,-1j*b(p)/den.deriv()(p)
def kA(p,wt,u):
    return np.einsum("...i,i->...",np.exp(-1j*np.asarray(u)[...,None]*p),wt)
def gramA(h,d,e,ts,perp=0.):
    return kA(*polesA(h,d,e,perp),np.add.outer(ts,ts))
def kM(A,B,u):
    val,U=eigh(B,A)
    om=np.sqrt(val)
    return mm(U*(np.exp(-u*om)/(2*om)),U.conj().T)
def time_blocks(A,B,ts):
    return np.block([[kM(A,B,t+s) for t in ts] for s in ts])
def paramsA(h,d,e,perp):
    sn,cs=sc(d)
    A=np.diag([1,1+2*sn**2])
    a,b=ab(0,h,d,perp)
    return A,np.array([[a,-e],[-e,b]]),np.diag([0,4*sn*cs*h])
tests=[]
for d in [0.,3.,20.,45.,73.,89.,90.]:
    for e in [0.,.05,.75,1.5,2.4]:
        for h,perp in [(0.,.41),(.8,.34),(-1.3,.12)]:
            A,B,J=paramsA(h,d,e,perp)
            ts=np.array([.07,.23,.59,1.1,1.77])
            K=gramA(h,d,e,ts,perp)
            qr=fourier(lambda q:c11(q,h,d,e,perp),.46)
            diff=abs(qr-K[1,1])
            ref=abs(c11(1.,h,d,e,perp)-c11(-1.,h,d,e,perp))
            active=(0<d<90 and e!=0 and h!=0)
            ev=norm_eig(K.real)
            err=0.
            if norm(J)==0:
                err=rel(K,time_blocks(A,B,ts)[::2,::2])
            if e==0:err=max(err,rel(K,np.exp(-np.add.outer(ts,ts)*np.sqrt(B[0,0]))/(2*np.sqrt(B[0,0]))))
            tests.append([d,e,h,perp,int(active),ref,abs(qr.imag),norm(K-K.T.conj()),ev,diff,err])
save("A_angles","deg epsilon h perpendicular_squared tilted_mixed refl_defect abs_imag_direct antihermitian_norm min_real_relative direct_residual even_residual",tests)
record("A_fourier_residue_max",max(x[-2] for x in tests))
record("A_even_kernel_max",max(x[-1] for x in tests))
check("A3 all 105 direct Fourier vs pole tests",metrics["A_fourier_residue_max"]<3e-12 and metrics["A_even_kernel_max"]<1e-11)
check("A4 tilted mixed h!=0, imaginary witnesses vs controls",
      all((r[5]>1e-10 and r[6]>1e-11 and r[7]>1e-11) if r[4] else
          (r[5]<1e-14 and r[6]<1e-14 and r[7]<2e-12 and r[8]>-1e-12) for r in tests))
say("A minima of real parts for active tests",min(r[8] for r in tests if r[4]),max(r[8] for r in tests if r[4]))
# A real, finite sum of positive-time pulses. Sign verified in a different integral
# and in two disjoint boxes of nonzero 3-dimensional tangential momentum volume.
tw=np.array([.07,.23,.59,1.1,1.77])
Kw=gramA(.8,45.,1.5,tw,.34)
ew,vec=eigh(Kw.real)
z=vec[:,0]
if z[0]<0:z=-z
def qf_direct(z,ts,fun):
    return sum(z[j]*z[i]*fourier(fun,t+s) for j,t in enumerate(ts) for i,s in enumerate(ts))
exact=float(np.dot(z,mm(Kw.real,z[:,None]).ravel()))
ind=qf_direct(z,tw,lambda q:c11(q,.8,45.,1.5,.34))
say("A real pulse times",*tw,"coefficients",*z)
say("A quadratic residue",exact,"direct +k",ind,"real paired",ind.real)
record("A_negative_pulse",exact)
check("A5 finite real paired witness",exact< -1e-10 and abs(exact-ind.real)<2.e-12)
boxes=[]
for num in (4,7,10):
    x,w=roots_legendre(num)
    total=0j
    low,high=1.,-1.
    for i,xi in enumerate(x):
        for j,xj in enumerate(x):
            for l,xl in enumerate(x):
                h=.8+.025*xi
                pp=(.5+.025*xj)**2+(.3+.025*xl)**2
                # f(s) at +k and -k are equal for a real even test
                p,wt=polesA(h,45.,1.5,pp)
                val=np.dot(wt,np.einsum("i,ij->j",z,np.exp(-1j*np.outer(tw,p)))**2)
                total+=val*w[i]*w[j]*w[l]/8
                low,high=min(val.real,low),max(val.real,high)
    boxes.append([num,total.real,total.imag,low,high])
save("A_witness","time weight",list(zip(tw,z)))
save("A_packet","order paired_average single_box_imag min_sample max_sample",boxes)
say("A 3D symmetric momentum box averages",*[row[1] for row in boxes])
check("A6 3D packet convergence",max(row[-1] for row in boxes)<0 and abs(boxes[-1][1]-boxes[-2][1])<1e-13)
# Exact defect at finite q and a stable integral for extremely weak mixing.
def stable_im(h,d,e,u):
    sn,cs=sc(d)
    def integrand(q):
        a,bp=ab(q,h,d)
        _,bm=ab(-q,h,d)
        return 8*sn*cs*q*h/((a*bp-e*e)*(a*bm-e*e))
    return quad(integrand,0,np.inf,weight="sin",wvar=u,epsabs=1.e-14,limlst=200)[0]/(2*np.pi)
scaling=[]
for power in (0,1,2,3,4,6,8,10,12,16,24,32):
    em=mp.mpf(10)**(-power)
    # q=h=1, theta=45, k_perp=0.  a=4.5, bp=8.5, bm=4.5.
    am=mp.mpf("4.5")
    def fm(b):return b/(am*b-em**2)
    direct=fm(am)-fm(am+4)
    stable=4*em**2/((am*am-em**2)*(am*(am+4)-em**2))
    fl=c11(-1.,1.,45.,float(em))-c11(1.,1.,45.,float(em))
    scaling.append([float(em),mp.nstr(direct,20),float(stable/em**2),fl,float(abs(direct/stable-1)),
                    stable_im(1.,45.,float(em),.46)])
save("A_weak","epsilon direct_mp defect_scaled naive_float mp_relerr imag_kernel_scaled",scaling)
check("A7 epsilon^2 signal to 1e-32",max(v[-2] for v in scaling)<1.e-16 and scaling[-1][3]==0.
      and min(v[-1] for v in scaling)>0)
say("A scaled limit, last row",*scaling[-1])

# 6A extra. Finite-speed check on the originally slow field in real time.
# Reuse the 5B radial pulse. Subtract the uncoupled answer analytically before
# integrating, to avoid erasing O(epsilon^2). The e=0 row means the derivative.
R=.30
nu=12
def pulse_hat(p):
    q=R*p
    a=nu+1.5
    y=np.empty_like(p)
    low=q<1.
    y[low]=gamma(nu+1)/gamma(a+1)*hyp0f1(a+1,-q[low]**2/4)
    y[~low]=gamma(nu+1)*(2/q[~low])**a*jv(a,q[~low])
    return np.pi**1.5*R**3*y
radii=np.array([1.4,1.5,1.65,1.7,1.75,1.9,2.1,2.2])
es=np.array([0.,1.e-12,1.e-3,.2,1.,1.5])
def fourier_pulse(cutoff,step):
    nodes,w=roots_legendre(32)
    p=(np.arange(0.,cutoff,step)[:,None]+(nodes[None,:]+1)*step/2).ravel()
    wt=np.tile(w,int(round(cutoff/step)))*step/2
    weights=wt*p**2*pulse_hat(p)/(2*np.pi**2)
    s=p**2
    a=s+2.5
    u=np.sqrt(a)
    rows=[]
    for e in es:
        gap=np.hypot(s,e)
        v=np.sqrt(a-e**2/(gap+s))
        b=np.sqrt(2.5+2*s+gap)
        # [sin(v)/v - sin(u)/u]/[v^2-u^2] via one sinc
        ratio=(np.cos((v+u)/2)*np.sinc((v-u)/(2*np.pi))-np.sin(u)/u)/(v*(v+u))
        resp=-ratio/(gap+s)+(np.sin(b)/b-np.sin(v)/v)/(2*gap*(gap+s))
        # The divided difference loses digits when the two frequencies coalesce.
        # Apply the matrix Taylor series sin(sqrt(P))/sqrt(P) to (1,0,0)
        # in the scaled (x,z,y) variables at small momentum.
        ix=s<.6
        aa=a[ix]
        bb=aa+2*s[ix]
        f=np.ones_like(aa)
        z=np.zeros_like(aa)
        y=z.copy()
        exact=y.copy()
        for j in range(1,22):
            c=-1/((2*j)*(2*j+1))
            f,z,y=c*aa*f,c*(bb*z-f-e**2*y),c*(aa*y-z)
            exact+=y
        resp[ix]=exact
        rows.append([np.sum(weights*resp*np.sinc(p*d/np.pi)) for d in radii])
    return np.asarray(rows)
def radial3d(e,h):
    # w=r*(x,z,y) with q1=x+e^2 y, q2=e z. Exactly odd radial data, no radial division at 0.
    N=round(4/h)
    dt=h/2
    r=np.arange(-N,N+1)*h
    vel=np.zeros((3,len(r)))
    vel[0]=r*np.maximum(0.,1-(r/R)**2)**nu
    speed=np.array([1.,3.,1.])[:,None]
    mass=np.array([[2.5,0,0],[-1.,2.5,-e**2],[0,-1.,2.5]])
    def op(u):
        a=np.zeros_like(u)
        a[:,2:-2]=(-u[:,:-4]+16*u[:,1:-3]-30*u[:,2:-2]+16*u[:,3:-1]-u[:,4:])/48
        return speed*a-dt**2*mm(mass,u)
    u0=np.zeros_like(vel)
    u1=dt*(vel+op(vel)/6)
    for t in range(1,round(1/dt)):
        u2=op(u1)
        u0,u1=u1,2*u1-u0+u2+op(u2)/12
    return u1[2,N+np.rint(radii/h).astype(int)]/radii
ref=fourier_pulse(768,.25)
errq=[np.max(abs(fourier_pulse(cut,step)-ref)) for cut,step in [(192,1.),(384,.5)]]
say("A real time Fourier refinement",*errq)
pulselist=[]
fd_err=[]
for dx in (.01,.005,.0025):
    fd=np.asarray([radial3d(e,dx) for e in es])
    fd_err.append(np.max(abs(fd-ref)))
    for j,e in enumerate(es):
        for l,d in enumerate(radii):
            pulselist.append([dx,e,d,ref[j,l],fd[j,l],e**2*ref[j,l],abs(fd[j,l]-ref[j,l])])
save("A_causal","dx epsilon radius scaled_fourier scaled_radial actual_exterior_response abs_scaled_error",pulselist)
say("A radial PDE errors in scaled units",*fd_err)
record("A_e2_limit_at_r1.7",ref[0,3])
record("A_full_response_r1.7",ref[-1,3]*1.5**2)
record("A_exterior_noise",np.max(abs(ref[:,-2:])))
check("A8 independent 3D scaled propagation",max(errq)<1.e-12 and fd_err[-1]<1.e-9
      and min(np.array(fd_err[:-1])/fd_err[1:])>6 and np.min(abs(ref[:,0]))>1.e-7
      and np.min(abs(ref[:,3]))>1.e5*max(fd_err[-1],max(errq))
      and np.max(abs(ref[:,-2:]))<1.e-15 and abs(ref[1,3]-ref[0,3])<1.e-15)
# A general projection, speed shifts of either sign. A balanced derivative can vanish.
M4=sy.Matrix([[4,1,0,0],[1,4,1,0],[0,1,4,0],[0,0,0,2]])
B4=sy.diag(0,0,2,0)
kry=sy.Matrix.vstack(*[B4*M4**j for j in range(4)])
I4=sy.eye(4)
v=sy.Matrix([1,0,0,0])
hid=sy.Matrix([0,0,0,1])
def resolvent(M,B,s,t,v):
    return (v.T*(M+s*sy.eye(M.rows)+t*B).inv()*v)[0]
rshift=lambda w:resolvent(M4,B4,2,1,w)-resolvent(M4,B4,2,0,w)
say("A chain ranks",*[sy.Matrix.vstack(*[B4*M4**i for i in range(j+1)]).rank() for j in range(4)],
    "delta v, hidden",rshift(v),rshift(hid))
check("A9 length-two mixing path and dark direction",B4*M4*v==sy.zeros(4,1) and
      kry.nullspace()==[hid] and rshift(v)!=0 and rshift(hid)==0)
xx=sy.Symbol("x")
balanced=resolvent(sy.eye(2),sy.diag(-sy.Rational(1,2),sy.Rational(1,2)),2,xx,sy.ones(2,1))
say("A balanced indefinite shift, derivatives",sy.diff(balanced,xx).subs(xx,0),sy.diff(balanced,xx,2).subs(xx,0))
check("A10 first derivative insufficient",sy.diff(balanced,xx).subs(xx,0)==0 and sy.diff(balanced,xx,2).subs(xx,0)>0)

# 6B. m=ell=1. Constant tangential momentum zero is already decisive.
# Formula also applies to any tangential momentum on the pure spatial axis
# after changing the coefficients, but the computations here only need k=0.
say("--- B | fourth spatial derivatives ---")
def gr(alpha,u):
    u=mp.mpf(u)
    if alpha==0:return mp.exp(-u)/2
    if 2*alpha==1:
        a=mp.sqrt(2)
        return (1+a*u)*mp.exp(-a*u)/(4*alpha**2*a**3)
    S=mp.sqrt(1+2*alpha)+mp.sqrt(1-2*alpha)
    a=2/S
    b=S/(2*alpha)
    return mp.re((mp.exp(-a*u)/a-mp.exp(-b*u)/b)/(2*alpha**2*(b*b-a*a)))
def logdet(alpha,t1,t2):
    # magnitude in base 10, uses no subtraction of entries
    dt=t2-t1
    s=mp.sqrt(1+2*alpha)/alpha
    x=mp.sqrt(abs(1-2*alpha))*dt/(2*alpha)
    if x==0:
        l=mp.mpf(0)
    elif 2*alpha<1:
        l=x+mp.log(-mp.expm1(-2*x))-mp.log(2*x)
    else:
        l=mp.log(abs(mp.sin(x)/x))
    return (2*mp.log(dt)-mp.log(4*alpha*(1+2*alpha))-s*(t1+t2)+2*l)/mp.log(10)
def stable_diff(alpha):
    # (g(.2 alpha) - 2g(.3 alpha) + g(.4 alpha))/alpha
    # integrate in x=alpha*q, cancel the double zero at the origin before quadrature
    def lo(x):
        return -4*np.cos(.3*x)*np.sin(.05*x)**2/(x**4+x*x+alpha*alpha)
    # cover the thin low-x boundary layer without starving the rest of the domain
    pts=[0.]+[v*alpha for v in (1,10,100,1000,10000) if 2.e-14<v*alpha<.5]+[1.]
    low=sum(quad(lo,x,y,epsabs=1.e-14,epsrel=1.e-12,limit=150)[0] for x,y in zip(pts,pts[1:]))
    hi=sum(fac*quad(lambda x:1/(x**4+x*x+alpha*alpha),1.,np.inf,
           weight="cos",wvar=c,epsabs=3.e-14,limlst=200)[0] for c,fac in ((.2,1),(.3,-2),(.4,1)))
    return (low+hi)/np.pi
angles=["1e-16","1e-12","1e-9","1e-7","1e-5","1e-4","0.001","0.01","0.1",
        "0.5","1","2","5","10","15","25","30","40","44.999","45","45.001","50","60","75","89.9","90"]
bdata=[]
for ang in angles:
    d=mp.mpf(ang)
    al=mp.mpf(".5") if d==45 else mp.sin(mp.pi*d/180)**2
    t1,t2=al,2*al
    det=gr(al,2*t1)*gr(al,2*t2)-gr(al,t1+t2)**2
    ld=logdet(al,t1,t2)
    relerr=abs(det/mp.power(10,ld)+1)
    lf=logdet(al,mp.mpf(".3"),mp.mpf(".6"))
    g=lambda t:float(gr(al,mp.mpf(t)))
    naive=g(".6")*g("1.2")-g(".9")**2
    dif=(gr(al,al/5)-2*gr(al,3*al/10)+gr(al,2*al/5))/al
    numerical=stable_diff(float(al))
    kind="real" if d<45 else ("double" if d==45 else "complex")
    bdata.append([ang,float(al),kind,float(det),float(ld),float(det/al),float(relerr),float(lf),
                  naive,float(dif),numerical,abs(numerical-float(dif))])
save("B_angles","deg alpha poles adaptive_det log10_abs_det det_over_alpha mp_relerr fixed_log10_abs_det fixed_naive_float diff_over_alpha direct_scaled_diff abs_diff_error",bdata)
for row in bdata:
    if row[0] in ("1e-16","0.1","1","10","45","90"):say("B representative",*row)
record("B_max_det_relerr",max(row[6] for row in bdata))
record("B_max_scaled_quad_error",max(row[-1] for row in bdata))
check("B1 determinant all three pole cases",all(row[3]<0 for row in bdata) and metrics["B_max_det_relerr"]<1e-42)
check("B2 scaled direct integral is negative",max(row[-2] for row in bdata)<0 and metrics["B_max_scaled_quad_error"]<1e-10)
lim=-mp.exp(-3)*(mp.sinh(mp.mpf(".5"))/mp.mpf(".5"))**2/4
record("B_det_alpha_limit",lim)
check("B3 exact zero angle and shrinking-time limit",abs(bdata[0][5]-float(lim))<1e-15 and
      abs(gr(0,2)*gr(0,4)-gr(0,3)**2)<mp.mpf("1e-80"))
bcheck=[]
for ang in (0,10,32,45,55,90):
    al=.5 if ang==45 else sc(ang)[0]**2
    for u in (.2,.6,1.1,2.3):
        gt=fourier(lambda q:1/(1+q*q+al**2*q**4),u)
        bcheck.append([ang,u,gt.real,float(gr(mp.mpf(al),u)),abs(gt-float(gr(mp.mpf(al),u)))])
save("B_integral","deg u direct closed_form abs_error",bcheck)
record("B_kernel_max_direct_error",max(row[-1] for row in bcheck))
check("B4 unscaled independent integral",metrics["B_kernel_max_direct_error"]<1.e-12)
# Normal finite-time Fourier support obstruction along k=exp(i*pi/4)*r e1.
def log_sin_abs(z):
    b=abs(mp.im(z))
    return b-mp.log(2)+mp.log(abs(1-mp.exp(-2*b+2j*mp.re(z))))
growth=[]
for r in [4,8,16,32,64,128,256,512,1024,2048]:
    w=mp.sqrt(1+1j*r*r-r**4)
    w0=mp.sqrt(1+1j*r*r)
    l=log_sin_abs(w)-mp.log(abs(w))
    l0=log_sin_abs(w0)-mp.log(abs(w0))
    growth.append([r,float(l),float(l/(r*r)),float(l0/r)])
save("B_growth","radius log_abs_F log_F_over_r_squared KG_log_F_over_r",growth)
check("B5 complex ray quadratic vs linear",abs(growth[-1][2]-1)<1e-5 and abs(growth[-1][-1]-2**(-.5))<.005)

# 6C. Pencil criterion, graph of tested normals, and radial spectral measures.
say("--- C | general finite N, reflection graph, spectral representation ---")
def coeff_rank(vectors):
    x=sy.symbols("x0:10")
    Y=sy.zeros(4)
    for ind,(i,j) in enumerate((i,j) for i in range(4) for j in range(i,4)):
        Y[i,j]=Y[j,i]=x[ind]
    block=sy.zeros(0,10)
    for vec in vectors:
        v=sy.Matrix(vec)
        block=block.col_join(((v.dot(v)*sy.eye(4)-v*v.T)*Y*v).jacobian(x))
    return sy.Matrix(vectors).rank(),10-block.rank()
axes=np.eye(4,dtype=int).tolist()
chain=[axes[0],[1,-1,0,0],[0,1,-1,0],[0,0,1,-1]]
graphs={"four_axes":axes,"time_and_space":axes+chain[2:],"chain_of_three":chain[:3],"four_connected":chain,
        "four_in_two_pairs":[*chain[:2],axes[2],chain[3]],"axes_and_diagonal":axes+[[1]*4]}
ranks=[[key,*coeff_rank(vs)] for key,vs in graphs.items()]
save("C_normals","set rank free_symmetric_coeffs",ranks)
say("C exact direction tests",ranks)
check("C1 connected spanning vs disconnected or nonspanning", [tuple(row[1:]) for row in ranks]==[(4,4),(4,2),(3,2),(4,1),(4,2),(4,1)])
# Degree 4 boundary case in the hyperplane sum p_i=0 of R^5.
# Adjacent permutations are reflections in four connected, spanning roots.
from itertools import combinations
def elementary4(p):
    return sum(sy.prod(items) for items in combinations(p,4))
t=sy.Symbol("t")
p=list(sy.symbols("p0:5"))
p[-1]=-sum(p[:-1])
ordrows=[]
for j in range(4):
    k=p.copy()
    k[j]+=t
    k[j+1]-=t
    ordrows.append(sy.Poly(sy.expand(elementary4(k)),t).degree())
e4vals=[elementary4(v) for v in ([4,-1,-1,-1,-1],[1,1,-1,-1,0])]
say("C formal quartic passes directional degree",ordrows,"opposite signs",*e4vals)
check("C2 positivity needed in polynomial leading-term argument",ordrows==[2]*4 and min(e4vals)<0<max(e4vals))
# Test a one-direction positive pencil with a non-vanishing imaginary skew
# spatial term. Generalized eigenspectral OS kernels vs ordinary state-space expm.
pencils=[]
for n in [1,2,3,5,8]:
    I=np.eye(n)
    for j in range(48):
        k=rng.normal(size=3)
        ts=[.12,.42,1.07]
        u=ts[0]+ts[-1]
        U=rng.normal(size=(n,n))/np.sqrt(n)
        A=I+mm(U.T,U)
        T0=rng.normal(size=(n,n))/np.sqrt(n)
        T1=sum(z*rng.normal(size=(n,n)) for z in k)/np.sqrt(n)
        T=T0+1j*T1
        B=(1+.6*np.dot(k,k))*I+mm(T.conj().T,T)
        K=time_blocks(A,B,ts)
        # exp(-u sqrt(A^{-1}B)) (sqrt(A^{-1}B))^{-1} A^{-1}/2
        # via non-Hermitian similarity at real k and ordinary direct inversions.
        val,W=np.linalg.eig(np.linalg.solve(A,B))
        Om=mm(W*np.sqrt(val),np.linalg.inv(W))
        independently=mm(expm(-u*Om),np.linalg.inv(Om),np.linalg.inv(A))/2
        ev,V=eigh(B,A)
        q=1.2
        spectral=mm(V/(q*q+ev),V.conj().T)
        direct=np.linalg.inv(q*q*A+B)
        pencils.append([n,j,*k,norm_eig(K),rel(kM(A,B,u),independently),rel(spectral,direct),
                        norm(mm(A,B)-mm(B,A)),norm(B.imag)])
save("C_pencils","N trial k1 k2 k3 rel_min_gram expm_residual inverse_residual comm_norm imaginary_norm",pencils)
record("C_gram_min_roundoff",min(r[5] for r in pencils))
record("C_pencil_max_residual",max(max(r[6:8]) for r in pencils))
check("C3 240 positive anisotropic pencils",metrics["C_gram_min_roundoff"]>-5e-13
      and metrics["C_pencil_max_residual"]<1e-11 and max(r[8] for r in pencils)>1)
# Nonorthogonal, noncommuting weights, and a radial reflection invariant ghost.
radial=[]
L1=np.array([[1.,1.],[1.,1.]])
L2=np.array([[1.,0.],[0.,0.]])
ts=np.array([.1,.35,.9,1.5])
for j in range(60):
    n=unit(4)
    p=rng.normal(size=4)
    k=p-n*np.dot(n,p)
    s=np.dot(k,k)
    def Cov(p):
        r=np.dot(p,p)
        return L1/(r+1)+L2/(r+4)
    def blocks(m):
        w=np.sqrt(m*m+s)
        return np.exp(-np.add.outer(ts,ts)*w)/(2*w)
    G,H=blocks(1.),blocks(2.)
    rp=np.kron(G,L1)+np.kron(H,L2)
    ghost=(G-H)/3
    radial.append([*n,s,rel(Cov(p),Cov(np.dot(refl(n),p))),norm_eig(rp),norm_eig(ghost)])
save("C_radial","n0 n1 n2 n3 k_squared symmetry_error positive_gram_min_relative ghost_gram_min_relative",radial)
record("C_largest_negative_ghost_eigen_relative",max(r[-1] for r in radial))
check("C4 O(4) invariant controls, opposite signs",max(x[5] for x in radial)<1e-13
      and min(x[-2] for x in radial)>-1e-13 and max(x[-1] for x in radial)<-1.e-12)
# A continuum: F(s)=(1+s)^(-3/4), spectral variable mu=1+w^4.
from scipy.special import kv
beta=.75
continuum=[]
def frac_transform(u,c,beta):
    return (u/(2*c))**(beta-.5)*kv(beta-.5,u*c)/(np.sqrt(np.pi)*gamma(beta))
for k in (0.,.25,1.,2.,4.):
    c=np.hypot(1.,k)
    for u in (.075,.24,1.,2.):
        direct=fourier(lambda q:(c*c+q*q)**(-beta),u)
        def integrand(w):
            om=np.sqrt(c*c+w**4)
            return (2*np.sin(np.pi*beta)/np.pi)*np.exp(-u*om)/om
        spec=quad(integrand,0,np.inf,epsabs=1e-13,epsrel=1e-13)[0]
        pred=frac_transform(u,c,beta)
        continuum.append([k,u,direct.real,spec,pred,abs(direct-spec),abs(pred-spec)])
save("C_continuum","k u direct stieltjes bessel direct_error bessel_error",continuum)
record("C_continuum_max_error",max(max(x[-2:]) for x in continuum))
check("C5 continuous mass spectrum independent transforms",metrics["C_continuum_max_error"]<1.e-12)
# Four orthogonal normals, same T as 6A, but nonlocal causal propagation.
q,x,y,z=sy.symbols("q x y z",real=True)
P=(1+q**2)*(1+x**2+y**2+z**2)
degrees=[sy.Poly(P,u).degree() for u in (q,x,y,z)]
tilt=sy.expand(P.subs({q:t,x:t,y:0,z:0}))
say("C product inverse degrees on axes",degrees,"tilted",tilt)
check("C6 product control",degrees==[2]*4 and sy.degree(tilt,t)==4)
def yukawa(r):
    # radial transform of sin(1)/(1+|k|^2) at positive distance
    a=quad(lambda p:p/(1+p*p),0.,np.inf,weight="sin",wvar=r,epsabs=1.e-12,limlst=300)[0]
    return np.sin(1)*a/(2*np.pi**2*r)
yt=[]
for d in (.5,1.,2.,5.,10.,15.):
    y0=np.exp(-d)*np.sin(1)/(4*np.pi*d)
    yt.append([d,yukawa(d),y0,abs(yukawa(d)-y0)])
save("C_tail","radius inverse3d exact abs_error",yt)
record("C_tail_at_r5",yt[3][1])
check("C7 reflection-positive product has exterior tail",max(x[-1] for x in yt)<1e-13 and min(x[1] for x in yt)>0)

# 6D. One linear momentum chart for all fields, and internal involutions.
say("--- D | common coordinates and internal reflections ---")
def pairrank(matrix_list):
    # upper triangular components span the same coefficient space as vectorization
    return int(np.linalg.matrix_rank(np.array([x[np.triu_indices(4)] for x in matrix_list]),tol=1.e-9))
def gref(n,g):
    return np.eye(4)-2*np.outer(n,np.dot(g,n))/np.dot(n,np.dot(g,n))
g=np.array([[2.,.6,0,0],[.6,1.7,.35,0],[0,.35,1.2,.2],[0,0,.2,1.]])
U0=np.diag([1.,3.])
M0=np.array([[2.5,-1.5],[-1.5,2.5]])
def generalized(p):
    return np.linalg.inv(M0+U0*np.dot(p,np.dot(g,p)))
def delta(P,R):
    return rel(mm(R.T,P,R),P)
D0=np.eye(4)
D1=np.diag([1.,3.,3.,3.])
S0=np.linalg.inv(np.linalg.cholesky(g).T)
H0=(D0+D1)/2
coord=[]
for j in range(200):
    n=unit(4)
    p=rng.normal(size=4)
    r=gref(n,g)
    np0=np.linalg.solve(S0,n)
    rchart=mm(S0,refl(np0),np.linalg.inv(S0))
    actual=rel(generalized(np.dot(r,p)),generalized(p))
    raw=rel(generalized(np.dot(refl(n),p)),generalized(p))
    T=mm(orth(4),np.diag(np.exp(rng.uniform(-1.2,1.2,size=4))),orth(4))
    cong=lambda m:mm(T.T,m,T)
    Q=gref(n,H0)
    nsp=n.copy()
    nsp[0]=0.
    ok=delta(D1,gref(nsp,H0))
    bad=max(delta(D0,Q),delta(D1,Q))
    coord.append([j,*n,rel(r,rchart),delta(g,r),actual,raw,pairrank([cong(g),cong(3*g)]),
                  pairrank([cong(D0),cong(D1)]),ok,bad])
save("D_charts","trial n0 n1 n2 n3 transformed_reflection metric_residual congruent_C ordinary_C rank_common rank_mixed spatial_symmetry mixed_tilt_defect",coord)
record("D_chart_max_error",max(max(row[5:8]+[row[-2]]) for row in coord))
record("D_ordinary_max_defect",max(row[8] for row in coord))
check("D1 single chart vs separate speeds",metrics["D_chart_max_error"]<1.e-12 and
    min(row[12] for row in coord)>1.e-9 and metrics["D_ordinary_max_defect"]>1.e-3 and
    all(tuple(row[9:11])==(1,2) for row in coord))
# Internal exchange restores invariance, but not positivity.
ex=np.array([[0.,1.],[1.,0.]])
swap=refl(np.array([1.,-1.,0.,0.]))
Aex=np.diag([1.,4.,1.,1.])
Bex=np.diag([4.,1.,1.,1.])
def Cex(p):
    return np.diag([1/(1+np.dot(p,np.dot(M,p))) for M in (Aex,Bex)])
swaps=[]
for _ in range(50):
    p=rng.normal(size=4)
    swaps.append(rel(mm(ex,Cex(np.dot(swap,p)),ex.T),Cex(p)))
def negexchange(s):
    return -np.exp(-2*s/np.sqrt(2.5))/(2*np.sqrt(2.5))
record("D_exchange_invariance_max",max(swaps))
record("D_exchange_at_t0.2",negexchange(.2))
ex_sym=sy.Matrix(swap.astype(int))
exact_swap=ex_sym.T*sy.diag(1,4,1,1)*ex_sym==sy.diag(4,1,1,1)
say("D exact exchange congruence",exact_swap)
check("D2 exchange is a symmetry but fails OS",exact_swap and max(swaps)<1.e-14 and
      abs(negexchange(.2)+fourier(lambda q:1/(1+2.5*q*q),.4))<1.e-12)
# For nonorthogonal involutions test the dual negative eigendirection, even if
# the twisted equal-time matrix is not symmetric.
internal=[]
for n in [2,3,5,8]:
    for j in range(40):
        Y=mm(orth(n),np.diag(np.exp(rng.uniform(-.7,.7,size=n))),orth(n))
        z=np.ones(n)
        z[0]=-1.
        E=mm(Y,np.diag(z),np.linalg.inv(Y))
        v=np.linalg.inv(Y).T[:,0]
        v/=norm(v)
        T=rng.normal(size=(n,n))
        V=np.eye(n)+mm(T.T,T)
        base=np.dot(v,np.dot(V,v))
        val=np.dot(v,np.dot(E,np.dot(V,v)))
        internal.append([n,j,rel(mm(E,E),np.eye(n)),val,abs(val/base+1)])
save("D_involutions","N trial involution_error negative_test ratio_error",internal)
record("D_involution_largest_witness",max(x[3] for x in internal))
check("D3 negative dual eigendirection",max(x[3] for x in internal)<0 and max(x[-1] for x in internal)<1.e-12)
# Boundary of the regular class: Euclidean massive vector covariance (Proca).
# The nn^T/m^2 normal contact term is subtracted before positive-time inversion.
proc=[]
for j in range(100):
    m=rng.uniform(.5,2.)
    n=unit(4)
    k=rng.normal(size=4)
    k-=n*np.dot(k,n)
    om=np.sqrt(m*m+np.dot(k,k))
    p=k-1j*om*n
    r=refl(n)
    residue=np.eye(4)+np.outer(p,p)/m**2
    signed=mm(r,residue)
    ev=eigvalsh(signed)
    expected=np.array([0.,1.,1.,1.+2*np.dot(k,k)/m**2])
    # nn component of the contact-subtracted raw kernel, divided by exp(-omega u)/(2 omega)
    nn=np.dot(n,np.dot(residue,n)).real
    proc.append([j,m,norm(k),rel(signed,signed.T.conj()),rel(ev,expected),ev[0],ev[1],nn])
save("D_proca","trial mass k_norm hermitian_residual eig_residual min_eig first_nonzero normal_raw",proc)
record("D_Proca_spectrum_residual",max(x[4] for x in proc))
check("D4 vector contact exception, positive rank three",metrics["D_Proca_spectrum_residual"]<1.e-12 and
      max(x[3] for x in proc)<1.e-12 and max(x[-1] for x in proc)<0 and min(x[6] for x in proc)>.999)

# 6C/D stress tests. The angular argument does not use rationality.
say("--- C and D | extensions and boundary tests ---")
def disk(f):
    root=np.sqrt(f+0j)
    return (root-1)/(root+1)
def radial_h(s):
    return disk(.7/(1+s)+.9/(4+s)**.25)
from functools import lru_cache
@lru_cache(None)
def composite(order,panels):
    x,w=roots_legendre(order)
    return ((2*np.arange(panels)[:,None]+1+x[None,:])/panels-1).ravel(),np.tile(w,panels)/panels
def smooth_chart(z,center,width,order,model,panels=1):
    x,w=composite(order,panels)
    eta=np.cos(z)
    if eta.real<0:eta=-eta
    shift=np.log(eta)
    u=center+shift.real+10*width*x
    if model=="radial":
        c=radial_h(.67+np.exp(2*u-2*shift))
    elif model=="product":
        c=disk(1/((1+np.exp(2*u))*(1+np.exp(2*u)*np.tan(z)**2)))
    else:raise ValueError(model)
    return np.dot(w,np.exp(-((u-center-shift)/width)**2)*c)*10/np.sqrt(np.pi)
glue=[]
for center in (-1.2,.15,1.4):
    width=1.15
    def fun(x):
        return np.exp(-x*x)*radial_h(.67+np.exp(2*(center+width*x))).real/np.sqrt(np.pi)
    target=quad(fun,-11,11,epsabs=1.e-13,epsrel=1.e-13)[0]
    for angle in (-61,-18,11,45,70,111):
        for y0 in (-8.,-.9,0.,.75,4.,18.):
            z=np.deg2rad(angle)+1j*y0
            m=smooth_chart(z,center,width,800,"radial")
            raw=smooth_chart(z-np.pi/6,center,width,800,"radial")
            m2=smooth_chart(z-np.pi/6,center,width,128,"radial",160)
            m3=smooth_chart(z-np.pi/6,center,width,64,"radial",160)
            co=smooth_chart(z,center,width,400,"radial")
            glue.append([center,angle,y0,m.real,m.imag,abs(m-target),abs(m-m2),max(abs(m-co),abs(m2-m3)),abs(m-raw)])
save("C_strips","center degrees imaginary_angle real_smear imag_smear real_axis_error chart_difference refinement unsplit_chart_difference",glue)
record("C_unsplit_error",max(x[-1] for x in glue))
record("C_real_axis_error",max(x[5] for x in glue))
record("C_gluing_error",max(x[6] for x in glue))
record("C_smear_refinement",max(x[7] for x in glue))
check("C8 two complex-angle charts on a continuous spectrum",metrics["C_real_axis_error"]<1.e-7
      and metrics["C_gluing_error"]<1.e-7 and metrics["C_smear_refinement"]<1.e-5)
o1,o2=[smooth_chart(a,0.,1.15,400,"product") for a in (.15,np.pi/4)]
record("C_orthogonal_chart_real_variation",abs(o1-o2))
# Product of four axes invariant under *all* signed permutations. At k=0 on
# a bisector, C=(1+q^2/2)^-2, the critical repeated pole.
mass=np.sqrt(2.)
def doublepole(t):
    return (1+mass*t)*np.exp(-mass*t)/mass**3
bisect=np.array([[doublepole(t+s) for t in [.1,.7]] for s in [.1,.7]])
record("C_bisector_det",np.linalg.det(bisect))
check("C9 product on four axes, bisector fails",abs(o1-o2)>1e-4 and np.linalg.det(bisect)<-1.e-5)
# Slow tail, beta=1/4, no normal L1. Use a change of variable y=w^4.
beta=.25
slow=[]
for c in (1.,np.sqrt(2.),2.5):
    for u in (.15,.35,.75,1.4,3.):
        def spectral_frac(w):
            om=np.sqrt(c*c+w**4)
            return (2*np.sin(np.pi*beta)/np.pi)*w**2*np.exp(-u*om)/om
        sp=quad(spectral_frac,0,np.inf,epsabs=1.e-13,epsrel=1.e-13)[0]
        d=fourier(lambda q:(q*q+c*c)**(-beta),u,atol=5.e-12)
        parts=2*beta/(np.pi*u)*quad(lambda q:q*(q*q+c*c)**(-beta-1),0.,np.inf,
                    weight="sin",wvar=u,epsabs=8.e-13,limlst=200)[0]
        b=frac_transform(u,c,beta)
        slow.append([c,u,d.real,b,sp,parts,abs(d-sp),abs(b-sp),abs(parts-sp)])
save("C_slow","omega u direct bessel stieltjes parts direct_error bessel_error parts_error",slow)
record("C_slow_max_error",max(max(row[-3:]) for row in slow))
check("C10 infinite time-zero variance control",metrics["C_slow_max_error"]<1e-11)
# An anisotropic polynomial contact term invisible to separated linear tests
# but invariant under a finite connected generating set of four reflections.
pv=sy.Matrix(sy.symbols("p0:4"))
def contact(v):return sum(z**4 for z in v)
def exact_ref(v):
    a=sy.Matrix(v)
    return sy.eye(4)-2*a*a.T/a.dot(a)
def invariant(u):
    return sy.expand(contact(exact_ref(u)*pv)-contact(pv))==0
cc=[invariant(v) for v in chain]
say("D contact finite symmetries",cc,"generic",invariant([1,2,0,0]))
check("D5 contact exclusion needed for raw covariance theorem",all(cc) and not invariant([1,2,0,0]))

say("checks",sum(checks.values()),"/",len(checks))
say("elapsed_seconds",round(time.perf_counter()-start,4))
(out/"summary.json").write_text(json.dumps(dict(seed=seed,checks=checks,metrics=metrics),indent=2,allow_nan=False)+"\n")
log.close()
cache.cleanup()
if not all(checks.values()):raise SystemExit("failed checks")
