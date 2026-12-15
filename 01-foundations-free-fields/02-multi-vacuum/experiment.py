"""Reproduce the multi-field fixed-vacuum tests in a fresh output directory."""
from pathlib import Path
from functools import lru_cache
import os, sys, hashlib, platform, json, csv, time
from datetime import datetime,timezone
if len(sys.argv)!=2: raise SystemExit("usage: python3 experiment.py NEW_DIRECTORY")
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=False)
os.environ.setdefault("MPLCONFIGDIR",str(out.resolve()/".mpl"))
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy
from scipy.linalg import eigh, eigvalsh, block_diag, solve_sylvester
from scipy.special import j0,j1
from scipy.interpolate import BSpline
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
np.seterr(divide="raise",over="raise",invalid="raise")
start=time.perf_counter()
log=(out/"run.log").open("w",buffering=1)
def say(*xs):
    print(*xs,file=log); print(*xs,flush=True)
checks={}
def test(name,ok):
    checks[name]=bool(ok)
    say("PASS" if ok else "FAIL",name)
def table(name,headers,rows):
    with (out/(name+".csv")).open("w",newline="") as f:
        w=csv.writer(f);w.writerow(headers.split());w.writerows(rows)
def mm(*xs):
    a=xs[0]
    for b in xs[1:]:
        a=np.einsum("ij,jk->ik",a,b,optimize=False)
        if not np.all(np.isfinite(a)): raise ArithmeticError("nonfinite product")
    return a
def err(x): return float(np.max(np.abs(x)))
def matfun(a,fn):
    d,u=eigh(a)
    return mm(u*fn(d),u.conj().T)
def expm_real(a):
    s=max(0,int(np.ceil(np.log2(4*np.linalg.norm(a,np.inf)))))
    a=a/2**s
    z=np.eye(len(a)); term=z.copy()
    for j in range(1,21):
        term=mm(term,a)/j
        z+=term
    for j in range(s): z=mm(z,z)
    return z
say("UTC",datetime.now(timezone.utc).isoformat(),"sha256",hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
say("Command",sys.executable,*sys.argv)
say("Platform",platform.platform(),"Python",platform.python_version(),"numpy",np.__version__,"scipy",scipy.__version__,"matplotlib",matplotlib.__version__)
say("float64/complex128",np.geterr(),"single-thread BLAS requested")
I=np.eye(2); J=np.array([[0.,-1.],[1.,0.]])
X=np.array([[0.,1.],[1.,0.]])
b=.6; mu=.30; d=1-b
# (masses, A, U, R) with dot phi = A pi + (R - U d_x) phi for valid examples
models={
"KG":((1,1),I,I*0,J*0),
"rotation":((1,1),I,I*0,mu*J),
"split":((1,1),np.diag([1.,b]),I*0,J*0),
"coupled":((1,1),np.diag([1.,b]),I*0,mu*J),
"noncommuting":((1,1),np.diag([.8,.55]),.2*X,.20*J),
"distinct":((1,2),np.diag([1.,.8]),np.diag([0.,-.1]),J*0),
"badmix":((1,2),I+.4*X,I*0,J*0),
}
def spectral_data(name,k,a=0.):
    masses,A,U,R=models[name]
    q=2*np.sin(.5*k*a)/a if a else k
    p=np.sin(k*a)/a if a else k
    w=np.sqrt(q**2+np.square(masses))
    h=np.sqrt(w[:,None]*w[None,:])*A+p*U+1j*R
    return w,h
say("\n1. Model definitions, characteristic matrices and common-spectrum test")
speeds=[]
for name,(m,A,U,R) in models.items():
    vl=eigvalsh(U-A); vr=eigvalsh(U+A)
    grid=np.r_[np.linspace(0,6,241),np.geomspace(6,1e4,81)]
    ee=np.array([eigvalsh(spectral_data(name,k)[1]) for k in grid])
    margin=eigvalsh(spectral_data(name,8.)[1])[0]-8
    row=[name,*vl,*vr,np.min(ee),margin,err(mm(A,U)-mm(U,A)),err(mm(A,R)-mm(R,A))]
    speeds.append(row)
    say(name,"m",m,"A",A.tolist(),"U",U.tolist(),"R",R.tolist())
    say("  slopes (-,+), sampled gap, E_min(8)-8, [A,U],[A,R]",np.round(row[1:],8).tolist(),
        "(UV slopes alone, propagation fails)" if name=="badmix" else "")
table("speeds","case left1 left2 right1 right2 sampled_min margin_k8 comm_AU comm_AR",speeds)
test("same outer speeds but irreducible coupled matrices",np.allclose(speeds[3][1:5],[-1,-b,b,1]) and speeds[3][-1]>.11)
test("lower branch violates forward spectrum in rotation and coupled cases",all(speeds[j][6]<0 for j in [1,3]))
test("noncommuting A,U test actually noncommuting",speeds[4][7]>.04)

# Construct the real energy matrix in canonical variables on a ring.
# For badmix the potential W A W is nonlocal, not the local expression W^2 A.
def ring(name,N,a=.5,t=.73):
    m,A,U,R=models[name]
    k=2*np.pi*np.fft.fftfreq(N,a)
    K=np.eye(N)
    grad=(np.roll(K,-1,axis=0)-np.roll(K,1,axis=0))/(2*a)
    lap=(2*K-np.roll(K,-1,axis=0)-np.roll(K,1,axis=0))/a**2
    W2=np.kron(I,lap)+np.kron(np.diag(np.square(m)),K)
    W=matfun(W2,np.sqrt)
    Winv=matfun(W2,lambda y:1/np.sqrt(y))
    QA=np.kron(A,K)
    D=np.kron(R,K)-np.kron(U,grad)
    G=np.block([[mm(W,QA,W),D.T],[D,QA]])
    sym=np.kron(-J,np.eye(2*N))
    vals,V=eigh(G)
    if vals[0]<=0: raise ValueError("unstable")
    root=mm(V*np.sqrt(vals),V.T); inv=mm(V/np.sqrt(vals),V.T)
    nu,B=eigh(mm(1j*root,sym,root))
    cov=mm(inv,B*(np.abs(nu)/2),B.conj().T,inv).real
    gen=mm(sym,G)
    flow=expm_real(t*gen)[:2*N,2*N:]
    target=[]; energies=[]
    for p in k:
        w,h=spectral_data(name,p,a)
        hm=spectral_data(name,-p,a)[1].T
        energies.extend(eigvalsh(h))
        target.append(.5j*(matfun(h,lambda l:np.exp(-1j*l*t))-matfun(hm,lambda l:np.exp(1j*l*t)))/np.sqrt(w[:,None]*w[None,:]))
    blocks=np.fft.ifft(target,axis=0)
    guess=blocks[(np.arange(N)[:,None]-np.arange(N)[None,:])%N].transpose(2,0,3,1).reshape(2*N,2*N)
    subid=np.concatenate([np.arange(i*N,i*N+N//2) for i in range(4)])
    sub=cov[np.ix_(subid,subid)]
    sn=eigvalsh(mm(matfun(sub,np.sqrt),1j*np.kron(-J,np.eye(N)),matfun(sub,np.sqrt)))[N:]
    occ=sn-.5;occ=occ[occ>1e-11]
    entropy=np.sum((1+occ)*np.log1p(occ)-occ*np.log(occ))
    return [name,N,vals[0],err(cov-.5*block_diag(Winv,W)),err(mm(cov,sym,cov)-sym/4),
        err(mm(gen,cov)+mm(cov,gen.T)),err(np.sort(energies)-nu[2*N:]),err(guess-flow),entropy]
say("\n2. Independent canonical rings a=.5, t=.73, entropy half-ring nats, n<=1e-11 discarded")
rings=[ring(name,N) for N in (16,32,48) for name in models]
table("rings","case N min_hessian cov_error purity_error stationary_error energy_error flow_error entropy_nats",rings)
for row in rings[-len(models):]:say('%s N%d Gmin=%.5g cov=%.3g pure=%.3g stat=%.3g E=%.3g flow=%.3g S=%.12g'%tuple(row))
test("canonical Hessian positive and Williamson checks <2e-10",min(r[2] for r in rings)>0 and max(max(r[3:8]) for r in rings)<2e-10)
spread=max(np.ptp([r[-1] for r in rings if r[1]==N and models[r[0]][0]==m]) for N in [16,32,48] for m in [(1,1),(1,2)])
say("maximum spread of S within mass and size group",spread)
test("same entropies for same fixed masses",spread<1e-8)

# 3. Equal mass coupled fields. Real space Dyson expansion resummed with Bessel functions.
# s=x/t, z=fast-species time fraction; right-continuous choices at jumps do not affect integrals.
leggauss=lru_cache(None)(leggauss)
def point(s,t,rate=mu,degree=40):
    s=abs(s)
    if s>=1:return np.zeros((2,2))
    fast=.5*j0(t*np.sqrt(1-s*s))
    slow=.5*j0(t*np.sqrt(b*b-s*s)) if s<b else 0.
    lo=max(0.,(s-b)/d)
    g,w=leggauss(degree)
    z=lo+.5*(1+g)*(1-lo)
    y=rate*t*np.sqrt(z*(1-z))
    ratio=j1(2*y)/y if rate else np.ones_like(y)
    weights=.25*(1-lo)*w*j0(t*np.sqrt(np.maximum(0,(b+d*z)**2-s*s)))
    af=-(rate*t)**2*np.sum(z*ratio*weights)
    bs=-(rate*t)**2*np.sum((1-z)*ratio*weights)
    off=rate*t*np.sum(j0(2*y)*weights)
    return np.array([[fast+af,-off],[off,slow+bs]])
spline=BSpline.basis_element(np.arange(9.))
def smeared(s,t,r,rate,degree=16):
    g,w=leggauss(degree)
    ans=np.zeros((2,2))
    for i in range(8):
        z=i+(1+g)*.5
        for a,q in zip(z,.5*w*spline(z)):
            ans+=q*point(s+(a-4)*r/4,t,rate,32)
    return ans
def momentum(name,s,t,r,L=32.,cut=4096.):
    # momentum p=k*t and box in units of t. Cases even in k only.
    p=np.arange(int(np.ceil(cut*L/(2*np.pi))))*(2*np.pi/L)
    k=p/t
    m,A,U,R=models[name]
    assert err(U)==0
    w1=np.sqrt(k*k+m[0]**2);w2=np.sqrt(k*k+m[1]**2)
    e1=w1*A[0,0];e2=w2*A[1,1]
    h12=np.sqrt(w1*w2)*A[0,1]+1j*R[0,1]
    h0=(e1+e2)*.5;dif=(e1-e2)*.5
    rad=np.sqrt(dif**2+np.abs(h12)**2)
    phase=np.exp(-1j*t*h0)
    cc=np.cos(rad*t)
    ss=-1j*t*np.sinc(rad*t/np.pi)
    weights=(2/(t*L))*np.cos(p*s)*np.sinc(p*r/(8*np.pi))**8
    weights[0]*=.5
    def ele(a,w):return np.sum(-np.imag(phase*a)*weights/w)
    return np.array([[ele(cc+ss*dif,w1),ele(ss*h12,np.sqrt(w1*w2))],
        [ele(ss*np.conj(h12),np.sqrt(w1*w2)),ele(cc-ss*dif,w2)]])
say("\n3. Real-space Dyson/Bessel vs Fourier. s=x/t, radius=.04 t; components in order 11,12,21,22.")
front=[]
for name,rate in [('split',0.),('coupled',mu)]:
    for t in (1.,.5,.125):
        for s in (.25,.8,.95,1.10):
            v=smeared(s,t,.04,rate)
            q=momentum(name,s,t,.04)
            z=momentum(name,s,t,.04,64.,6144.)
            row=[name,t,s,*v.ravel(),*z.ravel(),err(q-v),err(z-v)]
            front.append(row)
            if t==1.:say(name,s,'real',v.ravel().tolist(),'max error',row[-1])
table("front","case t s real11 real12 real21 real22 fourier11 fourier12 fourier21 fourier22 error_32 error_64",front)
test("Dyson-Bessel and Fourier agree <1e-10",max(max(r[-2:]) for r in front)<1e-10)
test("slow field reaches outer layer only with mixing",all((r[6]<-1e-7 if r[0]=='coupled' else r[6]==0) for r in front if r[2] in [.8,.95]))
test("outside cone all components below 1e-10",all(max(abs(x) for x in r[7:11])<1e-10 for r in front if r[2]>1))
sc=[]
for s in (.7,.8,.95):
    for j in range(9):
        t=2.**-j; val=point(s,t)[1,1]/t**2
        pred=-mu**2/4*((1-s)/d)**2
        sc.append((s,t,val,pred,abs(val/pred-1)))
    say("s=%.2f t=%.6f C22/t^2=%.12g limit=%.12g rel=%.2g"%sc[-1])
table("onset","s t C22_over_t2 limit relative_error",sc)
test("slow edge quadratic onset",max(r[-1] for r in sc if r[1]==2.**-8)<5e-6)

# 4. A false positive for checking only the t and t^2 terms.
say("\n4. Unequal mass trial g=.4. Radius r=.2, centers outside 1.4 t. Fourier finite boxes.")
tail=[]
for t in (.6,.3,.15):
    for xc in (1.35,1.85):
        # L and cut in physical units
        vals=[momentum('badmix',xc/t,t,.2,L/t,cut*t) for L,cut in [(24,384),(48,768),(96,1536),(192,2048)]]
        tail.append([t,xc,*vals[-1].ravel(),err(vals[0]-vals[-1]),err(vals[1]-vals[-1]),err(vals[2]-vals[-1])])
        say("t",t,"x",xc,"C11 %.12g C12 %.12g diffs %.3g %.3g %.3g"%(tail[-1][2],tail[-1][3],*tail[-1][-3:]))
table("unequal_tail","t x C11 C12 C21 C22 delta24 delta48 delta96",tail)
test("unequal mass tail robust to larger box and cutoff",all(abs(r[2])>1e-8 and r[-1]<1e-10 for r in tail))

# Moment formulas M_n = [X(WX)^(n-1) - (-1)^n Y(WY)^(n-1)]/2.
def moments(w,A,B,nmax):
    W=np.diag(w); x=A+B;y=A-B
    p=x.copy(); q=y.copy(); values=[]
    for n in range(1,nmax+1):
        values.append((p-(-1)**n*q)/2)
        p=mm(p,W,x); q=mm(q,W,y)
    return values
def solveB(w,A,D):
    W=np.diag(w)
    return solve_sylvester(mm(A,W),mm(W,A),D)
def residue_atoms(w,A,B):
    # Return (frequency, positive absolute weight, X/Y sector) before grouping equal poles.
    atoms=[]
    for sign in (1,-1):
        root=matfun(A+sign*B,np.sqrt)
        lam,V=eigh(sign*mm(root,np.diag(w),root))
        C=mm(root,V)
        for j,x in enumerate(lam):
            atoms.append((x,np.outer(C[:,j],C[:,j].conj())/(2*abs(x)),sign))
    return atoms
say("\n5. Sylvester, moment and signed residue identities. Random finite tests include indefinite W.")
rng=np.random.default_rng(734019)
signed=[]
for n in (2,3,5):
    for rep in range(24):
        w=np.sqrt(1.3**2+np.arange(1,n+1)**2)
        S=rng.normal(size=(n,n)); A=np.eye(n)+mm(S,S.T)/n
        W=np.diag(w)
        Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        B=(Z+Z.conj().T)*.035
        if rep%2: w[::2]*=-1
        W=np.diag(w)
        m1,D,T,*_=M=moments(w,A,B,6)
        sol=solveB(w,A,D)
        lhs=T-mm(D,np.linalg.inv(A),D)
        rhs=mm(A,W,A-mm(B,np.linalg.inv(A),B),W,A)
        atoms=residue_atoms(w,A,B)
        Et=sum(np.sign(x)*sign*weight for x,weight,sign in atoms)
        zero=sum(np.sign(x)*weight for x,weight,sign in atoms)
        me=max(err(sum(x**j*np.sign(x)*weight for x,weight,sign in atoms)-M[j-1])/(1+err(M[j-1])) for j in range(1,7))
        signed.append((n,rep,min(eigvalsh(A+B)[0],eigvalsh(A-B)[0]),err(sol-B),err(lhs-rhs)/(1+err(rhs)),
                       err(Et-np.diag(1/w)),err(zero),me))
table("identities","n rep min_XY sylvester_error schur_relative_error signed_sum_error zeroth_error moments_rel_error",signed)
mx=np.max(np.array(signed)[:,3:],axis=0)
say("seed=734019; 72 tests; max errors on Sylvester, Schur, weighted sum, zeroth and moments",mx.tolist())
test("algebra identities with positive and indefinite W",max(mx)<1e-9 and min(row[2] for row in signed)>0)
say("\n6. Sign-flip obstruction in polynomial moments for mass 1 and 2. k=.75.")
trials=[
    ("diagonal",np.diag([.9,.7]),np.diag([.12,-.08])),
    ("badmix",I+.4*X,np.zeros((2,2))),
    ("D_mix",I,.2*X+.12j*J),
    ("both_mix",I+.15*X,.12*X+.08j*J),
]
flips=[]
for name,A,D in trials:
    w=np.sqrt(.75**2+np.array([1.,4.]))
    ws=w*np.array([-1,1])
    B=solveB(w,A,D);Bs=solveB(ws,A,D)
    gmin=min(eigvalsh(A+s*bb)[0] for bb in (B,Bs) for s in (1,-1))
    deltas=[err(l-r) for l,r in zip(moments(w,A,B,5),moments(ws,A,Bs,5))]
    flips.append([name,gmin,*deltas])
    say(name,"min_XY",gmin,"moment differences",deltas)
table("flips","case min_XY delta1 delta2 delta3 delta4 delta5",flips)
test("sheet flip preserves all diagonal moments, fails mixed examples at order 3",
     max(flips[0][2:])<1e-10 and all(max(r[2:4])<1e-10 and r[4]>1e-3 for r in flips[1:]))
test("analytic mixed third moment flip difference (11)",abs(abs(moments(w,I+.4*X,0*I,3)[2][0,0]-moments(ws,I+.4*X,0*I,3)[2][0,0])-4*.4**2*w.prod())<1e-12)
# 7. Test the short-wavelength limit of t^{-1} F_t(p/t).
def cross_F(name,k,t):
    w,h=spectral_data(name,k); hm=spectral_data(name,-k)[1].T
    return .5j*(matfun(h,lambda x:np.exp(-1j*t*x))-matfun(hm,lambda x:np.exp(1j*t*x)))/np.sqrt(w[:,None]*w[None,:])
uv=[]
for name in ['KG','rotation','coupled','noncommuting','distinct']:
    _,A,U,R=models[name]
    for p in (-2.,.7,3.):
        lim=.5j/p*(matfun(U+A,lambda l:np.exp(-1j*p*l))-matfun(U-A,lambda l:np.exp(-1j*p*l)))
        for t in (1e-2,1e-4,1e-6):
            uv.append((name,p,t,err(cross_F(name,p/t,t)/t-lim)))
table("front_limit","name p t error",uv)
uvmax=max(r[3] for r in uv if r[2]==1e-6)
say("\n7. Front scaling limit, t=1e-6, max error",uvmax)
test("front Fourier limit including [A,U]!=0",uvmax<1e-6)

# 8. Fixed-cone inequalities in the actual models, and an interior-k instability control.
say("\n8. Spectral cone and stability.")
for name in ['KG','rotation','coupled','noncommuting','distinct']:
    _,A,U,R=models[name]
    say(name,"lambda_max(A +/- U)",[eigvalsh(A+s*U)[-1] for s in (1,-1)],
        "gap to spectral lower bound at |k|=64",min(eigvalsh(spectral_data(name,k)[1])[0]-64 for k in [-64,64]))
# H=omega I+.8 k I+.8iJ. Positive at zero and positive slopes, but negative at k=-4/3.
bad=lambda k: np.sqrt(1+k*k)+.8*k-.8
say("stability trap: E_min(0)",bad(0),"asymptotic slopes",1-.8,1+.8,"E_min(-4/3)",bad(-4/3))
test("IR + UV positivity alone is insufficient",bad(0)>0 and bad(-4/3)<-.19)
test("fixed cone + spectral bound distinguishes all five distorted examples in the grid",
     [r[0] for r in speeds[:-1] if r[6]>=0]==['KG'])

# Exact real-space curves and short-time scaling plot.


profiles=[]
fig,ax=plt.subplots(1,2,figsize=(11.6,4.6),layout='constrained')
colors=['#126863','#be4a28','#284774']
for i,axis in enumerate(ax):
    axis.spines[['top','right']].set_visible(False)
    axis.grid(axis='y',color='#dbe5ec',lw=.7)
    axis.axvspan(b,1,color='#faf0d6',zorder=-2)
    axis.tick_params(labelsize=9)
    axis.set_xlabel('Ray  x / t')
    axis.set_xlim((0,1.15) if i==0 else (.60,1.04))
    axis.axhline(0,c='#738394',lw=.85)
for j,(l,r) in enumerate([(0,b),(b,1),(1,1.15)]):
    s=np.linspace(l+1e-7,r-1e-7,220)
    val=np.array([point(v,1.) for v in s])
    for a_,v_ in zip(s,val): profiles.append((a_,*v_.ravel()))
    for i in (0,1):
        ax[0].plot(s,val[:,i,i],c=colors[i],lw=2.2,label=('Fast field','Slow field')[i] if j==0 else None)
    if j==1:
        for z,t in enumerate([1.,.1]):
            ax[1].plot(s,[-point(v,t)[1,1]/t**2 for v in s],lw=2.2,c=colors[z+1],label='t = %g'%t)
        ax[1].plot(s,mu**2/4*((1-s)/d)**2,'--',c='#72b6a9',label='Short-time limit')
table("profile","s C11 C12 C21 C22",profiles)
ax[0].set_title('A    Diagonal responses at t = 1',loc='left',fontsize=12)
ax[0].set_ylabel(r'$i[\phi_j(t,x),\phi_j(0,0)]$')
ax[1].set_title('B    Slow response beyond its own front',loc='left',fontsize=12)
ax[1].set_ylabel(r'$-C_{22}(t,x)/t^2$')
ax[0].legend(frameon=False,fontsize=9,loc="center left")
ax[1].legend(frameon=False,fontsize=9,loc="upper right")
fig.suptitle('Two characteristic speeds, one outer cone',fontsize=16,ha='left',x=.065,color='#183a55',weight='bold')
fig.savefig(out/'fronts.png',dpi=160)
plt.close(fig)
summary=dict(checks=checks,passed=sum(checks.values()),total=len(checks),max_cov_error=max(r[3] for r in rings),
             max_flow_error=max(r[7] for r in rings),max_entropy_spread=float(spread),max_front_error=max(max(r[-2:]) for r in front),
             max_identity_errors=mx.tolist(),max_limit_error=uvmax)
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
say('\n',json.dumps(summary,indent=2))
say("elapsed seconds",round(time.perf_counter()-start,4))
say("END",sum(checks.values()),"/",len(checks))
if not all(checks.values()): raise SystemExit(1)
