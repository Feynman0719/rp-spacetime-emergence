"""Fixed-vacuum dynamics. Run with python3 experiment.py NEW_DIRECTORY.
All inputs are fixed. No network, random numbers or external data.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='1'
import sys, platform, hashlib, csv, time, math, json
from pathlib import Path
from datetime import datetime, timezone
if len(sys.argv)!=2:
    raise SystemExit('Usage: python3 experiment.py NEW_DIRECTORY')
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=False)
os.environ.setdefault('MPLCONFIGDIR',str(out.resolve()/'.mpl'))
import numpy as np
np.seterr(divide='raise',over='raise',invalid='raise')
# Direct contractions rather than the system BLAS matmul dispatch.
def prod(*args):
    q=args[0]
    for m in args[1:]:
        q=np.einsum('ik,kj->ij',q,m,optimize=False)
        if not np.all(np.isfinite(q)): raise ArithmeticError('non-finite matrix product')
    return q

def exp_series(K):
    # scale until norm <= 0.25, Taylor remainder <= exp(.25)*.25**21/21!
    scale=max(0,int(np.ceil(np.log2(4*la.norm(K,np.inf)))))
    T=K/2**scale
    M=np.eye(len(K))
    term=M.copy()
    for i in range(1,21):
        term=prod(term,T)/i
        M+=term
    for _ in range(scale): M=prod(M,M)
    return M

from scipy import linalg as la
from scipy.special import j0
from scipy.integrate import quad
import scipy, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

log=open(out/'run.log','w',encoding='utf-8',buffering=1)
def say(*args):
    print(*args,flush=True)
    print(*args,file=log)
def table(name,cols,rows):
    with (out/(name+'.csv')).open('w',newline='') as fh:
        w=csv.writer(fh)
        w.writerow(cols.split())
        w.writerows(rows)
checks={}
def test(name,ok):
    checks[name]=bool(ok)
    say('PASS' if ok else 'FAIL',name)
def maxabs(x): return float(np.max(np.abs(x)))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
start=time.perf_counter()
say('UTC',datetime.now(timezone.utc).isoformat(),'script sha256',sha(Path(__file__)))
say('Command',sys.executable,*sys.argv)
say('Platform',platform.platform(),'Python',platform.python_version(),'numpy',np.__version__,
    'scipy',scipy.__version__,'matplotlib',matplotlib.__version__)
say('Floating point exceptions: ',np.geterr())
say('No stochastic inputs. Float64/complex128. Single threaded BLAS requested.')
say('Units: m=hbar=c0=1. N sites, a spacing, k=2pi n/(Na), q=2sin(ka/2)/a.')
cases=['KG','slow','drift','grad','shift','mass']
labels=['KG','0.6 H','H + 0.4 P','higher gradients','energy shift','other mass shell']
def omega(k): return np.sqrt(1+k*k)
def modes(case,k,a=0.):
    q=2*np.sin(k*a/2)/a if a else k
    p=np.sin(k*a)/a if a else k
    w=omega(q)
    even={'KG':w,'slow':.6*w,'drift':w,'grad':(1+.25*q*q)*w,
          'shift':w+.5,'mass':np.sqrt(4+q*q)}[case]
    odd=.4*p if case=='drift' else 0*k
    return w,even,odd
def circ(x): return la.circulant(np.fft.ifft(x))

# 1. Recover vacuum independently through Williamson calculus on real phase space.
# x=(phi,pi), G=quadratic energy, C=i sqrt(G) J sqrt(G).
# Gamma=G^{-1/2}|C|G^{-1/2}/2. Odd drift uses phi_dot=A pi + D phi, D(k)=-ib(k).
def vacuum(case,N,a):
    k=2*np.pi*np.fft.fftfreq(N,a)
    w,e,b=modes(case,k,a)
    A,B,D=[circ(x).real for x in (e/w,e*w,-1j*b)]
    G=np.block([[B,D.T],[D,A]])
    I=np.eye(N)
    J=np.block([[0*I,I],[-I,0*I]])
    s,U=la.eigh(G)
    if min(s)<=0: raise ValueError('unstable quadratic form')
    R=prod(U*np.sqrt(s),U.T)
    iR=prod(U/np.sqrt(s),U.T)
    nu,V=la.eigh(prod(1j*R,J,R))
    Y=prod(iR,V)
    cov=prod(Y*(.5*np.abs(nu)),Y.conj().T).real
    target=la.block_diag(circ(.5/w).real,circ(.5*w).real)
    idx=np.r_[0:N//2,N:N+N//2]
    ga=cov[np.ix_(idx,idx)]
    symp=np.sort(la.eigvals(prod(1j*np.kron([[0.,1.],[-1.,0.]],np.eye(N//2)),ga)).real)[N//2:]
    occ=np.maximum(0.,symp-.5)
    occ=occ[occ>1e-12]
    entropy=np.sum((1+occ)*np.log1p(occ)-occ*np.log(occ))
    K=prod(J,G)
    # Independent retarded kernel: upper-right canonical flow block, at t=0.37.
    t=.37
    flow=exp_series(t*K)[:N,N:]
    kernel=circ(np.exp(-1j*b*t)*np.sin(e*t)/w)
    return (min(s),maxabs(nu[N:]-np.sort(e+b)),maxabs(cov-target),
            maxabs(prod(cov,J,cov)-J/4),maxabs(prod(K,cov)+prod(cov,K.T)),entropy,
            maxabs(flow-kernel),min(symp))
say('\n1 | finite periodic chain, a=0.5. Half-ring entropy in nats. Occupations <=1e-12 dropped.')
vr=[]
for N in (24,48,96):
    for case in cases:
        row=(N,case,*vacuum(case,N,.5))
        vr.append(row)
        if N==96: say('%6s gapG=%.6g mode_err=%.2e cov_err=%.2e pure=%.2e stat=%.2e S=%.12f flow=%.2e min_nu=%.12f'%row[1:])
table('vacuum','N case min_G spectrum_error covariance_error purity_error stationarity_error entropy_nats flow_error min_symplectic_eigenvalue',vr)
test('positive Hessians, symplectic eigenvalues >=1/2 up to 1e-9',all(r[2]>0 and r[-1]>=.5-1e-9 for r in vr))
test('spectra, covariance, purity, stationarity and real-time flow match <1e-9',max(max(*r[3:7],r[8]) for r in vr)<1e-9)
test('half-ring entropy spread <1e-8 nats at each size',max(np.ptp([r[7] for r in vr if r[0]==n]) for n in (24,48,96))<1e-8)

# 2. Project one-particle commutators on a momentum grid via fourth-order differences.
# B_h=i(h*d/dk+h'/2); [B_h,g]/i applied to psi is h*g'*psi.
say('\n2 | continuum one-particle tests. Relative scale fixed c0=1, k in [-4,4].')
def deriv(y,h):
    return (np.roll(y,2)-8*np.roll(y,1)+8*np.roll(y,-1)-np.roll(y,-2))/(12*h)
br=[]
for n in (256,512,1024,2048):
    k=np.linspace(-4,4,n+1)
    dk=k[1]-k[0]
    z=slice(2,-2)
    psi=np.exp(.33j*k-.0625*k*k)
    for case in cases:
        w,e,b=modes(case,k)
        E=e+b
        def comm(h,g):
            def B(v): return h*deriv(v,dk)+.5*deriv(h,dk)*v
            return ((B(g*psi)-g*B(psi))/psi)[z]
        r1=maxabs(comm(w,k)-E[z])
        r2=maxabs(comm(w,E)-k[z])
        r3=maxabs(comm(E,E)-k[z])
        row=(n,case,r1,r2,r3,maxabs(deriv(E,dk)[z]),np.min(E-np.abs(k)))
        br.append(row)
        if n==2048: say('%6s R0P=%.5g R0H=%.5g R_EH=%.5g max|vg|=%.5g min(E-|k|)=%.5g'%row[1:])
table('boost','intervals case fixed_B_P fixed_B_H adapted_B_H max_speed_window min_spectral_margin_window',br)
bfin={r[1]:r[2:] for r in br if r[0]==2048}
test('only KG passes both fixed-boost tests at 1e-8',[c for c in cases if max(bfin[c][:2])<1e-8]==['KG'])
test('shift evades [B0,H] alone',bfin['shift'][1]<1e-8 and bfin['shift'][0]>.49)
test('mass evades boost fitted to dispersion',bfin['mass'][2]<1e-8 and bfin['mass'][0]>.99)

# 3. Half-chain modular stationarity candidate from midpoint-weighted energy density.
# Infinite line via Fourier quadrature. No hard wall on far side of measured block.
say('\n3 | midpoint ansatz for half-line generator, a=1. Kept rows 0..23, padded to 128.')
def stationarity(symbol,modes_n=8192,m=1.,cut=24,pad=128,weighted=True):
    k=2*np.pi*np.fft.fftfreq(modes_n)
    w=np.sqrt(m*m+4*np.sin(k/2)**2)
    f=symbol(k,w)
    def block(a):
        return la.toeplitz(np.fft.irfft(a[:modes_n//2+1],n=modes_n)[:pad])[:cut,:]
    q,p=block(.5/w),block(.5*w)
    x=np.arange(pad)+.5
    W=(x[:cut,None]+x[None,:])/2 if weighted else 1.
    A,B=W*block(f),W*block(f*w*w)
    return prod(A,p.T)-prod(q,B.T)
mr=[]
for m in (.35,1.,2.):
    for d in (3,5,8):
        for size in (4096,8192):
            D=np.column_stack([stationarity(lambda k,w: np.cos(j*k),size,m).ravel() for j in range(d+1)])
            _,s,vh=la.svd(D,full_matrices=False)
            row=(m,d,size,*[s[0],s[-2],s[-1],np.linalg.norm(vh[-1,1:]),np.linalg.norm(D[:,0])])
            mr.append(row)
            if size==8192: say('m=%.2g degree=%d smax=%.5g next=%.5g min=%.3g nonconstant_norm=%.3g const_resid=%.3g'%(m,d,*row[3:]))
table('modular_svd','m degree fft_size s_max s_penultimate s_min nonconstant_norm constant_residual',mr)
test('midpoint inverse problem: one numerical null direction aligned to constant',all(r[4]>1e-6 and max(r[5:])<1e-10 for r in mr))
st=[]
for c in cases:
    if c=='drift':continue
    def symbol(k,w):
        return modes(c,k,1.)[1]/w
    v=[la.norm(stationarity(symbol,pad=pad,weighted=wt)) for wt,pad in [(True,128),(True,192),(False,128)]]
    st.append((c,*v))
    say('case=%s midpoint=%.5g pad_check=%.5g unweighted=%.5g'%(c,*v))
table('stationarity','case norm_pad128 norm_pad192 no_weight',st)
test('midpoint residual stable with padding, negative control fails',max(abs(v[1]-v[2]) for v in st)<1e-10 and st[0][3]>1e-4)

# 4. Compactly supported detector. Eight independent uniforms of width 2r/8
# give a normalized B-spline on [-r,r], Fourier transform sinc(kr/8)^8.
# C(t,k)=i[phi_k(t),phi_-k(0)]=exp(-ibt)*sin(e*t)/w, divided by box length after summing.
say('\n4 | smeared commutator t=1. detector support xc+-r, continuum and lattice.')
def detector(k,r):
    return np.sinc(k*r/(8*np.pi))**8
def measure(c,L,a,x,r,t=1.):
    N=int(round(L/a))
    k=2*np.pi*np.arange(N//2+1)/L
    w,e,b=modes(c,k,a)
    # Compact detector sampled on lattice, including periodic frequency images.
    sm=detector(k,r)
    for j in (1,2,3):
        sm+=detector(k+2*np.pi*j/a,r)+detector(k-2*np.pi*j/a,r)
    val=sm*np.cos(k*x-b*t)*np.sin(e*t)/w
    return (val[0]+val[-1]+2*np.sum(val[1:-1]))/L
def continuum(c,L,x,r,K,t=1.):
    k=2*np.pi*np.arange(0,math.ceil(L*K/(2*np.pi)))/L
    w,e,b=modes(c,k)
    v=detector(k,r)*np.cos(k*x-b*t)*np.sin(e*t)/w
    return (2*v.sum()-v[0])/L
def density(y,r):
    # Inverse Fourier transform of detector by Irwin-Hall identity.
    z=4*(1-abs(y)/r)
    return 4/r*sum((-1)**j*math.comb(8,j)*max(0.,z-j)**7 for j in range(5))/math.factorial(7)
def exact(x,r,t=1.,u=0.,v=1.):
    f=lambda y: density(y,r)*.5*j0(np.sqrt(max(0.,(v*t)**2-(x+y-u*t)**2))) if abs(x+y-u*t)<v*t else 0.
    return quad(f,-r,r,points=[-r/2,0.,r/2,u*t-x-v*t,u*t-x+v*t],epsabs=1e-12)[0]
windows=[(.5,.375),(1.25,.125),(2.5,.375)]
pr=[]
for x,r in windows:
    for c in cases:
        analytic=exact(x,r,u=.4 if c=='drift' else 0.,v=.6 if c=='slow' else 1.) if c in ['KG','slow','drift'] else None
        for L in (256,512,1024):
            pr.append((x,r,c,'continuum_sum',L,0.,256,continuum(c,L,x,r,256),analytic))
        for a in (1/16,1/32,1/64,1/128,1/256,1/512):
            pr.append((x,r,c,'lattice',512,a,np.pi/a,measure(c,512,a,x,r),analytic))
        pr.append((x,r,c,'lattice',1024,1/512,512*np.pi,measure(c,1024,1/512,x,r),analytic))
        say('x=%.2f r=%.3f %6s lattice(L1024)=%.10g continuum_sum(L1024)=%.10g exact=%s'%(x,r,c,pr[-1][7],pr[-8][7],analytic))
table('propagation','center radius case method box_L spacing cutoff value KG_exact_or_blank',pr)
test('KG/slow/drift continuum sums agree with Bessel integral <1e-7',max(abs(row[7]-row[8]) for row in pr if row[8]!=None and row[3]=='continuum_sum')<1e-7)
def last(x,c):return [row[7] for row in pr if row[0]==x and row[2]==c][-1]
test('outside reference cone: tilted signal at x=1.25 only inside shifted cone',last(1.25,'drift')>.3 and abs(last(2.5,'drift'))<1e-7)
test('nonzero spacelike detector signals for mass and shift',min(abs(last(2.5,c)) for c in ('mass','shift'))>1e-4)

# 5. Direct check of the infinite-chain boundary identity; Fourier coefficients of cos(d*k).
say('\n5 | D[d,d] = -d*Q[d+1]/4 for the highest cosine. Testing different masses.')
dr=[]
for m in (.35,1.,2.):
    k=2*np.pi*np.fft.fftfreq(8192)
    Q=np.fft.ifft(.5/np.sqrt(m*m+4*np.sin(k/2)**2)).real
    for d in range(1,11):
        # lower-order terms deliberately included, strictly positive symbol.
        sym=lambda k,w: 2+np.cos(d*k)+.3*np.cos((d-1)*k)
        D=stationarity(sym,m=m)
        pred=-d*Q[d+1]/4
        dr.append((m,d,D[d,d],pred,abs(D[d,d]-pred)))
say('max absolute error',max(row[-1] for row in dr))
test('boundary identity for degrees 1..10',max(row[-1] for row in dr)<1e-12 and max(row[3] for row in dr)<0)
table('boundary','m d measured predicted abs_error',dr)

# 6. Infinite-volume integral, controlling fast UV oscillations separately from lattice artifacts.
say('\n6 | independent infinite-volume detector integrals for t=1. Compare large boxes.')
def direct(c,x,r,split=2.,tol=2e-11):
    def integrand(k):
        w,e,b=modes(c,k)
        return math.cos(k*x-b)*math.sin(e)*detector(k,r)/(math.pi*w)
    if c!='grad':
        # Tail bound from |sinc(kr/8)|^8 <= (8/(k*r))^8.
        K=1024
        v,err=quad(integrand,0,K,epsabs=tol,epsrel=tol,limit=3000)
        return v,err+(8/(K*r))**8/(8*math.pi)
    v,err=quad(integrand,0,split,epsabs=tol,epsrel=tol)
    # y=(w^3+3w)/4. Solve cubic using sinh triple angle.
    def envelope(y):
        w=2*math.sinh(math.asinh(2*y)/3)
        k=math.sqrt(w*w-1)
        return 4*math.cos(k*x)*detector(k,r)/(math.pi*3*(w*w+1)*k)
    start_y=modes('grad',split)[1]
    z=quad(envelope,start_y,np.inf,weight='sin',wvar=1.,epsabs=tol,limlst=2000,full_output=1)
    if len(z)!=3: raise ArithmeticError(z[3])
    return v+z[0],err+z[1]
qr=[]
for x,r in windows:
    for c in cases:
        ref,err=direct(c,x,r)
        alt=direct(c,x,r,split=4.,tol=5.e-12)[0]
        box=[continuum(c,L,x,r,256) for L in ((4096,16384) if c=='grad' else (512,1024))]
        qr.append((x,r,c,ref,err,abs(ref-alt),*box,abs(box[1]-ref)))
        say('x=%.2f %6s integral=% .10g esterr=%.2g repeat_diff=%.2g box_diff=%.3g'%(x,c,ref,err,abs(ref-alt),abs(box[1]-ref)))
table('integrals','center radius case integral error_estimate split_or_tol_difference box_small box_large large_box_error',qr)
test('oscillatory quadrature: repeat agreement <2e-8',max(row[5] for row in qr)<2e-8)
test('x=2.5 all models: larger-box sums agree with quadrature <1e-6',max(row[-1] for row in qr if row[0]==2.5)<1e-6)
test('stable outer signals (shift, mass) vs lattice <1e-7',max(abs(row[3]-last(2.5,row[2])) for row in qr if row[0]==2.5 and row[2] in ('mass','shift'))<1e-7)

# 7. Local doublet counterexample. J2 generates rotations of two degenerate fields.
# H=H0+mu*charge. The field response is R(mu*t) times the KG response.
say('\n7 | two species, mu=0.4. Rotating doublet test, continuum and periodic chain.')
mu=.4
N=32
a=.5
I=np.eye(N)
V=I+(2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0))/a**2
R2=np.array([[0.,-1.],[1.,0.]])
D=mu*np.kron(R2,I)
G=np.block([[np.kron(np.eye(2),V),D.T],[D,np.eye(2*N)]])
J=np.kron([[0.,1.],[-1.,0.]],np.eye(2*N))
freq=omega(2*np.sin(np.pi*np.arange(N)/N)/a)
expected=np.sort(np.r_[freq+mu,freq-mu])
evals=la.eigvals(1j*prod(J,G))
spec_error=maxabs(np.sort(evals.real)[2*N:]-expected)
rotation=np.cos(mu)*np.eye(2)+np.sin(mu)*R2
expected_flow=np.kron(rotation,circ(np.sin(freq)/freq).real)
double_error=maxabs(exp_series(prod(J,G))[:2*N,2*N:]-expected_flow)
say('min G',min(la.eigvalsh(G)),'gap',min(expected),'spectrum err',spec_error,'t=1 flow err',double_error)
say('continuum lower branch E(8)-8',omega(8)-mu-8)
test('local doublet: stable, two frequencies, same propagation support, fails fixed spectral cone',
     min(la.eigvalsh(G))>0 and max(spec_error,double_error)<1e-10 and omega(8)-mu<8)

# 8. Finite-difference version of the small-t necessary bound in the report.
say('\n8 | finite differences d_k^2 Re C/t, d_k^3 Im C/t^2 (center k=.4, step=.3).')
def symbolC(c,k,t):
    if c=='odd':
        w=omega(k)
        e,b=w,.4*np.sin(k)
    else:
        w,e,b=modes(c,k)
    return np.exp(-1j*b*t)*np.sin(e*t)/w
def diff(c,t,j):
    k=.4+(np.arange(j+1)-j/2)*.3
    return np.diff(symbolC(c,k,t),n=j)[0]/.3**j
fr=[]
for c in cases+['odd']:
    for j in range(1,10):
        t=2.**(-j)
        fr.append((c,t,diff(c,t,2).real/t,diff(c,t,3).imag/t**2))
    say('%6s t=1/512 d2/t=% .6g d3/t^2=% .6g'%(c,*fr[-1][2:]))
table('necessary','case t second_real_over_t third_imag_over_t2',fr)
sd={r[0]:r[2:] for r in fr if r[1]==2.**-9}
test('small-t diagnostics: local drift decays, nonlinear odd drift and gradient persist',
     max(map(abs,sd['drift']))<1e-4 and abs(sd['odd'][1])>.25 and abs(sd['grad'][0]-.5)<1e-4)

say('\n9 | summaries and plots')
summary=dict(checks=checks,num_passed=sum(checks.values()),num_total=len(checks),
    max_cov_error=max(row[4] for row in vr),max_flow_error=max(row[8] for row in vr),
    max_entropy_spread=max(float(np.ptp([r[7] for r in vr if r[0]==n])) for n in (24,48,96)),
    max_purity_error=max(row[5] for row in vr),max_stationarity_error=max(row[6] for row in vr),
    max_spectrum_error=max(row[3] for row in vr))
say(json.dumps(summary,indent=2))
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
fig,axs=plt.subplots(1,2,figsize=(11.4,4.65))
colors=['#133759','#78828c','#157a74','#b05428','#74529f','#c34054']
for ax in axs:
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color='#dde4eb',lw=.75)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9)
tau=np.linspace(0,1.7,241)
for c,col,name in zip(cases,colors,labels):
    w,e,b=modes(c,1.5)
    axs[0].plot(tau,.5/w*np.exp(-tau*(e+b)),label=name,color=col,lw=2)
axs[0].set(title='A    Euclidean correlator at k = 1.5',xlabel=r'Imaginary time $\tau$',ylabel=r'$G(\tau,k)$',xlim=(0,1.7),ylim=(0,.29))
axs[0].legend(fontsize=8,frameon=False)
# Show continuum detector scan. Linear-dispersion tails only, checked at 2.5 above.
xx=np.arange(1.5,4.001,.025)
scan=[]
for c in ['KG','shift','mass']:
    vals=[continuum(c,256,x,.375,512) for x in xx]
    axs[1].plot(xx,vals,label=labels[cases.index(c)],color=colors[cases.index(c)],lw=2)
    scan.extend((c,x,y) for x,y in zip(xx,vals))
    ref=next(row[3] for row in qr if row[0]==2.5 and row[2]==c)
    axs[1].scatter([2.5],[ref],s=32,color=colors[cases.index(c)],edgecolors='white',zorder=5)
table('profile','case center value',scan)
axs[1].set(title='B    Response outside the reference cone at t = 1',xlabel='Detector center x  (radius 0.375)',ylabel='Smeared commutator',xlim=(1.5,4))
axs[1].legend(frameon=False,fontsize=9)
for ax in axs: ax.title.set_fontsize(11);ax.title.set_weight('semibold')
fig.suptitle('One vacuum, different dynamics',x=.065,ha='left',fontsize=16,weight='bold',color='#133759')
fig.tight_layout(pad=1.55)
fig.savefig(out/'comparison.png',dpi=165)
plt.close(fig)
say('Elapsed seconds',round(time.perf_counter()-start,3))
say('END',sum(checks.values()),'/',len(checks),'checks passed')
if not all(checks.values()): raise SystemExit(1)
