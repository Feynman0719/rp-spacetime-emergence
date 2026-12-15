"""Independent finite checks for the localization lemma and two-width bound.
Finite Gram models, ancillary profiles and deliberately failing controls do not
claim to represent any new 4D interacting probability law.
"""
from bench import *
from fractions import Fraction as F
from math import exp,pi,log,fsum,sqrt
from itertools import product,combinations
from scipy.special import roots_legendre,erf,expit
R=Run('N4-remote',559813)
# Select orthogonal B4 normals by integer construction, omitting sqrt factors.
def basis(x):
    e=np.eye(4,dtype=int)
    live=[i for i,v in enumerate(x) if v];free=[i for i,v in enumerate(x) if not v]
    if len(free)>len(live):return None
    b=[]
    for z in free:
        w=live.pop()
        b.extend([e[w]+e[z],e[w]-e[z]])
    b.extend(e[k] for k in live)
    b=np.array(b)
    return b*np.sign(b@x)[:,None]
roots=[np.array(x) for x in product([-1,0,1],repeat=4) if
       0<sum(abs(v) for v in x)<=2 and next(t for t in x if t)>0]
frames=[np.array(t) for t in combinations(roots,4)
        if all(x@y==0 for x,y in combinations(t,2))]
cases=[]
for x in product(range(-2,3),repeat=4):
    a=basis(x); n=sum(int(np.all(b@x!=0)) for b in frames)
    good= a is not None
    k=0 if not good else int(np.min(a@x))
    err0=0 if not good else int(np.max(np.abs(a@a.T-np.diag(np.diag(a@a.T)))))
    cases.append([*x,n,int(good),k,err0])
R.save('frames','x0 x1 x2 x3 admissible found min_projection orthogonality_error',cases)
R.metric('frames',len(frames))
R.check('basis',all((r[4]>0)==bool(r[5])==(r[6]>0) and not r[7] for r in cases))
# Deterministic growth of depth lower bound; no sampled stopping required.
terms=[]
for j in range(19):
    l=F(1,2**j)
    Rj=F(15)-12*l
    nxt=F(15)-6*l
    D=F(15)-3*l
    exponent=2**(j//2)
    log2j=j*(2+log(3,2))-3*exponent
    terms.append([j,str(l),str(Rj),str(15-Rj-l),str(D-nxt-F(5,2)*l),
                  exponent,log2j])
R.save('depth','j width R margin gap exponent log2_shell_bound',terms)
R.check('support',all(F(r[3])>0 and F(r[4])>0 for r in terms))
R.check('depth_tail',all(terms[j+2][-1]<terms[j][-1]-6 for j in range(6,17)))
# Stress the deterministic stop selection. Positive masses at discrete v
# stand for the positive integrand, not a discretized field theory.
# Restriction to the sampled support only. Exact summability is analytical.
def step(d):
    o=np.zeros_like(d);o[d>=1]=1
    k=(d>0)&(d<1)
    o[k]=expit(1/(1-d[k])-1/d[k])
    return o
def tree(profile):
    t=np.linspace(-.5,.5,1201)
    H=[]
    for j in range(12):
        width=2.**(-j); Rj=15-12*width
        h=np.ones_like(t)
        for side in profile:
            h*=2+sum(w*step((Rj+width-np.abs(v-t))/width) for v,w in side)
        H.append(h)
    H=np.array(H)
    # Round off at H_j if the plateau values underflow in b is
    # avoided by multiplying via relative weights.
    assert np.min(H[1:]-H[:-1])>=-1.e-10
    dat=[]; recovered=np.zeros_like(t)
    def walk(j,center,alpha):
        width=2.**(-j)
        good=alpha>0
        if not good.any():return
        m=np.min(H[j,good]); b=np.max(H[j+1,good])
        accept=(b<=m**2)
        dat.append([j,center,good.sum(),float(np.log2(m)),2*2**(j//2),
                    float(np.log2(b)-2*np.log2(m)),int(accept)])
        if accept:
            recovered[good]+=((alpha[good]/H[j,good]**4)*H[j,good]**4)
        else:
            centers=[center+s*width*2/3 for s in [-1,0,1]]
            offs=np.array([2*(t-c)/width for c in centers])
            pieces=step(1-np.abs(offs)); den=pieces.sum(axis=0)
            assert np.min(den[good])>0
            for cc,part in zip(centers,pieces):
                walk(j+1,cc,alpha*part/np.where(good,den,1))
    walk(0,0.,np.ones_like(t))
    return dat,float(np.max(abs(recovered-1)))
st=[];gaps=[]
for z in range(18):
    if z<7:
        weights=[2.**q for q in (4,12,30,68,149,222)[:z]]
        left=[(15-15*2.**(-j-1),w) for j,w in enumerate(weights)]
        right=[]
    else:
        left=list(zip(R.rng.uniform(2.,15.,9),2.**R.rng.uniform(0.,65.,9)))
        right=list(zip(R.rng.uniform(4.,17.,5),2.**R.rng.uniform(0.,32.,5)))
    dat,dif=tree((left,right))
    gaps.append(dif);st.extend([[z,*r] for r in dat])
R.save('tree','profile j center samples log2_m lower excess accepted',st)
R.metric('max_tree_depth',max(r[1] for r in st))
R.metric('tree_max_error',max(gaps))
R.check('tree',min(r[4]-r[5] for r in st)>-1.e-10 and max(gaps)<1.e-14
               and max(r[1] for r in st)>=3)


# G1: Toeplitz matrix local Young inequality with an atom.
# dt=1/q, a=1. Use grid functions with |t|<=1/2, chi=1 on [-2,2].
# For each grid-lag |u|<=1, overlap sum dt>=3.
from scipy.linalg import eigvalsh,block_diag
young=[]
for q in (4,8,16,32):
    for m in (1,2,4):
        for seed in range(5):
            A=R.rng.normal(size=(6,m,m))+1j*R.rng.normal(size=(6,m,m))
            P=[adj(a)@a for a in A]
            atom=[0.,.2,.6,3.,22.][seed]
            K=[sum(np.exp(-e*k/q)*p for e,p in
                   zip([.1,.4,.9,4.,23.],P[:-1]))+int(k==0)*q*atom*P[-1]
               for k in range(4*q+1)]
            # Forms in (1.104) include both integrations. Right includes
            # an extra integral over time and the explicit bound 1/3.
            broad=sum((4*q+1-l)*(1+int(l>0))*M for l,M in enumerate(K))/q**2
            near=sum((1+int(l>0))*K[l]/q for l in range(q+1))
            M=np.block([[K[abs(t-s)]/q for s in range(q+1)]
                         for t in range(q+1)])
            ell=eigvalsh(M,block_diag(*([near]*(q+1))))
            frac=eigvalsh(near,broad/3)[-1]
            young.append([q,m,atom,ell[0],ell[-1],frac])
R.save('young','q size atom min_ratio max_ratio near_to_broad',young)
R.check('young',all(0<=r[-3]<=r[-2]<=1 and 0<r[-1]<=1 for r in young))
R.metric('largest_near_to_broad',max(z[-1] for z in young))
# The sign at the origin: subtracted off-axis e^{-|u|}/|u| is RP away
# from zero. Subtract at zero in time, positive Gaussian test of width r.
# For Gaussian autocorrelation replace it by a triangular one with
# compact support: chi_r(u)=max(0,1-|u|/r). Integral=-2*(1-e^-r)/r-2*E1(r).
from scipy.special import exp1
sign=[]
for j in range(1,39):
    r=2.**(-j)
    x=2*np.expm1(-r)/r-2*exp1(r)
    y=-2*(quad(lambda t: exp(-r*t),0.,1.)[0]+quad(lambda t:exp(-exp(t)),log(r),5.)[0])
    z=2*(1+np.expm1(-r)/r) if r>.001 else 2*fsum((-1)**k*r**(k-1)
        /float(__import__('math').factorial(k)) for k in range(2,14))
    sign.append([j,r,x,y,abs(x-y),z,z+1])
R.save('sign','j r subtracted integrated error positive plus_atom',sign)
R.check('atom',all(z[2]<0 and z[4]<5.e-11 and 0<z[5]<z[6] for z in sign))
# Conditional weighted short-distance loss. G(k) an admissible covariance
# with slow log spectral tail; following curves are comparison functions.
# A toy Hilbert model with H>=|P|, V_n translation, compact tent h.
# Direct Lorentzian cutoff gives E(p)=sqrt(1+p^2). No angular fit.
def tent(u):
    return np.sinc(u/(2*pi))**2
def point(p,j):
    return (1+p*p)/(j+1)+int(j<=abs(p)<j+1)*j**4
def sampled(q,j):
    # A fixed compact tent suffices for this model since its background grows as p^2.
    # Use triangular h (Fourier ~ p^-2), density p^2 integrable after smearing.
    # Lower estimates only use the same unit cell. 
    x,w=roots_legendre(48);p=q+.5*x
    v=np.array([point(z,j) for z in p])
    return w@v/2,w@(tent(p-q)**2*v)/2
def direct(j,b):
    f=lambda s:(1+s*s)*exp(-2*b*sqrt(1+s*s))
    return 2*(quad(f,0.,np.inf,epsabs=1.e-13,epsrel=1.e-13)[0]/(1+j)+
               j**4*quad(lambda u:exp(-2*b*sqrt(1+u*u)),j,j+1)[0])
bands=[]
for j in [1,2,4,8,16,32,64,128,256,512,1024,2048,4096,10000]:
    for b in [.25,.5,1]:
        cell,mult=sampled(j,j)
        # exact majorant on intervals [q,q+1], from q to infinity.
        s=exp(-2*b)
        upper=2*((1/(1-s)+(1+s)/(1-s)**3)/(j+1)+j**4*s**j)
        true=direct(j,b)
        bands.append([j,b,cell,mult,mult/cell,true,upper,true*(j+1)])
R.save('spectral','j b raw_cell smeared_cell ratio damped upper scaled',bands)
R.check('center',all(z[4]>.94 and z[5]<=z[6] for z in bands))
R.check('exponential',all(abs(max(z[-1] for z in bands if z[1]==b and z[0]>=256)-
             min(z[-1] for z in bands if z[1]==b and z[0]>=256))<1.e-12
             for b in [.25,.5,1]))
R.metric('worst_multiplier',min(r[4] for r in bands))
R.done()

