"""Independent checks of the cone proof. One fixed transverse momentum sector.
The mass variable is continuous. Particle number is Wick degree here, not in Theorem P.
"""
from bench import *
from math import pi, sqrt
from itertools import product
from scipy.special import roots_legendre, kv
from scipy.integrate import quad_vec
R=Run('N4-cone',614409)
def nodes(N,low,high):
    x,w=roots_legendre(N)
    return low+(high-low)*(1+x)/2,w*(high-low)/2
def spectrum(nt=40,nm=10):
    s,w=nodes(nm,4.,5.)
    m=np.sqrt(np.r_[1,s]+.25);u=np.r_[1.,.4*w]
    # Shifts in the active plane only. One fixed transverse momentum of norm .5.
    v,q=nodes(nt,0,6.5)
    theta=np.r_[-v,v];nw=np.r_[q,q]/(4*pi)
    return tuple(t.ravel() for t in (m[:,None]*np.cosh(theta),
        m[:,None]*np.sinh(theta),u[:,None]*nw))
def comp(L,z,a,n,N=156,M=8):
    E,P,w=spectrum(N,M)
    u=np.exp(-2*L*E)*w
    v=np.exp(-sqrt(2.)*L*(E-1j*P))*w
    def linear(x,d):
        if n==1:return np.sum(x/(a+d))
        return 2*sum(np.sum(x[k:k+64,None]*x[None,:]/(a+d[k:k+64,None]+d[None,:]))
                     for k in range(0,len(x),64))
    x=linear(u,E-1j*z*P)
    y=linear(v,((1+z)*E-1j*(1-z)*P)/sqrt(2.))
    return x,y
data=[]
for n in [1,2]:
    for j,z in enumerate([-.76,-.1,0.,.45,.9,.7j,.96j,-.82j,.15+.85j,-.2+.9j]):
        x,y=comp(1.,z,.4,n)
        X,Y=comp(1.,z,.4,n,88,6)
        data.append([n,j,z.real,z.imag,x.real,x.imag,y.real,y.imag,abs(y/x-1.),abs(X/x-1.),abs(Y/y-1.)])
R.save('resolvent','degree index rez imz re_t im_t re_diag im_diag relative refine_t refine_diag',data)
R.check('two_charts',R.metric('chart_error',max(t[8] for t in data))<2e-10)
R.check('resolution',R.metric('grid_error',max(max(t[9:]) for t in data))<5e-7)
# Rotation of ordered insertions. Quadratic sector uses two distinct points per vector.
E,P,w=spectrum(306,16)
s,mw=nodes(16,4.,5.)
def cov(t,x):
    return np.sum(w*np.exp(-t*E+1j*x*P))
def green(t,x):
    return np.dot(np.r_[1,.4*mw],kv(0,np.sqrt(np.r_[1,s]+.25)*np.hypot(t,x)))/(2*pi)
c=np.array([[[.43,.91],[.97,1.6]],[[.61,.75],[1.27,.62]],[[1.34,.42],[1.41,.84]],
                [[.59,.26],[.97,1.04]],[[.49,1.16],[.31,.74]]])
def entry(a,b,n,typ):
    def point(u,v):
        t,x=u
        r,y=v
        if typ==0:return cov(t+y,-r-x)
        if typ==1:return cov((t+x+r+y)/sqrt(2),(r-y-t+x)/sqrt(2))
        return green(t+y,-r-x)
    if n==1:return point(a[0],b[0])
    return point(a[0],b[0])*point(a[1],b[1])+point(a[0],b[1])*point(a[1],b[0])
gram=[];err=[];mins=[]
for n in [1,2]:
    blocks=[np.array([[entry(a,b,n,k) for b in c] for a in c]) for k in range(3)]
    U,V,G=blocks
    err.extend([max(abs(z/G-1).max(),abs(z-z.conj().T).max()) for z in (U,V)])
    mins.append(np.linalg.eigvalsh(G)[0])
    for i,j in product(range(5),repeat=2):
        gram.append([n,i,j,U[i,j].real,V[i,j].real,G[i,j]])
R.save('quadrant','degree i j quarter_turn diagonal direct_K0',gram)
R.save('states','i t1 x1 t2 x2',[[i,*a.ravel()] for i,a in enumerate(c)])
R.check('quadrant_rotations',R.metric('angle_error',max(err))<1e-9)
R.check('quadrant_positive',R.metric('min_quadrant',min(mins))>1e-14)
# Gaussian rapidity packets. S is imaginary shift i*pi/2; S* S has Fourier multiplier e^-pi k.
# Both powers tested by continuous Fourier integrals, with no discrete FFT edge convention.
rap=[]
def fourier(packet,z):
    c,b,h=packet
    return np.exp(-h*(z-c)**2+1j*b*(z-c))
def wave(packet,k):
    c,b,h=packet
    return np.sqrt(pi/h)*np.exp(-(k-b)**2/(4*h)-1j*k*c)
for j,packet in enumerate([(.2,.8,.7),(-.8,-.6,.3),(1.2,1.4,1.1)]):
    for y in [-.8,-.25,0.,.33,.61]:
        t=np.linspace(-2,2,23)
        def f(k):
            return wave(packet,k)*np.exp(1j*k*t)/(2*pi)
        a=quad_vec(lambda k:f(k)*np.exp(-pi*k/2),-22,22,epsabs=1e-12,epsrel=1e-12)[0]
        b=quad_vec(lambda k:f(k)*np.exp(-1j*y*pi*k),-22,22,epsabs=1e-12,epsrel=1e-12)[0]
        c=fourier(packet,t+1j*pi/2);d=fourier(packet,t-pi*y)
        H=lambda s:np.cosh(s)
        P0=lambda s:np.sinh(s)
        shift=t-pi*y
        plus=np.max(abs((H(shift)+P0(shift))-np.exp(-pi*y+t)))
        minus=np.max(abs((H(shift)-P0(shift))-np.exp(pi*y-t)))
        rap.append([j,y,max(abs(a-c)),max(abs(b-d)),plus,minus])
R.save('rapidity','case y S_error U_error plus_error minus_error',rap)
R.check('boost_scaling',R.metric('modular_error',max(max(r[2:]) for r in rap))<2e-12)
# e^{-sA} identity at the boundary in (1.4), and spacelike toy spectra.
edge=[]
for sign in (1,-1):
    t=-1j*sign*.38;x=.38
    A=E+sign*P
    u=np.exp(-t*E+1j*x*P)
    v=np.exp(-x*E-1j*t*P)
    edge.append([sign,np.max(abs(u-np.exp(1j*sign*x*A))),np.max(abs(v-np.exp(-x*A)))])
R.save('edges','branch before after',edge)
R.check('graph_boundary',max(max(r[1:]) for r in edge)<5e-13)
# Determine physical cone by a succession of coordinate boosts with a strictly negative energy
# when the input is spacelike. Also verify with exact rational velocities.
from fractions import Fraction as Q
spec=[]
for name,p in [('massive',[Q(1,3)]*3),('lightlike',[Q(3,5),Q(4,5),Q(0)]),
               ('outside',[Q(3,4)]*3),('bad_axis',[Q(5,4),Q(0),Q(0)])]:
    x=[Q(1)]+p
    mass=lambda r:r[0]**2-sum(t*t for t in r[1:])
    s0=mass(x)
    def record(i):
        assert mass(x)==s0
        spec.append([name,i,*map(float,x),str(s0),str(x[0]),int(all(abs(z)<=x[0] for z in x[1:]))])
    record(0)
    # cosh,sinh from q=tanh(rapidity/2). For the outside example
    # (q1,q2,q3)=(1/2,1/2,1/2) suffices.
    for j in range(1,4):
        q=Q(1,2) if name!='bad_axis' else Q(3,5)
        C=(1+q*q)/(1-q*q);D=2*q/(1-q*q)
        x[0],x[j]=C*x[0]-D*x[j],C*x[j]-D*x[0]
        record(j)
R.save('boost','model step H p1 p2 p3 invariant exact_H passes_box',spec)
R.check('spacelike_countertest',all((r[2]<0)==(r[0] in ('outside','bad_axis')) for r in spec if r[1]==3))
R.check('box_insufficient',all(r[-1] for r in spec if r[1]==0 and r[0]=='outside'))
# An unphysical spectral atom with |p|>E has a pole inside the common complex disk.
cut=[]
for momentum in (0.,.5,1.,1.1,1.5,2.,4.):
    for a in (.05,.4):
        if not momentum:continue
        cut.append([momentum,a,-(1+a)/momentum,int(1+a<momentum)])
R.save('obstruction','p a imaginary_pole inside_disk',cut)
R.check('interior_pole',all((abs(t[2])<1)==bool(t[3]) for t in cut))
R.done()

