"""Independent check of the recut (1.165)-(1.166) and the low RP count.
Use the Gaussian continuous KL covariance (p^2)^(-1/2), the massless 5D
free kernel restricted to a 4D plane up to a normalization. In radial units
the two-point kernel is |x|^-3. All insertions are at distinct points.
"""
from bench import *
from math import sqrt,pi,exp,cosh,sinh
from scipy.special import jve
from fractions import Fraction as F
from itertools import product
import cmath
R=Run('N4-finite',274318)
def rot(x,z):
    t,b,u,v=x; c=cmath.cos(z);s=cmath.sin(z)
    return np.array([c*t-s*b,c*b+s*t,u,v],dtype=complex)
def ref(x):
    return x*np.array([-1.,1.,1.,1.])
def raw(Y):
    return sum((np.sum((Y[0]-Y[i])**2)*np.sum((Y[j]-Y[k])**2))**(-1.5)
               for i,j,k in ((1,2,3),(2,1,3),(3,1,2)))
def spectral(r,d):
    # Normal d=0 for one column, d=1 between columns.
    # Average exp(i p.radial) over S^3; jve removes exp(|Im z|).
    a=r[d] if r[d].real>=0 else -r[d]
    y=np.delete(r,d)
    b=cmath.sqrt(sum(z*z for z in y))
    gap=a.real-sqrt(sum(z.imag**2 for z in y))
    assert gap>0
    def val(k):
        z=b*k
        if abs(z)<1e-6:
            return .5*k*k*cmath.exp(-a*k)*(1-z*z/8)
        return k*k*cmath.exp(-a*k+abs(z.imag))*jve(1,z)/z
    z=complex(*[quad(lambda t:f(val(t)),0.,np.inf,epsabs=1.e-12,epsrel=8.e-12,
                           limit=500)[0] for f in [np.real,np.imag]])
    return z,gap
def gram(S):
    return np.array([[raw([ref(np.asarray(x).conj()) for x in a]+list(map(np.asarray,b))) for b in S] for a in S])
pl=[];data=[];path=[];state=[]
for j in range(7):
    S=[]
    for i in range(5):
        a1,a2=R.rng.uniform(.3,.78,2)
        b1,b2=R.rng.uniform(-1.15,-.7),R.rng.uniform(.45,1.1)
        xi=R.rng.normal(0,.15,(2,2))
        S.append([(a1,b1,*xi[0]),(a2,b2,*xi[1])])
        state.append([j,i,*S[-1][0],*S[-1][1]])
    for y in [0.,.25,.6,.85]:
        T=[[rot(x,1j*y) for x in a] for a in S]
        K=gram(T);real=gram(S)
        v=1./np.sqrt(np.diag(K).real)
        M=v[:,None]*K*v[None,:]
        pl.append([j,y,err(K,real),err(M,adj(M)),float(np.linalg.eigvalsh(herm(M))[0])])
        for i,a in enumerate(S[:2]):
            # independent complex offsets in both variables of (1.165)
            for ii,(z,w) in enumerate([(-1j*y,1j*y),(-1j*y+.011+.017j,1j*y-.005+.023j)]):
                Y=[ref(rot(t,z)) for t in a]+[rot(t,w) for t in a]
                G=0j; gmin=1.e9
                for l,p,q in ((1,2,3),(2,1,3),(3,1,2)):
                    C,d=spectral(Y[0]-Y[l],int(l!=2))
                    D,e=spectral(Y[p]-Y[q],int(l!=2))
                    G+=C*D;gmin=min(d,e,gmin)
                x=raw(Y)
                data.append([j,i,y,ii,x.real,x.imag,G.real,G.imag,gmin,abs(G-x)/abs(x)])
    for y in [0.,1.,2.,4.,12.,25.,50.,100.]:
        # exact positive margin in relative coordinates without cancellation
        a1,b1=S[0][0][:2];a2,b2=S[0][1][:2]
        A=min(a1,a2);B=b2-b1
        path.append([j,y,A,B,A*exp(-abs(y)),B*exp(-abs(y)),A*(cosh(y)-sinh(y)),B*(cosh(y)-sinh(y))])
R.save('points','batch pair a1 b1 u1 v1 a2 b2 u2 v2',state)
R.save('columns','batch pair y asymmetric raw_re raw_im recut_re recut_im gap error',data)
R.save('gram','batch y rotation_error hermitian_error min',pl)
R.save('paths','batch y a b inner outer direct_inner direct_outer',path)
ez=R.metric('max_error',max(row[-1] for row in data))
R.metric('min_gap',min(row[-2] for row in data))
R.metric('min_gram',min(row[-1] for row in pl))
R.check('two_cuts',ez<3e-10)
R.check('positive',all(max(row[2:4])<2.e-13 and row[-1]>0 for row in pl))
R.check('continued_margin',all(min(row[4:6])>0 for row in path) and any(row[-1]==0 for row in path))
# Count factor degrees and verify the elementary B4 involutions exactly.
cases=[]
for p,q in [(1,F(5,4)),(3,F(4,1))]:
    power=q/2-p+F(1,4)
    cases.append([p,str(q),str(power),1+4*p,2+8*p])
R.save('count','p q exponent rp moments',cases)
R.check('degree',cases==[[1,'5/4','-1/8',5,10],[3,'4','-3/4',13,26]])
vec=[]
for x in product(range(-2,3),repeat=4):
    t,u,v,z=x
    nminus=(u,t,v,z)
    nplus=(-u,-t,v,z)
    a=(nminus[0]-nminus[1],nminus[0]+nminus[1])
    b=(nplus[0]-nplus[1],nplus[0]+nplus[1])
    flip=lambda w:(-w[0],w[1],*w[2:])
    swap=lambda w:(w[1],w[0],*w[2:])
    direct=flip(swap(flip(x))) # flip 0, swap 0 and 1, flip 0 again
    vec.append([*x,*a,*b,int(nplus==direct and
        a==(u-t,t+u) and b==(t-u,-t-u) and a[1]-a[0]==2*t)])
R.save('coordinates','t u v z mm mp pm pp good',vec)
R.check('geometry',all(r[-1]==1 for r in vec))
R.done()

