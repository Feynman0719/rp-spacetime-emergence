"""One massless four-component Dirac field, t=log(Lambda/mu), s=int y dt."""
from bench import *
from functools import lru_cache
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre
Y0=.02
def wt(r):return 2*(3*r**2-1)/(1+r)**2
def ws(r):return 2*(1+r*r)*(r+2)/(3*r*(1+r)**2)
def H(r):return 2*(r*r-1)/(3*r)
def G(r):return 4*(4*r*r+3*r+1)/(3*(1+r)**2)+2*(r+1)/3
def C(r):return (2/3)*(r+1/r)
def limit(r0):return np.exp(quad(lambda r:2*(1+r)/(3*r*G(r)),1,r0,epsabs=2.e-14)[0])
def rows(run,name,data):run.save(name,' '.join(data[0]),[list(x.values()) for x in data])
class Flow:
    def __init__(self,eps,r0,stop=3.2):
        def rhs(s,X):
            A,l,y,t,z,w=X;r=1+(r0-1)*np.exp(A)
            return [-G(r),H(r),eps-C(r)*y,1/y,-4/(3*r),-wt(r)]
        self.eps=eps;self.r0=r0;self.stop=stop;self.cinf=limit(r0)
        self.sol=solve_ivp(rhs,[0,stop],[0,0,Y0,0,0,0],rtol=5e-13,atol=1.e-15,method='DOP853',dense_output=True)
        assert self.sol.success
    def point(self,s):
        A,l,y,t,z,w=self.sol.sol(s)
        gap=(self.r0-1)*np.exp(A);r=1+gap;c=np.exp(l)
        return dict(eps=self.eps,r0=self.r0,s=s,t=t,log10mu=-t/np.log(10),r=r,gap=gap,
            cA=c,v=c*r,common=c*np.sqrt(r),cinf=self.cinf,y=y,e=np.sqrt(8*np.pi**2*y*c),
            Z_A=np.exp(z),Z_psi0=np.exp(w+s),Z_psi1=np.exp(w),Z_psi3=np.exp(w-2*s),
            eta_A=4*y/(3*r),eta_psi0=y*(wt(r)-1),eta_psi1=y*wt(r),eta_psi3=y*(wt(r)+2),
            metric=abs(1/r**2-1)/2)
    def at(self,t):
        return self.point(brentq(lambda s:self.sol.sol(s)[3]-t,0,self.stop,xtol=1e-15))
I=np.eye(4);n=(I[0]-I[1])/np.sqrt(2);tau=(I[0]+I[1])/np.sqrt(2)
pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
def exterior(p):
    return np.stack([p[...,i,None]*I[j]-p[...,j,None]*I[i] for i,j in pairs],axis=-2)
def closed(p):
    # Bianchi map to ordered triples
    out=[]
    for i,j,k in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
        row=np.zeros(6)
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            if (b,c) in pairs:row[pairs.index((b,c))]=p[a]
            else:row[pairs.index((c,b))]=-p[a]
        out.append(row)
    return np.array(out)
def wedge2(R):
    return np.array([[R[i,a]*R[j,b]-R[i,b]*R[j,a] for a,b in pairs] for i,j in pairs])
J=wedge2(refl(n))
def tangent(z):return z*tau+np.sqrt(max(0,1-z*z))*I[2]
def maxwell(p,v2):
    L=exterior(p)
    return np.einsum('...ji,j,...jk->...ik',L,np.array([1.]*3+[v2]*3),L)
def Q(p,v2):return p[...,0]**2+v2*np.sum(p[...,1:]**2,axis=-1)
def photon(p,u2,xi=1):
    A=Q(p,u2)[...,None,None]
    return np.diag([u2,1.,1.,1.])/A+(xi-1)*u2*p[...,None,:]*p[...,:,None]/A**2
def field(p,D):
    L=exterior(p)
    return np.einsum('...ij,...jk,...lk->...il',L,D,L)
def fforms(p,r,y,xi=1):
    D=photon(p,1/r,xi);a=2*y/(3*r)
    B=Q(p,r);q=Q(p,1.)
    add=a*np.log(B)[...,None,None]*np.einsum('...ij,...jk,...kl->...il',D,maxwell(p,r),D)
    iso=(np.expm1(a*np.log(q))-a*np.log(q))/q
    return field(p,D),field(p,D+add),field(p,D+add+iso[...,None,None]*I)
@lru_cache(None)
def gauss(m):
    x,w=roots_legendre(m)
    return (1+x)/2,w/2
def selfenergy(p,r,y,nx):
    # Feynman part plus exact longitudinal term to first order in y.
    qf=Q(p,r);sp=np.sum(p[:,1:]**2,axis=1);p0=p[:,0]
    P=p*np.array([1,np.sqrt(r),np.sqrt(r),np.sqrt(r)])
    V=P/qf[:,None];x,w=gauss(nx)
    d=x+(1-x)*r*r;w=w*x*d**(-1.5)
    L=p0[:,None]**2*d+r*sp[:,None];log=np.log(L/d)
    T=(3*r*r-1)*np.einsum('ij,j->i',log,w)
    S=(1+r*r)*np.einsum('ij,j->i',log,w/d)
    Z=P*S[:,None];Z[:,0]=p0*T
    delta=2*np.sum(V*Z,axis=1)[:,None]*V-Z/qf[:,None]
    j=np.einsum('ij,j->i',1/L,w)
    A=-p0[:,None]**2*V;A[:,0]=r*sp*V[:,0]
    chi=V*np.log(qf)[:,None]+(r*r-1)*j[:,None]*A
    out={}
    for xi in (0,1,3):
        X=V+y/2*(delta+(xi-1)*chi)
        a=xi*y/2*np.log(qf)
        out[xi]=(V,X,X+V*(np.expm1(a)-a)[:,None])
    return out
def kineticpsi(v,z):
    a=(1+v*v)/2;alpha=(1-v*v)*z/(2*a)
    W=v*np.sqrt(1-z*z+z*z/a);x=alpha*np.sqrt(a)/W
    b=(z*(1-v)-alpha*(1+v))/(2*W)
    m=((1+v)/(2*np.sqrt(a))-1j*b)/(1+1j*x)
    D=max(0.,(x*x+(v-1)**2/(4*a)-b*b)/(1+x*x))
    return (D/(np.sqrt(m.real**2+D)+m.real)/(4*W),(abs(m.imag)+np.sqrt(m.imag**2+D))/(4*W))
def dh(M):
    return np.array([max(0.,-np.linalg.eigvalsh(herm(M))[0]),np.max(abs(np.linalg.eigvalsh((M-adj(M))/(2j))))])
def poleF(u,z):
    a=(1+u*u)/2;al=(1-u*u)*z/(2*a)
    w=u*np.sqrt((1-z*z+z*z/a)/a)
    root=tangent(z)+(-al-1j*w)*n
    A=field(root,np.diag([u*u,1.,1.,1.]))/(4*a*w*w)
    # e^{+i alpha U}; unit vectors, no subtraction of nearly equal numbers
    A=np.einsum('ij,jk->ik',J,A)
    M=np.array([[1/(1-1j*al/w),abs(al)/np.hypot(w,al)],[0,0]])
    return dh(np.kron(M,A))
pa=np.array([[[1.,0],[0,-1]],[[0,1],[1,0]],[[0,-1j],[1j,0]]])
proj=-1j*np.einsum('ij,bjk->bik',(pa[0]-pa[1])/np.sqrt(2),pa)
@lru_cache(None)
def lag(m,N):
    x,w=gauss(m)
    X=x**4
    q=1/np.tan(np.pi*X/2);theta=np.pi*(1-X)
    q=np.r_[q,-q];theta=np.r_[theta,-theta]
    weights=np.tile(w*2*x**3,2)
    V=np.exp(-1j*np.arange(1,2*N)[:,None]*theta)*weights
    return q,V,np.add.outer(np.arange(N),np.arange(N))
def block(x,ind):
    N=len(ind)*x.shape[1]
    return x[ind].transpose(0,2,1,3).reshape(N,N)
def kernels(z,r,y,N=9,m=112,nx=24):
    q,V,ind=lag(m,N);p=q[:,None]*n+tangent(z)
    F=fforms(p,r,y)
    P=selfenergy(p,r,y,nx)
    def ff(X):
        x=np.einsum('ak,kij->aij',V,X)
        return dh(block(np.einsum('ij,kjl->kil',J,x),ind))
    def ferm(X):
        v=np.einsum('ab,bc->ac',V,X[:,:3])
        def M(v):return block(np.einsum('ij,jkl->ikl',v,proj),ind)
        return np.r_[dh(M(v.conj())),dh(-M(v))]
    return np.array([np.r_[ff(F[j]),ferm(P[0][j]),ferm(P[1][j]),ferm(P[3][j])] for j in range(3)])
def peak(r,y,grid=(0,.5,.85,1),**kw):
    return np.max([kernels(z,r,y,**kw) for z in grid],axis=0)
SC=['kin','strict','power']
KEYS='dF hF d0p h0p d0m h0m d1p h1p d1m h1m d3p h3p d3m h3m'.split()

