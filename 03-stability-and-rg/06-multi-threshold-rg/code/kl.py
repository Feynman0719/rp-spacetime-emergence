"""Exact mass poles integrated in the Laguerre basis, and real Fourier cross-check."""
from bench import *
from functools import lru_cache
from scipy.special import roots_legendre
MSET=('smooth','critical','mixed','light','flat2','atom')
KEYS='dS hS dD hD dM hM dF hF'.split()
I=np.eye(4);n=(I[0]-I[1])/np.sqrt(2);tau=(I[0]+I[1])/np.sqrt(2)
pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
def exterior(p):return np.stack([p[...,i,None]*I[j]-p[...,j,None]*I[i] for i,j in pairs],axis=-2)
def wedge2(R):return np.array([[R[i,a]*R[j,b]-R[i,b]*R[j,a] for a,b in pairs] for i,j in pairs])
J=wedge2(refl(n))
def tangent(z):return z*tau+np.sqrt(max(0,1-z*z))*I[2]
pa=np.array([[[1.,0],[0,-1]],[[0,1],[1,0]],[[0,-1j],[1j,0]]])
gamma=np.array([np.kron(pa[0],np.eye(2)),*[np.kron(pa[1],x) for x in pa]])
def g(p):return np.einsum('...j,jab->...ab',p,gamma)
def Rferm(p,v,m):
    V=-1j*g(p*np.array([1,v,v,v]))+m[:,None,None]*I
    return np.einsum('ij,ajk->aik',g(n),V)
def RF(p,v):
    X=exterior(p)
    Y=np.einsum('...ij,j,...kj->...ik',X,[1.,1/v**2,1/v**2,1/v**2],X)
    return np.einsum('ij,ajk->aik',J,Y)
@lru_cache(None)
def gauss(m):
    x,w=roots_legendre(m)
    return (1+x)/2,w/2
def spec(name):
    # Atoms, intervals (lo,hi,weight,density type). Polynomial density in interval coordinate x.
    if name=='smooth':return [],[(1.,4.,1.,'beta')]
    if name=='flat2':return [],[(1.,4.,1.,'a2')]
    if name=='mixed':return [(.25,.55)],[(4.,9.,.45,'beta')]
    if name=='atom':return [(1.,1.)],[]
    if name=='light':return light(.08)
    if name=='critical':return [],[]
    raise ValueError(name)
def light(t):return [],[(t*t,2*t*t,.5,'uniform'),(t**4,2*t**4,.5,'uniform')]
def shape(x,typ):
    return 30*x**2*(1-x)**2 if typ=='beta' else 2*x if typ=='a2' else 1.
@lru_cache(None)
def measure(name,m=80):
    x,w=gauss(m)
    if name=='critical':
        t=x/(1-x)
        return t**4,w*(4*np.sin(np.pi/4)/np.pi)/(1-x)**2
    atoms,parts=spec(name)
    l=[np.array([v for v,a in atoms])];u=[np.array([a for v,a in atoms])]
    for lo,hi,a,typ in parts:
        l.append(lo+(hi-lo)*x);u.append(a*w*shape(x,typ))
    return np.concatenate(l),np.concatenate(u)
def spectral_mass(name,lo,hi):
    if name=='critical':return 4*np.sin(np.pi/4)/np.pi*(hi**.25-lo**.25)
    atoms,parts=spec(name)
    ans=sum(a for v,a in atoms if lo<=v<hi)
    for s,t,a,typ in parts:
        x=max(0,(lo-s)/(t-s));z=min(1,(hi-s)/(t-s))
        if z>x:ans+=a*quad(lambda y:shape(y,typ),x,z)[0]
    return ans
def rows(run,tag,D):run.save(tag,' '.join(D[0]),[list(v.values()) for v in D])
def dh(M):
    return np.array([max(0.,-np.linalg.eigvalsh(herm(M))[0]),np.max(abs(np.linalg.eigvalsh((M-adj(M))/(2j))))])
def compress(V,A,N):
    T=np.einsum('ja,aik->jik',V,A)
    B=N*A.shape[-1];ii=np.add.outer(np.arange(N),np.arange(N))
    return T[ii].transpose(0,2,1,3).reshape(B,B)
def poles(l,w,v,z,N=10,tau0=1.,rho=0.,normalize=None):
    # tau0 is Laguerre scale. k has norm 1. rho=d sigma0/d sigma1.
    u=(1+v*v)/2;alpha=(1-v*v)*z/(2*u)
    omega=np.sqrt((l+v*v*(1-z*z+z*z/u))/u)
    Z=omega-1j*alpha
    scale=np.sum(w/(1+l)) if normalize is None else normalize
    c=w/(2*u*omega*scale)
    V=2*tau0*c/(Z+tau0)**2*((tau0-Z)/(tau0+Z))[None,:]**np.arange(2*N-1)[:,None]
    p=tangent(z)+(-alpha-1j*omega[:,None])*n
    A=Rferm(p.conj(),v,rho*np.sqrt(l));B=Rferm(p,v,rho*np.sqrt(l))
    return (compress(V,np.ones((len(l),1,1)),N),
        compress(V.conj(),A,N),-compress(V,B,N),compress(V,RF(p,v),N))
def both(M):return np.concatenate([dh(X) for X in M])
def vals(name,v,z,N=10,m=80,rho=0.):return both(poles(*measure(name,m),v,z,N=N,rho=rho))
@lru_cache(None)
def angle(order,N):
    x,w=gauss(order);theta=np.pi*(1-x**4)
    q=1/np.tan(np.pi*x**4/2)
    q=np.r_[q,-q];theta=np.r_[theta,-theta]
    V=np.exp(-1j*np.arange(1,2*N)[:,None]*theta)*np.tile(2*x**3*w,2)
    return q,V
def realaxis(name,v,z,N=10,order=208,rho=0.):
    q,V=angle(order,N)
    p=q[:,None]*n+tangent(z)
    Q=p[:,0]**2+v*v*np.sum(p[:,1:]**2,axis=1)
    if name=='critical':
        assert rho==0
        B=Q**(-.75);C=B*0
    else:
        l,w=measure(name,125)
        w=w/np.sum(w/(1+l))
        B=np.sum(w/(Q[:,None]+l),axis=1)
        C=rho*np.sum(w*np.sqrt(l)/(Q[:,None]+l),axis=1)
    V=V*B[None,:];F=Rferm(p,v,C/B)
    return (compress(V,np.ones((len(q),1,1)),N),compress(V.conj(),F,N),-compress(V,F,N),compress(V,RF(p,v),N))
def peak(name,v,grid=(0.,.5,.85,1.),**kw):return np.max([vals(name,v,z,**kw) for z in grid],axis=0)

