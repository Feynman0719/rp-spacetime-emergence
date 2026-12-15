"""Euclidean symbols and both signed Hankel kernels. Basis of two-forms 01,02,03,23,31,12."""
from bench import *
from itertools import combinations
def mm(a,*args):
    for b in args:a=np.einsum('...ij,...jk->...ik',a,b,optimize=False)
    return a
def tr(a):return a.swapaxes(-1,-2)
def da(a):return tr(a).conj()
def mv(a,b):return np.einsum('...ij,...j->...i',a,b)
def dot(a,b):return np.sum(a*b,axis=-1)
def ot(a,b):return a[..., :,None]*b[...,None,:]
def lin(p,G):return np.einsum('...i,ijk->...jk',p,G)
def lift(x):return np.asarray(x)[...,None,None]
def blocks(a,b,c,d):return np.concatenate([np.concatenate([a,b],-1),np.concatenate([c,d],-1)],-2)
def cross(x):
    i,j,k=np.eye(3)
    return lin(x,np.array([np.cross(i,np.eye(3)).T,np.cross(j,np.eye(3)).T,np.cross(k,np.eye(3)).T]))
I=np.eye(4);I3=np.eye(3);I2=np.eye(2)
pa=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1.,-1.])])
G=np.array([np.kron(pa[2],I2)]+[np.kron(pa[0],s) for s in pa])
Sig=np.array([np.kron(I2,s) for s in pa])
Weyl=np.array([I2,*list(1j*pa)])
n=unit(I[0]-I[1]);t=unit(I[0]+I[1])
pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
def wedge(p):return np.stack([p[...,i,None]*I[j]-p[...,j,None]*I[i] for i,j in pairs],axis=-2)
def exterior(M):return np.array([[M[i,k]*M[j,l]-M[i,l]*M[j,k] for k,l in pairs] for i,j in pairs])
R=refl(n)
J2=exterior(R)
def gam(kind,p):return lin(p,Weyl if kind=='W' else G)
def exch(kind,n):
    if kind in ('D','W','Hel','Shear'):return gam(kind,n)
    return refl(n) if kind in ('A','LA') else exterior(refl(n))
def ferm(kind):return kind in ('D','W','Hel','Shear')
def Lmat(kind,e):
    if kind=='Shear':return I+e*np.array([[0,0,.3,0],[0,1,0,.1],[.3,0,-.2,0],[0,.1,0,.7]])
    return np.diag([1,1+e,1+e,1+e])
def mass(kind):return 0 if kind in ('W','Max') else 1
def scale(kind,e,k):
    if kind in ('LA','LF','Hel'):return 1. # reference at e=0, masses set to 1
    L=Lmat(kind,e)
    if kind=='W':
        a=L@n;w=L@k
        return 1/norm(w-a*(w@a)/(a@a))
    if ferm(kind):return 1.
    u=np.linalg.eigvalsh(mm(L.T,L))
    return 1/u[0] if kind=='A' else 1/(u[0]*u[1])
def proper(kind,p,Ai):
    if kind=='A':return Ai+ot(p,p)
    D=wedge(p)
    return mm(D,Ai,tr(D))
def helD(p,e):
    k=p[...,1:]
    return (1j*lift(p[...,0])*G[0]+(1-e/2)*(I+1j*lin(k,G[1:]))+e/2*mm(G[0],lin(k,Sig)))
CJ=1j*np.kron(np.array([[0,1.],[-1.,0]]),I3)
# physical ordering q, B, pi, div pi. The local perturbation has a constant energy form.
Z=-np.eye(10)
for i,j,s in [(0,5,1),(1,8,1),(2,3,-1),(2,7,-1),(2,9,-1),(3,7,-1),(3,9,-1),(4,6,1),(7,9,-1)]:
    Z[i,j]=Z[j,i]=s
E=np.zeros((10,10),complex)  # to A0,A_i,F_0i,B_i
E[0,9]=1j;E[1:4,:3]=I3;E[4:7,6:9]=-1j*I3;E[7:10,3:6]=I3
Contact=np.diag([1.,0,0,0,1,1,1,0,0,0])
def embedding(k):
    unit3=I3+lift(k[...,0])*0
    u=np.concatenate((unit3,1j*cross(k)),axis=-2)
    v=np.concatenate((unit3,1j*k[...,None,:]),axis=-2)
    return blocks(u,u*0,v*0,v)
def dyn(k,e):
    a=1-e
    z=ot(k,k);R=I3+z;S=lift(1+dot(k,k))*I3-z
    T=1j*e*(ot(k,I3[1])-ot(I3[1],k))
    B=-e*mm(R,cross(I3[0]))-1j*e*lift(k[...,2])*I3
    Bd=e*mm(cross(I3[0]),R)+1j*e*lift(k[...,2])*I3
    return mm(blocks(a*R+T,B,Bd,a*S+T),CJ)
def local(p,e,viaZ=False):
    k=p[...,1:];U=embedding(k);V=tr(embedding(-k))
    X=mm(np.linalg.inv(dyn(k,0 if viaZ else e)+1j*lift(p[...,0])*np.eye(6)),CJ)
    B=mm(U,X,V)
    if viaZ:B=mm(np.linalg.inv(np.eye(10)+e*mm(B,Z)),B)
    return B
def lam(p,e,viaZ=False):
    return mm(E,local(p,e,viaZ),E.T)+Contact
def sym(kind,p,e,viaZ=False):
    if kind=='Hel':return np.linalg.inv(helD(p,e))
    if kind in ('LA','LF'):
        B=lam(p,e,viaZ)
        return B[...,:4,:4] if kind=='LA' else B[...,4:,4:]
    L=Lmat(kind,e);y=mv(L,p)
    den=lift(mass(kind)+dot(y,y))
    if ferm(kind):
        return (mass(kind)*I2-1j*lin(y,da(Weyl)))/den if kind=='W' else (I-1j*lin(y,G))/den
    return proper(kind,p,np.linalg.inv(mm(L.T,L)))/den
def dh(T):
    H=(T+adj(T))/2;K=(T-adj(T))/(2j)
    return np.array([max(0.,-np.linalg.eigvalsh(H)[0]),max(abs(np.linalg.eigvalsh(K)))])
def hankel(co,N):
    D=co.shape[-1]
    return co[1+np.add.outer(np.arange(N),np.arange(N))].transpose(0,2,1,3).reshape(N*D,N*D)
def fftH(kind,e,k,N=8,points=256,U=None,viaZ=False):
    w=np.sqrt(mass(kind)+k@k)
    if U is None:U=exch(kind,n)
    # midpoints avoid the Cayley point q=infinity
    ang=(np.arange(points)+.5)*2*np.pi/points
    q=w*np.tan(ang/2)
    a=mm(U,sym(kind,q[:,None]*n+k,e,viaZ))/scale(kind,e,k)
    fft=np.fft.fft(a,axis=0)/points
    res=[]
    for sg in ([1,-1] if ferm(kind) else [-1]):
        ids=-sg*np.arange(2*N)
        c=fft[ids]*lift(np.exp(-1j*np.pi*ids/points))
        res.append(hankel(c,N)*(sg if ferm(kind) else 1))
    return res
def scores(Ts):return np.hstack([dh(T) for T in Ts])
def contourH(kind,e,k,N=8,P=72,U=None):
    # Sum all enclosed residues by a circular contour in q, not using real-axis FFT.
    w=np.sqrt(mass(kind)+k@k)
    if U is None:U=exch(kind,n)
    out=[]
    for sg in ([1,-1] if ferm(kind) else [-1]):
        dq=.55*w*np.exp(2j*np.pi*np.arange(P)/P)
        q=sg*1j*w+dq
        b=mm(U,sym(kind,q[:,None]*n+k,e,True))/scale(kind,e,k)
        z=-sg*1j*q
        v=(w-z)/(w+z)
        weight=1j*sg*dq*2*w/(w+z)**2
        a=np.einsum("pj,pab->jab",weight[:,None]*v[:,None]**np.arange(2*N-1),b)/P
        c=np.concatenate([a[:1]*0,a])
        out.append(hankel(c,N)*(sg if ferm(kind) else 1))
    return out
