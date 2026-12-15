"""Four-dimensional radial Green functions and derivative-vertex quadratures.
m=Z=1, sigma(d lambda)=w 1_[4,5] d lambda. No angular or momentum lattice.
X=D f_nu, Y=f_0. A=G or C. tau is a longitudinal coordinate, v a transverse radius.
"""
from bench import *
from functools import lru_cache
from math import pi,comb
from scipy.special import roots_legendre, roots_chebyu, iv, kv
from scipy.integrate import cumulative_simpson as cums
from scipy.interpolate import CubicSpline
from itertools import product
w0=.4
b0=.7
bnoise=.25
k0=.02
def mesh(knots,N):
    x,w=roots_legendre(N)
    p=[(x*(b-a)/2+(b+a)/2, w*(b-a)/2) for a,b in zip(knots,knots[1:]) if b>a]
    return tuple(np.concatenate(row) for row in zip(*p))
def bump(r,b,nu=0.):
    x=r/b; u=x**2
    a=np.where(u<1,1/np.maximum(1-u,1e-14),0.)
    c=np.where(u<1,np.exp(1-a),0.)
    return c*np.cos(nu*x),-c*(2*x*a**2*np.cos(nu*x)+nu*np.sin(nu*x))/b
def form(r,w,f,m):
    return (4*pi*pi/m)*np.einsum('i,ji->j',r*r*w*f,iv(1,m[:,None]*r))
def G(m,R): return m*kv(1,m*R)/(4*pi**2*R)
def Gp(m,R):return -m**2*kv(2,m*R)/(4*pi**2*R)
class Field:
    def __init__(self,b=b0,nu=0.,nm=24,nr=4096,w=w0,end=5.):
        self.b,self.nu,self.w=b,nu,w
        lam,W=mesh([4,end],nm)
        self.l=np.r_[1.,lam];self.m=m=np.sqrt(self.l)
        self.q=np.r_[1.,W*w]
        self.d=1-self.l
        t,u=mesh([0,.7*b,.93*b,b],90)
        self.f=form(t,u,bump(t,b,nu)[0],m);self.g=form(t,u,bump(t,b)[0],m)
        self.nrm=np.stack([self.d*self.f,self.g])
        # inverse of -Delta+lambda in d=4. Bessel Wronskian gives unit coefficient.
        r=np.linspace(0,b,nr+1);s=r[1:]
        f,df=bump(r,b,nu);g,dg=bump(r,b)
        y=np.stack([f,g])
        a=m[:,None]*s; I=iv(1,a);K=kv(1,a)
        Ia=iv(2,a)*m[:,None];Ka=-kv(2,a)*m[:,None]
        T=np.zeros((2,len(m),len(r)))
        T[:,:,1:]=s*s*y[:,None,1:]*I
        Q=cums(T,x=r,axis=-1,initial=0)
        T[:,:,1:]=s*s*y[:,None,1:]*K
        V=cums(T[:,:,::-1],x=-r[::-1],axis=-1,initial=0)[:,:,::-1]
        h=np.zeros_like(T);dh=np.zeros_like(T)
        h[:,:,1:]=(Q[:,:,1:]*K+V[:,:,1:]*I)/s
        h[:,:,0]=V[:,:,0]*m/2
        dh[:,:,1:]=(Q[:,:,1:]*Ka+V[:,:,1:]*Ia)/s
        D=np.stack([self.d,np.ones_like(m)])
        self.res=float(np.max(abs(Q[:,:,-1]*(4*pi**2/m)-[self.f,self.g])))
        # columns indexed by: pole Df, pole f_0, continuum+pole Df, continuum+pole f_0
        data=[]
        for yy,ff in [(h,f),(dh,df)]:
            p=np.stack([ff,yy[1,0]])
            z=np.einsum('ij,ijk->ik',D*self.q,yy)
            z[0]+=self.q.sum()*ff
            data.append(np.vstack([p,z]))
        # match exterior derivative to relative accuracy even at R=120
        ext=np.unique(np.r_[np.linspace(b,b+2,2001),np.arange(b+2,170,.006)])
        R=ext[1:,None]
        vec=np.vstack((0*m,self.g*(self.l==1),self.d*self.f*self.q,self.g*self.q))
        self.half=np.array([0.,1.,2.,1.])
        spl=[]
        for a,i in zip(data,[G,Gp]):
            val=np.einsum('ij,kj->ki',vec,i(m,R))
            F=np.hstack([a,val.T]);z=np.r_[r,ext[1:]]
            spl.append(CubicSpline(z,F*np.exp(self.half[:,None]*z),axis=1))
        self.H,self.P=spl
        self.u0=self.variance(r,y,h,dh,df)
    def variance(self,r,y,h,dh,df):
        f,g=y
        Hx=np.einsum('j,ji->i',self.q*self.d,h[0])+np.sum(self.q)*f
        p=np.einsum('j,ji->i',self.q*self.d,dh[0])+np.sum(self.q)*df
        Hy=np.einsum('j,ji->i',self.q,h[1])
        zz=np.array([f*Hx+df*p,g*Hx,g*Hy])
        a,b,c=cums(zz*2*pi*pi*r**3,x=r,axis=-1,initial=0)[:,-1]
        return np.array([[a,b],[b,c]])
    def pot(self,r,deriv=True):
        r=np.asarray(r)
        F=(self.P if deriv else self.H)(r)
        F*=np.exp(-self.half.reshape((-1,)+(1,)*r.ndim)*r)
        F[0]=bump(r,self.b,self.nu)[int(deriv)]
        return F
    def cross(self,R):
        if R<2*self.b-1e-12:raise ValueError('overlapping balls')
        return np.einsum('in,jn,n->ij',self.nrm,self.nrm,self.q*G(self.m,R))
def geometry(R,b,N,tail=20):
    # Midplane split. Integrate left half and its reflection; no subtraction near t=R/2.
    d=R/2
    cuts=[0,.38*b,.72*b,.92*b,b,b+.35,b+1.5,b+4,b+8,b+14,b+tail]
    xp=[v for v in cuts if v<d]+[d]
    if d>b+tail:xp=cuts+[d]
    t,u=mesh([-v for v in cuts[:0:-1]]+xp,N)
    v,z=mesh([0,.38*b,.72*b,.92*b,b,b+.4,b+1.5,b+4,b+8,b+tail],N)
    T,V=np.meshgrid(t,v,indexing='ij')
    W=4*pi*V**2*u[:,None]*z
    return T.ravel(),V.ravel(),W.ravel()
@lru_cache(None)
def apoly(j,k,kind):
    # S^2 in the 3-space tangent to a B4 reflection; <w_mu^{2l}>=(1-n_mu^2)^l/(2l+1).
    assert (j+k)%2==0
    n2=[1.,0.,0.,0.] if kind==0 else [.5,.5,0.,0.]
    a=[]
    for i,l in product(range(j+1),range(k+1)):
        h=i+l
        if h%2:continue
        z=comb(j,i)*comb(k,l)*sum(u**((j+k-h)//2)*(1-u)**(h//2) for u in n2)/(h+1)
        if z:a.append((j-i,k-l,h//2,z))
    return a
def ang(t,v,R,j,k,kind):
    return sum(z*t**a*(t-R)**b*(v*v)**h for a,b,h,z in apoly(j,k,kind))
def integral(fld,R,N=22,tail=20,gram=False,classes=(0,1)):
    # coefficients T[i,j,k,l] for X^i Y^j vs X^k Y^l. Only mixed blocks.
    t,v,W=geometry(R,fld.b,N,tail)
    x=np.hypot(t,v);y=np.hypot(t-R,v)
    L=fld.pot(x)/x; H=fld.pot(y)/y
    out={(side,kind):{} for side in [0,1] for kind in classes}
    pairs=[(1,3),(2,2),(3,3)] if not gram else [(j,k) for j in range(1,5) for k in range(j,5) if (j+k)%2==0 and j+k>=4]
    for j,k in pairs:
        if gram: terms=[(a,j-a,b,k-b) for a in range(j+1) for b in range(k+1) if j!=k or a<=b]
        else:terms=([(1,0,0,3),(0,1,0,3)] if j==1 else [(0,j,0,k)]+([(2,0,2,0),(2,0,0,2)] if j==2 else []))
        for kind in classes:
            A=W*ang(t,v,R,j,k,kind)
            B=A if j==k else W*ang(t,v,R,k,j,kind)
            for side in (0,1):
                p,q=L[2*side:2*side+2]
                u,z=H[2*side:2*side+2]
                for a,b,c,d in terms:
                    val=np.sum(A*p**a*q**b*u**c*z**d+B*p**c*q**d*u**a*z**b)
                    out[side,kind][a,b,c,d]=out[side,kind][c,d,a,b]=val
    return out
def ordinary(fld,N=44):
    r,w=mesh([0,.5*fld.b,.8*fld.b,fld.b,1.,2.,4.,10.,24.],N)
    H=fld.pot(r)
    out=[{},{}]
    for s in (0,1):
        u,v=H[2*s:2*s+2]
        for n in (4,6,8):
            z=4
            for i in range(2,n+1,2):z*= (i-1)/(i+2)
            for i in range(n+1):out[s][i,n-i]=2*pi*pi*z*np.sum(w*r**3*u**i*v**(n-i))
    return out
def pole_parts(fld,R,kind,N=90):
    # divergence of sum (partial G*g)^3 and independent polar coordinates
    r,w=mesh([0,.72*fld.b,.92*fld.b,fld.b],N)
    c,z=roots_chebyu(N)
    V=4*pi*r[:,None]**3*w[:,None]*z
    f,df=bump(r[:,None],fld.b,fld.nu)
    r=r[:,None]
    t=r*c;v=r*np.sqrt(1-c*c)
    y=np.hypot(t-R,v);h=fld.g[0]*G(1.,y);p=fld.g[0]*Gp(1.,y)
    A=ang(t,v,R,0,4,kind)/y**4
    T=-np.sum(3*V*f*p**2*(A*h+(1-4*A)*p/y))
    S=np.sum(V*(df*p/(r*y))**2*ang(t,v,R,2,2,kind))
    return T,S
def moments(F,mode,k,beta=bnoise,degree=4):
    # Entries of Appell polynomials, i.e. exp(t.phi)/E exp(t.phi).
    # F=(cross 2x2,T) with T indexed by exponents on two sides. 1=law,0=formal.
    from math import factorial
    from functools import lru_cache
    K,T=F
    basis=[(j,d-j) for d in range(degree+1) for j in range(d+1)]
    @lru_cache(None)
    def mixed(e):
        n=sum(e)
        if n==0:return 1.
        if n%2 or sum(e[:2])*sum(e[2:])==0:return 0.
        a=next(i for i,v in enumerate(e) if v)
        res=0.
        for v in product(*(range(u+1) for u in e)):
            t=sum(v)
            if not v[a] or not sum(v[:2])*sum(v[2:]) or t%2 or (t>4 and not mode):continue
            z=1
            for i in range(4):z*=comb(e[i]-(i==a),v[i]-(i==a))
            if t==2:h=K[v[1],v[3]]
            else:h=T[v]*k*(k/beta)**((t-4)//2)
            if h:res+=z*h*mixed(tuple(g-l for g,l in zip(e,v)))
        return res
    A=np.array([[mixed(v+u) for u in basis] for v in basis])
    assert err(A,A.T)<1e-10
    return herm(A),basis
def usual(fld,V,mode,k,beta=bnoise):
    T={(a,b,c,d):V[a+c,b+d] for a,b,c,d in product(range(5),repeat=4)
        if a+b<=4 and c+d<=4 and a+b+c+d in [4,6,8]}
    return moments((fld.u0,T),mode,k,beta)[0]
