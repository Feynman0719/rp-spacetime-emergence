"""Yukawa: t=log(Lambda/mu), s=int y dt, r=b/f, y=g_R^2/(8 pi^2 f^3)."""
from bench import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from functools import lru_cache
from scipy.special import roots_legendre
Y0=.02; W0=.16
def wt(r):return 2/(r*(1+r)**2)
def ws(r):return wt(r)*(1+2*r)/3
def vertex(r):return 2/(r*(1+r))
def F(r):return ws(r)-wt(r)
def B(r):return 1+wt(r)+vertex(r)
def C(r):return 2*B(r)+3*F(r)
def G(r):return (1+r)/r+4/(3*(1+r)**2)
def finf(r0):
    return np.exp(quad(lambda r:(4/(3*r*(1+r)**2))/G(r),1,r0,epsabs=2e-14,epsrel=2.e-13)[0])
class Flow:
    def __init__(self,eps,r0,stop=4.4,y0=Y0):
        self.stop=stop;self.eps=eps;self.r0=r0;self.y0=y0
        self.fi=finf(r0)
        def rhs(s,X):
            L,f,y,w,t,z=X
            r=1+(r0-1)*np.exp(L)
            return [-G(r),F(r),eps-C(r)*y,1+(2*B(r)-4)*w-36*w*w/r**3,1/y,-wt(r)]
        self.sol=solve_ivp(rhs,[0,stop],[0,0,y0,W0,0,0],rtol=2e-12,atol=1e-15,method='DOP853',dense_output=True)
        assert self.sol.success
    def point(self,s):
        L,l,y,w,t,z=self.sol.sol(s)
        gap=(self.r0-1)*np.exp(L);r=1+gap
        f=np.exp(l);b=f*r;c=f*np.sqrt(r)
        return dict(eps=self.eps,r0=self.r0,s=s,t=t,log10_mu=-t/np.log(10),r=r,gap=gap,
            vf=f,vb=b,cref=c,cinf=self.fi,y=y,g=np.sqrt(y*8*np.pi**2*f**3),
            g_unit=np.sqrt(y*8*np.pi**2),u=w*y,w=w,logZb=-2*s,logZf=z,Zb=np.exp(-2*s),Zf=np.exp(z),
            eta_b=2*y,eta_f=wt(r)*y,zeta_b=2-2*y,zeta_f=1-wt(r)*y)
    def at(self,t):
        if t==0:return self.point(0.)
        return self.point(brentq(lambda s:self.sol.sol(s)[4]-t,0,self.stop,xtol=1e-15))
def affine(c):
    I=np.eye(4);D=np.diag([1,c,c,c]);I0=np.linalg.inv(D)
    # columns of the action on Sym(4), orthonormal in Frobenius norm
    E=np.array([unit(np.outer(x,y)+np.outer(y,x)) for j,x in enumerate(I) for y in I[j:]])
    M=[]
    for n in directions()['fin']:
        T=np.einsum('ij,jk,kl->il',D,refl(n),I0)
        M.append((np.einsum('ij,bik,kl->bjl',T,E,T)-E).reshape(10,16))
    a=np.linalg.svd(np.hstack(M),compute_uv=False)
    return a[-2],a[-1]
def kinetic(v,z,spin):
    # Exact half-space norm in the massless quadratic truncation. k is a unit tangent.
    a=(1+v*v)/2;b=(1-v*v)/2
    w2=v*v*(1-z*z+z*z/a)
    w=np.sqrt(w2);alpha=b*z/a;x=alpha*np.sqrt(a)/w
    if not spin:
        c=1/(1-1j*x);s2=x*x/(1+x*x);factor=1/(4*w2)
    else:
        cosine=(1+v)/(2*np.sqrt(a))
        ny=(z*(1-v)-alpha*(1+v))/(2*w)
        c=(cosine-1j*ny)/(1+1j*x)
        s2=np.maximum(0.,(x*x+(v-1)**2/(4*a)-ny**2)/(1+x*x))
        factor=1/(2*w)
    d=factor*s2/(2*(np.sqrt(c.real**2+s2)+c.real))
    h=factor*(abs(c.imag)+np.sqrt(c.imag**2+s2))/2
    return d,h
def kinpeak(v,spin):
    z=np.linspace(0,1,257)
    d,h=kinetic(v,z,spin)
    return [d.max(),h.max(),z[d.argmax()],z[h.argmax()]]
def loss(h):
    if h==0:return 0.
    return (h*(1-np.log(h)))**(2/3)
def stats(row):
    r=row['r'];f=row['vf'];c=row['cref']
    b=np.sqrt(r);v=1/b
    d,h,zb,zh=kinpeak(b,False)
    df,hf,zf,zfh=kinpeak(v,True)
    a0,b0=affine(c)
    gap=abs(row['gap'])
    sB=max(1.,b*b)**2;sF=max(1.,v)**3
    # Unit gap reference kernels, the IR-regularized Taylor audit, beta=2
    hgap=abs(1-v)/(8*np.sqrt((1+v*v)/2))
    return dict(db=d,hb=h,df=df,hf=hf,db_z=zb,hb_z=zh,df_z=zf,hf_z=zfh,
        max_defect=max(d,h,df,hf),metric=abs(1-1/r**2)/2,
        sigma2=a0,sigma1=b0,cond_basis=max(c,1/c),
        B_gap_b=sB,B_gap_f=sF,A_gap_b=max(1,b**-2),A_gap_f=max(1,v**-1),
        h_gap_test=hgap,Lgap=loss(hgap),Lshell=loss(hf),
        ratio_gap=(gap/loss(hgap) if hgap else 0.),ratio_shell=(gap/loss(hf) if hf else 0.),
        hfixed_b=kinpeak(f*r,False)[1],hfixed_f=kinpeak(f,True)[1],
        hlim_b=kinpeak(f*r/row['cinf'],False)[1],hlim_f=kinpeak(f/row['cinf'],True)[1])
def dump_rows(run,name,rows):
    run.save(name,' '.join(rows[0]),[list(x.values()) for x in rows])
@lru_cache(None)
def points(m):
    x,w=roots_legendre(m)
    return .5*(x+1),.5*w
def form(q,z,r,y,nx):
    # All momenta in common comoving units. gamma(p) represented by its three vector coefficients.
    b=np.sqrt(r);v=1/b
    p0=(q+z)/np.sqrt(2);p1=(-q+z)/np.sqrt(2);p2=np.full_like(q,np.sqrt(max(0,1-z*z)))
    return general(p0,p1,p2,r,y,nx)
def general(p0,p1,p2,r,y,nx):
    v=1/np.sqrt(r)
    k2=p1**2+p2**2
    Qb=p0**2+r*k2;Qf=p0**2+k2/r
    Pf=np.stack([p0,v*p1,v*p2],1)
    C0=1/Qb;S0=Pf/Qf[:,None] # S=-i gamma(S0)
    lb=np.log(Qb);lf=np.log(Qf)
    xx,ww=points(nx)
    d=1+(r*r-1)*xx;wx=ww*xx*d**(-1.5)
    logs=np.log(p0[:,None]**2+k2[:,None]*r/d)
    A=np.einsum('ij,j->i',logs,wx)
    Bx=np.einsum('ij,j->i',logs,wx*r*r/d)
    J=Pf*np.stack([A,Bx,Bx],axis=1)
    Delta=(2*np.sum(Pf*J,axis=1)[:,None]*S0-J)/Qf[:,None]
    C1=y*Qf*lf/Qb**2
    S1=y/2*Delta
    ad=wt(r)*y/2
    return dict(kin=(C0,S0),strict=(C0+C1,S0+S1),
        power=(C0*(np.exp(y*lb)-y*lb)+C1,S0*(np.exp(ad*lf)-ad*lf)[:,None]+S1))
pa=np.array([[[1.,0],[0,-1]],[[0,1],[1,0]],[[0,-1j],[1j,0]]])
gn=(pa[0]-pa[1])/np.sqrt(2)
proj=-1j*np.einsum("ij,bjk->bik",gn,pa)
@lru_cache(None)
def angular(P,N):
    x,w=points(P)
    theta=np.pi*(1-x**3);q=1/np.tan(np.pi*x**3/2)
    q=np.r_[q,-q];theta=np.r_[theta,-theta]
    w=np.tile(1.5*x*x*w,2)
    v=np.exp(-1j*np.arange(1,2*N)[:,None]*theta[None,:])*w
    return q,v
def dh(mat):
    a=mat.conj().T
    return max(0.,-np.linalg.eigvalsh((mat+a)/2)[0]),np.max(abs(np.linalg.eigvalsh((mat-a)/2j)))
def coef(C,S,V,N):
    ii=np.add.outer(np.arange(N),np.arange(N))
    cb=np.einsum('ij,j->i',V,C)
    f=np.einsum('ij,jk->ik',V,S)
    def matrix(x):
        coeff=np.einsum('ij,jkl->ikl',x,proj)
        return coeff[ii].transpose(0,2,1,3).reshape(2*N,2*N)
    return cb[ii],matrix(f.conj()),-matrix(f)
def evaluate(z,r,y,N=10,P=128,nx=24):
    q,V=angular(P,N)
    F=form(q,z,r,y,nx)
    return {key:np.array([v for M in coef(C,S,V,N) for v in dh(M)]) for key,(C,S) in F.items()}
def prefix(eps,r0):
    return 'D'+str(int(round(100*(4-eps))))+'_r'+str(int(round(100*r0)))
