"""Subtraction at fixed kinetic speed and fixed spectral exponent. No small-y or small-gap division."""
from bench import *
import yukawa as Y, qed as Q
from scipy.special import gamma,digamma
from functools import lru_cache
labels={'Y':['Yphi','Ypsi'],'Q':['QF','Qpsi0','Qpsi1','Qpsi3']}
gauges=(0,1,3)
def ratio_log(d,t):
    return t if d==0 else np.log1p(d*t)/d
def relminus(x):
    small=abs(x)<1e-4
    u=np.where(small,1,x)
    return np.where(small,x*(.5+x*(1/6+x*(1/24+x/120))),np.expm1(u)/u-1)
def dirac(P,X):
    A=np.sum(P*P,1)
    return (2*(np.sum(P*X,1)/A)[:,None]*P-X)/A[:,None]
def mv(x,y):return np.einsum("ij,j...->i...",x,y)
def form(model,p,d,y,nx):
    """Returns positive-template symbol, residual/(y*d) and in QF also strict-scheme counterpart."""
    r=1+d;K=np.sum(p[:,1:]**2,1);T=p[:,0]**2;q=T+K
    A=T+K/r;B=T+r*K
    la,lb=np.log(A),np.log(B)
    x,w=Q.gauss(nx)
    if model=='Y':
        c=-(1+r)/r
        rs=(c*K*la/B+ratio_log(d,c*K/B))/B
        out={'Yphi':(B**(y-1),rs)}
        P=p[:,:3]*[1,r**(-.5),r**(-.5)];V=P/A[:,None]
        D=1+x*d*(r+1);W=w*x/D**1.5
        delta=(K/A)[:,None]*((1-x)*(r+1)/(r*D))
        L=ratio_log(d,delta)
        Lt=mv(L,W)
        Ls=Lt+mv(la[:,None]+d*L,W*(r+1)*(1-x)/D)
        j=P*np.stack([Lt,Ls,Ls],axis=1)
        out['Ypsi']=(V*A[:,None]**(y*Y.wt(r)/2),.5*dirac(P,j))
        return out
    # QED. K_b-K_u = (r-1/r) P^T diag(0,0,0,1,1,1) P.
    D0=Q.photon(p,1/r);C=Q.field(p,D0)
    b=2/(3*r);a=b*y
    mag=np.einsum('...ij,...jk->...ik',C[:,:,3:],C[:,3:,:])
    st=b*(ratio_log(d,(r+1)*K/(r*A))[:,None,None]*C+(r+1)/r*lb[:,None,None]*mag)
    # Difference of the two power completions after analytically factoring y*d
    M=Q.field(p, np.diag([1.,0,0,0])[None]*q[:,None,None]-K[:,None,None]*Q.I)/(r*q*A)[:,None,None]
    L=np.log(q); U=ratio_log(d,-K/(r*q))
    t=a*L
    corr=b*((L*relminus(t))[:,None,None]*M-
             (U*(np.expm1(t)+np.exp(t)*relminus(a*d*U)))[:,None,None]*C)
    out={'QF':(C*A[:,None,None]**a,st+corr,st)}
    # Fermion. Subtract the analytic W_t, W_s before numerical integration.
    P=p[:,:3]*[1,np.sqrt(r),np.sqrt(r)];V=P/B[:,None]
    D=1+(1-x)*d*(r+1);W=w*x/D**1.5
    lr=ratio_log(d,-(K/B)[:,None]*(r*(1-x)*(r+1)/D))
    jt=(3*r*r-1)*mv(lr,W)+lb*(5*r+3)/(1+r)**2
    js=(1+r*r)*mv(lr,W/D)-lb*(r*r+3*r+4)/(3*r*(1+r)**2)
    U1=dirac(P,P*np.stack([jt,js,js],axis=1))
    UL=V*np.stack((r*K,-T,-T),1)*((r+1)*mv(1/(T[:,None]*D+r*K[:,None]),W))[:,None]
    for xi in gauges:
        out['Qpsi'+str(xi)]=(V*B[:,None]**(xi*y/2),(U1+(xi-1)*UL)/2)
    return out
def skew(M):return (M-adj(M))/(2j)
def h(M):return np.max(abs(np.linalg.eigvalsh(M)))
def matrix(v,V,ind):
    if v.ndim==1:return [skew((mv(V,v))[ind])]
    if v.ndim==3:
        a=np.einsum('ij,ajk->aik',Q.J,np.einsum('ab,bij->aij',V,v))
        return [skew(Q.block(a,ind))]
    w=mv(V,v)
    return [skew(Q.block(np.einsum('ab,bij->aij',W,Q.proj),ind)) for W in [w.conj(),-w]]
@lru_cache(None)
def node(z,N,m):
    q,V,ind=Q.lag(m,N)
    return q[:,None]*Q.n+Q.tangent(z),V,ind
def raw(model,d,y,z,N,m,nx):
    p,V,idx=node(z,N,m);r=1+d
    if model=='Y':
        ct,dt=Y.general(p[:,0],p[:,1],p[:,2],r,y,nx)['power']
        return {'Yphi':ct,'Ypsi':dt}
    X=Q.selfenergy(p,r,y,nx)
    return {'QF':Q.fforms(p,r,y)[2],**{'Qpsi'+str(xi):X[xi][2][:,:3] for xi in gauges}}
def compute(model,d,y,z,N=8,m=104,nx=22,only=False):
    p,V,idx=node(z,N,m);res={}
    for code,L in form(model,p,d,y,nx).items():
        R=matrix(L[1],V,idx)
        e=max(map(h,R))
        if only:res[code]=e;continue
        Ref=matrix(L[0],V,idx)
        o=max(h(a+y*d*b) for a,b in zip(Ref,R))
        st=max(map(h,matrix(L[2],V,idx))) if len(L)==3 else e
        res[code]=np.array([max(map(h,Ref)),o,e,st,abs(h(R[0])-h(R[-1]))])
    return res
def sample(model,d,y,grid=(0,.5,.85,1.),**kw):
    data=[compute(model,d,y,z,**kw) for z in grid]
    return {k:np.max([row[k] for row in data],axis=0) for k in data[0]}
def moment_params(code,y):
    # q times a radial function Q^{-b} [c0+c1 log Q+c2 Q^a] in residual/(y delta)
    if code=='Yphi':return 4,y,2.,2.,0.
    if code=='Ypsi':return 3,y/4,0.,1/12,0.
    if code=='QF':
        a=2*y/3
        if not y:return 4,0.,-4/3,-4/3,0.
        return 4,a,-(1+a)/y,-3*a/y,(1-a)/y
    xi=int(code[-1])
    return 3,xi*y/2,(xi-1)/4,-2/3,0.
def witnesses(code,y):
    b,a,c0,c1,c2=moment_params(code,y)
    def M(t):return gamma(t-1.5)/gamma(t)/np.sqrt(np.pi)
    def v(t):return np.array([M(t),M(t+1)])
    def vp(t):return np.array([M(u)*(digamma(u)-digamma(u-1.5)) for u in (t,t+1)])
    A=v(b-a);U=c0*v(b)+c1*vp(b)+c2*A
    return U,A, U[1]-A[1]/A[0]*U[0]
def actual_moments(code,y,d=0.,m=210,nx=46):
    z=1. if code in ('QF','Yphi') else 0.
    p,V,ind=node(z,2,m)
    v=form(code[0],p,d,y,nx)[code][1]
    if code=='QF':
        e=Q.exterior(Q.tau)@Q.I[3]
        v=np.einsum('i,aij,j->a',e,v,e)
    elif code!='Yphi':v=mv(v,Q.tau[:3])
    a,b=-(mv(V,v)).imag[:2]
    return np.array([a,(b+2*a)/4])

