"""A B4 invariant countersequence and finite-dimensional compressions at k=0."""
from bench import *
from functools import lru_cache
from numpy.polynomial.legendre import leggauss
R=Run("tubes",614243)
e=np.eye(4)
V=np.array([2*e[i]+s*e[j] for i in range(4) for j in range(4) if i!=j for s in (-1,1)])
dirs=directions()['fin']
m=np.array([4,8,16,32,64,128,256])
J=np.arange(1,m[-1]+1)
L=4.**J
def transverse(p):
    # p is expressed in units of 1/sqrt(5). Kill spurious errors exactly on a line.
    return np.linalg.norm(np.cross(p[:3],V[:,:3]),axis=1)**2/25 + np.sum((p[3]*V[:,:3]-p[None,:3]*V[:,3:])**2,axis=1)/25
def C(p):
    s=p@p/5
    z=np.exp(-s-transverse(p)[:,None]*(L-1))
    return .5/(1+s)+z.mean(axis=0).cumsum()[m-1]/(2*m)
@lru_cache(None)
def rad(a):
    # radial weight (1+r)^-2, after u=sqrt(a) r
    b=1/np.sqrt(a)
    return b*quad(lambda u: np.exp(-u*u)/(1+b*u)**2,0,11,epsabs=1e-13,epsrel=1e-13)[0]
def profile(p):
    s=np.round(transverse(p),12)
    s=np.where(s<1.e-14,0,s)
    y=np.array([[rad(1+a*(l-1)) for l in L] for a in s])
    return y.mean(axis=0).cumsum()[m-1]/(2*m)
v=V[1]; y=e[0]*np.sqrt(5)
gap=C(v)-C(y); g2=C(v)-C(np.array([1.98,1.,0.,0.]))
av=profile(v)-profile(y)
rows=[]
for i,n in enumerate(m):
    strip=np.arcsinh(1/np.sqrt(4.**n-1))
    rows.append([n,np.pi/n,gap[i],g2[i],av[i],strip,strip*2.**n])
R.save("spikes","N bound rotation_gap monotonicity_gap radial_gap strip strip_scaled",rows)
R.check("asymptotic_gaps",abs(gap[-1]-np.exp(-1)/48)<.0002 and g2[-1]>.005 and abs(av[-1]-rad(1)/48)<.0005)
R.check("strip_collapse",abs(rows[-1][-1]-1)<1e-12)
R.check("orbit",len(V)==24 and max(norm(C(p)-C(refl(n).dot(p))) for p in [v,y,e[3],V[2]] for n in dirs)<2e-14)
# At k=0 the inverse transforms are real Gaussians. Integrate against
# L2-normalized box functions on disjoint time intervals.
def gal(sig,N,order):
    z,w=leggauss(order)
    width=2.**np.arange(-5.,6.)
    t=width[:,None]*(1.5+.5*z)
    w=.5*np.sqrt(width)[:,None]*w
    u=(t.ravel()[:,None]+t.ravel())
    K=np.exp(-u)/4
    for s,count in zip(*np.unique(np.round(sig[:,:N],14),return_counts=True)):
        K+=count*s*np.exp(-.25*(s*u)**2)/(96*N*np.sqrt(np.pi))
    H=np.einsum('ij,ijuv,uv->iu',w,K.reshape(w.shape+w.shape),w)
    eig=np.linalg.eigvalsh(H)
    return max(0.,-eig[0]),eig[-1]
galrows=[]
for i,n in enumerate(dirs):
    a=np.round((V.dot(n))**2/5,13)[:,None]
    sig=1/np.sqrt(a+(1-a)*L)
    ratio=np.max(sig[:,1:]/sig[:,:-1])
    for N in m[:5]:
        d0,_=gal(sig,N,12)
        d,h=gal(sig,N,18)
        galrows.append([i,N,a.max(),ratio,d0,d,abs(d-d0),h,d*N])
R.save("boxes","normal N max_cos2 max_ratio d12 d18 difference top N_d",galrows)
R.check("width_ratio",max(x[3] for x in galrows)<.75)
R.check("compression",all(0<x[5]<np.pi/x[1] for x in galrows))
R.check("quadrature",R.metric("change_12_18",max(x[6] for x in galrows))<1.e-12)
# Check the real part of the exponential probe against the Poisson derivative.
rows=[]
for b in [.1,.5,1.,2.]:
    # massive section shifted by b, rate 1
    odd=lambda q:(1/((q+b)**2+1)-1/((q-b)**2+1))/2
    for a in [.05,.2,1.,5.]:
        for t in [.1,.6,1.2]:
            j=quad(lambda q:odd(q)*a*(a*a-(q-t)**2)/(np.pi*(a*a+(q-t)**2)**2),-np.inf,np.inf,epsabs=3e-13,epsrel=1e-12,limit=300)[0]
            h=lambda x:a*((a+1)**2-x*x)/((a+1)**2+x*x)**2
            ex=(h(t+b)-h(t-b))/2
            rows.append([b,a,t,j,ex,abs(j-ex)])
R.save("poisson","shift width center integral analytic error",rows)
R.check('poisson_identity',R.metric('poisson_error',max(x[-1] for x in rows))<1.e-12)
R.done()
