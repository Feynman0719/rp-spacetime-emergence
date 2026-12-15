"""An all-order RP completion with a non-radial triple contact.
Also a direct violation of ordinary stochastic positivity, in R^4."""
from bench import *
from itertools import product
from scipy.special import kv, iv, roots_legendre, roots_laguerre, roots_hermite, roots_genlaguerre
from math import pi, sqrt, factorial
from functools import lru_cache
R=Run('N3-contact',614306)
def h4(x):
    return np.sum(x**4,axis=-1)-.5*np.sum(x*x,axis=-1)**2
def sphere(n):
    x,w=roots_legendre(6)
    e=np.linalg.svd(n[None,:],full_matrices=True)[2][1:]
    t=(2*pi/16)*np.arange(16)
    y=np.stack(np.broadcast_arrays(np.sqrt(1-x[:,None]**2)*np.cos(t),
                 np.sqrt(1-x[:,None]**2)*np.sin(t),x[:,None]),axis=-1)
    return np.einsum('abk,ki->abi',y,e).reshape(-1,4),np.repeat(w/32,16)
def propagators(r,n,N):
    # exponential substitution directly in |k|, tail handled with a final interval
    y,w=sphere(n)
    tx,tw=roots_legendre(N)
    total=np.zeros(3)
    for l,h in [(0,1),(1,3),(3,8),(8,22),(22,65)]:
        k=tx*(h-l)/2+(h+l)/2
        E=np.hypot(k,1)
        P=h4(k[:,None,None]*y+1j*E[:,None,None]*n)
        assert np.max(abs(P.imag)/(1+E[:,None]**4))<2.e-13
        measure=k*k*np.exp(-r*E)/E/(4*pi**2)
        for i in range(3):
            total[i]+=np.einsum('i,j,ij->',tw*(h-l)/2*measure,w,P.real**i)
    return total
def scalar_mass(R0,N):
    x,w=roots_legendre(N)
    r=R0*(x+1)/2;g=np.exp(1-1/(1-(r/R0)**2))
    return [np.sum(4*pi**2*r*r*iv(1,r)*g**k*w*R0/2) for k in (1,3)]
def qgram(a,b,c):
    G=np.zeros((5,5));G[0,0]=1
    G[1,1]=a;G[1,3]=G[3,1]=6*b
    G[2,2]=2*a*a;G[2,4]=G[4,2]=48*a*b
    G[3,3]=36*c+6*a**3;G[4,4]=24*a**4+576*(a*c+b*b)
    return G
def expansion(a,b,c):
    # Direct power series in the two formal source variables
    terms=[(1,1,a),(1,3,b),(3,1,b),(3,3,c)]
    G=np.zeros((5,5))
    for s in range(5):
        for q in product(terms,repeat=s):
            i=sum(t[0] for t in q);j=sum(t[1] for t in q)
            if i<=4 and j<=4:G[i,j]+=np.prod([t[-1] for t in q])*factorial(i)*factorial(j)/factorial(s)
    return G
rows=[];gr=[]
eta=.001
for j,n in enumerate(directions()['fin']):
    for N in [24,48,80]:
        d=2.2
        M,L=scalar_mass(.9,2*N)
        A,B,C=propagators(d,n,N)
        l=1/(M*sqrt(A))
        a=1.;b=eta*B*M*L*l**4;c=eta**2*C*L*L*l**6
        G=qgram(a,b,c)
        rows.append([j,N,A,B,C,abs(A-kv(1,d)/(4*pi*pi*d)),
                    abs(B-h4(n)*kv(5,d)/(4*pi*pi*d)),a,b,c,a*c-b*b,np.linalg.eigvalsh(G)[0],
                    err(expansion(a,b,c),G)])
        if N==80:
            for i in range(5):
                for z in range(i+1):gr.append([j,i,z,G[i,z]])
R.save('contact_rp','normal order A B C err_A err_B a b c feature_det min_gram gram_error',rows)
R.save('contact_gram','normal i j G',gr)
R.check('Bessel_vs_spectral',R.metric('kernel_err',max(max(x[5:7]) for x in rows))<2.e-13)
R.check('RP_finite_coefficients',min(min(x[-3:-1]) for x in rows)>0 and max(x[-1] for x in rows)<1.e-12)
R.check('swap_centred_blind',abs(rows[-1][3])<1.e-13)
# For ordinary positivity, f=D u, u=exp(-|x|^2/2) cos(K n.x).
# Gaussian moment recursion including the carrier; independent Hermite cubature below.
mp.mp.dps=68
def ordinary(K,H):
    @lru_cache(None)
    def it(a,w,k):
        if k==0:return mp.sqrt(mp.pi/a)*mp.exp(-mp.mpf(w*w)/(4*a))
        return (1j*w*it(a,w,k-1)+(k-1)*it(a,w,k-2) if k>1 else 1j*w*it(a,w,k-1))/(2*a)
    def integral(a,w,polys):
        val=0
        for u in product(*polys):
            n=sum(e[0] for e in u);j=sum(e[1] for e in u)
            coef=mp.fprod(e[2] for e in u)
            val+=coef*it(a,w,n)*(mp.pi/a)**mp.mpf('1.5')*mp.rf(mp.mpf('1.5'),j)/a**j
        return val
    def D(l):return [(0,0,5+K*K),(2,0,-1),(0,1,-1),(1,0,2j*K*l)]
    def Hpol(l):
        from math import comb
        return [(j,p,z*comb(m,j)*(-1j*l*K)**(m-j)) for m,p,z in [(4,0,1),(2,1,-2),(0,2,mp.mpf('.2'))] for j in range(m+1)]
    v=sum(integral(1,K*(x+y),[D(x)]) for x,y in product([-1,1],repeat=2))/4
    z=H*sum(integral(2,K*sum(q),[Hpol(q[0]),D(q[1]),D(q[2]),D(q[3])])
                                   for q in product([-1,1],repeat=4))/16
    return float(mp.re(v)),float(mp.re(z))
def independent(K,H,N):
    # Smooth integrals reduced on the tangent sphere, independent nodes and no frequency recursion.
    def val(a):
        x,w=roots_hermite(N);r,j=roots_genlaguerre(20,.5)
        x=x[:,None]/np.sqrt(a);q=r[None,:]/a
        W=2*pi*w[:,None]*j[None,:]/a**2
        z=np.exp(1j*K*x)
        d=((5+K*K-x*x-q+2j*K*x)*z).real
        h=H*(z*((x-1j*K)**4-2*(x-1j*K)**2*q+q*q/5)).real
        return np.sum(W*(z.real*d if a==1 else d**3*h))
    return val(1),val(2)
rows=[]
for K in [0,1,2,3,4,5,6,8,10]:
    for H,name in [(.5,'axis'),(-.25,'flat')]:
        v,z=ordinary(K,H)
        a,b=independent(K,H,344)
        for g in [eta,-eta]:
            rows.append([name,K,g,v,z,3*v*v+24*g*z,abs(v-a)/(1+abs(v)),abs(z-b)/(1+abs(z))])
R.save('ordinary','carrier K eta covariance H_cross ordinary_fourth rel_v rel_cross',rows)
R.check('ordinary_quadrature',R.metric('ordinary_error',max(max(x[-2:]) for x in rows))<2e-10)
R.check('negative_ordinary_both_signs',all(min(r[5] for r in rows if r[2]==g)<0 for g in (-eta,eta)))
R.metric('min_fourth',min(r[5] for r in rows))
R.done()
