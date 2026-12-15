"""Law VII: two Poisson centers at a common scale. The 2x2 matrices use
two independent reflection distances. Direct finite-separation quadrature
and exact asymptotic determinant ratios are computed in different ways."""
from bench import *
from math import pi, sqrt, exp, gamma, comb, factorial
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from scipy.special import k1, roots_legendre, roots_hermite, poch
R=Run('N4-twins',614426)
d=.25
z=.5
const=2**(z+2)/gamma(z+2)
h=np.eye(4)
profiles=(h[0],(h[0]-h[1])/sqrt(2))
alphas=(.5,1.5,2.)
gammas=(.02,2.e-6)
def cov(r,Z):
    return ((1+2*r)*np.exp(-2*r)/r**3 + Z*k1(r)/r)/(4*pi*pi)
@lru_cache(None)
def grid(n):return roots_legendre(n)
def gaussian4(x,y):
    c=x*y; b=x+y
    P=[c,b,np.ones_like(c)]
    U=[(x*x-.5)*(y*y-.5),b*(2*c-1),b*b+2*c-1,2*b,np.ones_like(c)]
    return P,U
def gm(i,j,a,b):
    # var(V1)=var(V2)=a; covariance b.
    if (i+j)%2:return 0
    def odd(m):return factorial(m)//(2**(m//2)*factorial(m//2))
    return sum(comb(i,r)*comb(j,r)*factorial(r)*odd(i-r)*odd(j-r)
               *b**r*a**((i+j-2*r)//2) for r in range(i%2,min(i,j)+1,2))
def integrate_labels(L,s,a,b,method=0):
    # L[i,j,k] centered means for point i, Euclidean component j and node k.
    # Conditional Gaussians for the first pair and second pair are correlated.
    if method:
        t,w=roots_hermite(5)
        t=t*sqrt(2);w=w/sqrt(pi)
        q=b/a
        T=0.;U=0.
        for i,j in product(range(5),repeat=2):
            A=t[i]*np.sqrt(a);B=(q*t[i]+t[j]*np.sqrt(np.maximum(1-q*q,0)))*np.sqrt(a)
            D1,D2,D3,D4=L[0]+A,L[1]+A,L[2]+B,L[3]+B
            T+=w[i]*w[j]*D1*D2*D3*D4
            U+=w[i]*w[j]*(D1**2-.5)*(D2**2-.5)*(D3**2-.5)*(D4**2-.5)
    else:
        def term(A,B):
            return sum(x*y*gm(i,j,a,b) for i,x in enumerate(A) for j,y in enumerate(B) if (i+j)%2==0)
        (X,U),(Y,V)=gaussian4(*L[:2]),gaussian4(*L[2:])
        T,U=term(X,Y),term(U,V)
    T=np.vstack([T,(4*s)**2])
    return U.sum(axis=0)+(4*s)**4+T.sum(axis=0)**2-(T*T).sum(axis=0)
def values(X,s,method=0):
    # Return 1 self and 3 labeled double-center contributions, before ds.
    X=X-X.mean(axis=0)
    V=X[:,:,None]/(2*np.sqrt(s))
    B=np.sum(X*X)/4
    u=np.exp(-B/s)*(pi*s)**2/(4*pi*s)**8
    ans=[u*integrate_labels(V,s,1/8,1/8,method)]
    for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        A=(X[i]+X[j])/2;B=(X[k]+X[l])/2
        L=np.sum((A-B)**2)
        y=(np.sum((X[i]-X[j])**2)+np.sum((X[k]-X[l])**2))/8
        density=np.exp(-y/s-L/(4*(s+d)))/(8*pi*s)**4/(4*pi*(s+d))**2
        delta=s/(2*(s+d))
        mu1=A[:,None]-(A-B)[:,None]*delta
        mu2=B[:,None]+(A-B)[:,None]*delta
        V=(X[[i,j,k,l],:,None]-np.stack([mu1,mu1,mu2,mu2]))/(2*np.sqrt(s))
        ans.append(density*integrate_labels(V,s,(1-delta)/4,delta/4,method))
    return np.stack(ans)
def terms(X,n,method=0):
    x,w=grid(n)
    Y=min(sum((X[i]-X[j])**2)+sum((X[k]-X[l])**2) for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)))/8
    low=np.log(min(1.,Y)/160)
    high=np.log(22.)
    s=np.exp(low+(high-low)*(.5*x+.5))
    v=values(X,s,method)
    return np.einsum('ij,aj->ai',v,const*.5*(high-low)*w*np.exp(-8*s)*s[None,:]**(z-np.array(alphas)[:,None]))
def make(n,a,b,t,u,e,R0=1):
    y=R0*h[2]
    return np.array([-e*a*n,y-e*b*n,e*t*n,y+e*u*n])
def dirpoly(n2):
    out=[]
    for i,j in product(range(4),repeat=2):
        x,y=n2[i],n2[j]
        out.append([Q(3),-6*x,x*x] if i==j else [Q(1),-x-y,x*y])
    return [[sum(u[i]*u[j] for u in out) for j in range(3)] for i in range(3)]
tables=[dirpoly([Q(1),Q(0),Q(0),Q(0)]),dirpoly([Q(1,2),Q(1,2),Q(0),Q(0)])]
def f(poly,a,b,w):
    a=Q(a);b=Q(b);rho=(a*a+b*b)/8
    def rising(j):
        p=Q(1)
        for i in range(j):p*=w+i
        return p
    p=sum(poly[i][j]*rising(i+j)*(a*a/(4*rho))**i*(b*b/(4*rho))**j for i,j in product(range(3),repeat=2))
    return p,rho
def exact_ratio(i,w,x,y):
    (p,r),(q,s),(u,t)=[f(tables[i],a,2,w) for a in (2*x,x+y,2*y)]
    assert p>0 and q>0 and u>0
    # (offdiag^2/diagprod)^2 is rational for 2w an integer.
    return (q*q/(p*u))**2*(r*t/s**2)**int(2*w)
def scale(v,a,R0=1):return const*exp(-R0**2/(4*d))/(4*pi*d)**2/(8*pi)**4*gamma(v)*a/256
def prediction(normal,alpha,x,y,R0=1):
    w=4+alpha-z
    P,b=f(tables[normal],x+y,2,Q(w))
    return scale(w,float(P)*float(b)**(-w),R0)
def gramlog(v):
    x,y,t=v
    assert x>0 and t>0
    return 1-abs(y)/sqrt(x*t)
rat=[]
for n,alpha in product([0,1],alphas):
    for x,y in ((Q(4,5),Q(6,5)),(Q(1,20),Q(3,20)),(Q(7,10),Q(6,5))):
        d4=exact_ratio(n,Q(4+alpha-z),x,y)
        val=gramlog([prediction(n,alpha,a,b) for a,b in ((x,x),(x,y),(y,y))])
        rat.append([n,alpha,str(x),str(y),str(d4),float(d4),val,abs(val-(1-float(d4)**.25))])
R.save('ratios','normal alpha x y exact_corr4 corr4 normalized_min difference',rat)
R.check('all_exact',all(Q(x[4])>1 and x[-1]<2.e-14 for x in rat))
R.save('polynomials','normal a b coefficient',[[n,i,j,str(tables[n][i][j])] for n,i,j in product(range(2),range(3),range(3))])
# Quadrature checks: one independent way of integrating the two normals,
# including every term of the 25-index sum.
checks=[]
for n,j,m in product([0,1],[0,4,10,16],[0,1,2]):
    e=2.**(-j)
    x,y=[(.8,.8),(.8,1.2),(1.2,1.2)][m]
    X=make(profiles[n],x,1,y,1,e)
    p=terms(X,190)
    r=terms(X,324)
    q=terms(X,324,1)
    for i,alpha in enumerate(alphas):
        den=np.maximum(abs(r[i]),1.e-23)
        checks.append([n,j,m,alpha,max(abs(p[i]-r[i])/den),max(abs(q[i]-r[i])/den),
                       abs(p[i].sum()/r[i].sum()-1),abs(q[i].sum()/r[i].sum()-1)])
R.save('audit','normal j entry alpha refine gauss refine_all gauss_all',checks)
R.check('independent',R.metric('hermite_error',max(r[5] for r in checks))<1e-8)
R.check('refinement',R.metric('integration_error',max(r[4] for r in checks))<1e-7)
# Compare entrywise, including the isolated pole and Gaussian contractions.
gram=[];first=[];integrals=[];bounds=[]
for n,normal in enumerate(profiles):
    pack=[]
    for j in range(19):
        e=2.**(-j)
        trio=[(.8,.8),(.8,1.2),(1.2,1.2)]
        entries=[]
        for m,(x,y) in enumerate(trio):
            X=make(normal,x,1,y,1,e)
            t=terms(X,324)
            w=[]
            for Z in [0,1]:
                def g(i,k):return cov(np.linalg.norm(X[i]-X[k]),Z)
                w.append(g(0,2)*g(1,3)+g(0,3)*g(1,2))
            entries.append((t,w))
            for i,a in enumerate(alphas):
                P=prediction(n,a,Q(round(5*x),5),Q(round(5*y),5))
                aprox=t[i,2]*e**(8+2*a-2*z)
                integrals.append([n,j,m,a,*t[i],*w,aprox,P,abs(aprox/P-1)])
        pack.append(entries)
    for i,alpha in enumerate(alphas):
        for Z,kappa in product([0,1],gammas):
            result=[]
            for j,es in enumerate(pack):
                e=2.**(-j)
                v=[kappa*t[i].sum()+w[Z] for t,w in es]
                approx=gramlog(v)
                lim=next(row[-2] for row in rat if row[0]==n and row[1]==alpha and row[2]=='4/5')
                val=np.linalg.eigvalsh([[1,v[1]/sqrt(v[0]*v[2])],[v[1]/sqrt(v[0]*v[2]),1]])[0]
                gram.append([n,alpha,Z,kappa,j,e,*v,approx,lim,abs(approx-val),abs(approx-lim)])
                if approx<0:result.append([j,e,approx])
            first.append([n,alpha,Z,kappa,*result[0],approx,lim])
            bounds.append([n,alpha,Z,kappa,abs(approx-lim)])
R.save('integrals','normal j entry alpha self split12 split13 split14 wick0 wick1 scaled limit relative',integrals)
R.save('gram','normal alpha pole kappa j epsilon Q11 Q12 Q22 normalized_min asymptotic eig_error limit_error',gram)
R.save('first','normal alpha pole kappa first_j epsilon normalized_min at_j18 asymptotic',first)
R.check('all_detected',all(a[4]<=18 for a in first))
R.check('diagonalization',max(a[-2] for a in gram)<3e-15)
R.check('limit',R.metric('entry_limit',max(t[-1] for t in integrals if t[1]==18))<5e-9)
R.check('finite_gram',R.metric('gram_limit',max(t[-1] for t in bounds))<5.e-4)
# Validate the 8th mode when both short displacements are equal, and
# slopes as their common size shrinks. No coincident point is evaluated.
modes=[]
for j in [1,3,6,9,12,15]:
    e=2.**(-j)
    theta=2*pi*np.arange(32)/32
    y=np.array([terms(make(np.cos(t)*h[0]+np.sin(t)*h[1],.5,.5,.5,.5,e),216).sum(axis=1) for t in theta])
    Y=np.fft.rfft(y,axis=0)/len(theta)
    for i,a in enumerate(alphas):
        u=4+a-z
        r=scale(u,4**u*poch(u,4)/64)  # rho=(1^2+1^2)/8=1/4.
        v=Y[8,i].real*e**(2*u)
        modes.append([j,a,e,Y[0,i].real,Y[4,i].real,Y[8,i].real,v,r,abs(v/r-1),max(abs(Y[9:,i]))/abs(Y[0,i])])
R.save('modes','j alpha epsilon mode0 mode4 mode8 scaled limit error high',modes)
R.check('spin8',min(r[5] for r in modes)>0 and max(r[-1] for r in modes)<1.e-13)
R.check('mode_limit',R.metric('mode_limit',max(r[-2] for r in modes if r[0]==15))<1.e-7)
R.done()
