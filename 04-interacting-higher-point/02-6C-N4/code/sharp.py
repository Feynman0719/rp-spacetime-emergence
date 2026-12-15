"""A bounded reversible continuous-rate process in one time dimension.
Its exact covariance has a continuous KL density. This is a diagnostic of
the sharp-time lemmas, not a model of a 4D field. Tests use transition
operators, independent of random trajectory sampling.
"""
from bench import *
from scipy.linalg import expm
from scipy.special import roots_legendre
from math import sqrt,log,exp,expm1,pi,factorial,comb
from fractions import Fraction as F
import sympy as sy
from functools import lru_cache
R=Run('N4-sharp',853216)
# The CPU BLAS runtime can set floating exception flags for finite dot products.
# Check all output values via Run.save and explicit residual tests instead.
np.seterr(invalid="ignore",divide="ignore",over="ignore")
# State (sign,lambda). At each reset sample a new sign and size-biased
# rate. L f=lambda*(E_bias f-f). Stationary law unbiased on signs/rates.
@lru_cache(None)
def model(n):
    x,w=roots_legendre(n);v=np.tile((x+3)/2,2)
    sigma=np.repeat([-1.,1.],n);rho=np.tile(w/4,2)
    L=np.outer(v,rho*v)/(rho@v)-np.diag(v)
    return L,rho,sigma
gr=[];kl=[]
for n in [3,5,8,12,16,24]:
    L,rho,sig=model(n)
    D=np.diag(rho)
    gr.append([n,max(abs(L@np.ones(2*n))),max(abs(rho@L)),
               err(D@L,L.T@D),np.linalg.eigvalsh(-D@L)[0]])
    for t in [0.,.05,.2,.8,1.5,2.,4.,8.,16.]:
        x=(rho*sig)@expm(t*L)@sig
        y=exp(-t)*(-expm1(-t))/t if t>0 else 1.
        kl.append([n,'time',t,x,y,abs(x-y)])
    # Hermitian generator form; zero mean sigma avoids the constant mode.
    v=np.sqrt(rho)
    H=-v[:,None]*L/v[None,:]
    for p in [0.,.01,.1,1.,10.,1000.]:
        y=np.log1p(3/(p*p+1))
        x=2*(v*sig)@H@np.linalg.solve(H@H+np.outer(v,v)+p*p*np.eye(2*n),v*sig)
        kl.append([n,'momentum',p,x,y,abs(x-y)])
R.save('generator','n constant stationarity symmetry min_energy',gr)
R.save('kl','n type parameter transition continuum error',kl)
R.check('reversible',all(max(abs(v) for v in z[1:])<2.e-14 for z in gr))
klerr=R.metric('max_kl_error',max(z[5] for z in kl if z[0]>=12))
R.check('continuous_KL',klerr<1.e-12)
# w=1 on [0,1], jump at 1 allowed here because the process is bounded.
# U=int_0^1 sign, V=int_-1^0 sign; G=sign(1)-sign(-1).
@lru_cache(None)
def energies(n,s):
    L,rho,sig=model(n)
    e=expm(L+1j*s*np.diag(sig))
    return e@np.ones(2*n),e@sig
def value(n,s,t):
    L,rho,sig=model(n)
    f,g=energies(n,s);u,v=energies(n,t)
    z=-(rho*f.conj())@L@u
    y=sum(rho*(f.conj()*v-g.conj()*u))
    return z,y
ss=[-3.,-2.,-1.,-.125,.0,.125,1.,2.,3.]
energy=[];matrix=[];dd=[]
for n in [4,8,16,24]:
    L,rho,sig=model(n)
    Q=np.array([[value(n,s,t)[0] for t in ss] for s in ss])
    E,P=np.linalg.eigh(-np.sqrt(rho[:,None]/rho[None,:])*L)
    E[0]=0.
    for i,s in enumerate(ss):
        for j,t in enumerate(ss):
            z,y=value(n,s,t)
            assert abs(z.imag)<1.e-11 and abs(y.real)<1.e-11
            if s+t!=0:
                b=(-1j*s*t*y/(s+t)).real
            else:
                # Check the removable singularity by complex derivative
                # via the exact Frechet derivative of the matrix exponential.
                from scipy.linalg import expm_frechet
                dE=expm_frechet(L+1j*t*np.diag(sig),1j*np.diag(sig),compute_expm=False)
                f,g=energies(n,s)
                yp=sum(rho*(f.conj()*(dE@sig)-g.conj()*(dE@np.ones(2*n))))
                b=(-1j*s*t*yp).real
            energy.append([n,s,t,z.real,b,abs(b-z.real),int(s+t==0)])
    matrix.append([n,err(Q,adj(Q)),np.linalg.eigvalsh(herm(Q))[0],
                   np.linalg.eigvalsh(herm(Q))[-1],np.max(abs(Q))])
    for j in range(17):
        h=2.**(-j)
        M=np.array([P.T@(np.sqrt(rho)*energies(n,s)[0]) for s in ss]).T
        J=adj(M)@((-np.expm1(-h*E)/h)[:,None]*M)
        dd.append([n,j,h,err(Q,J),np.linalg.eigvalsh(herm(Q-J))[0],
                   np.linalg.eigvalsh(herm(J))[0]])
R.save('energy','n s t direct quotient error singular',energy)
R.save('matrix','n hermitian min max largest_entry',matrix)
R.save('forms','n j h error min_residual min',dd)
se=R.metric('energy_max_error',max(z[5] for z in energy))
R.check('energy',se<1.e-12 and all(z[1]<1.e-12 and z[2]>-1.e-13 for z in matrix))
R.check('semigroup',all(min(z[-2:])>=-1.e-12 for z in dd) and
        all(dd[k][-3]<dd[k-1][-3] for k in range(1,len(dd)) if dd[k][1]>0))


# Exact rational integration on the triangle. f=x+x^3 and y=U-B.
u,v,b,a,c=sy.symbols('u v b a c')
fp=lambda x:1+3*x*x
pol=sy.Poly(sy.integrate(sy.integrate(fp(v+a*b)*fp(u-b*c),(a,0,c)),(c,0,1)),u,v,b)
f=lambda x:x+x**3
g=sy.expand(b*b*pol.as_expr())
gp=sy.Poly(g.subs(u,u+b),v,b,u)
R.check('identity',sy.expand(g-sy.integrate((f(v+a)-f(v))*fp(u-a),(a,0,b)))==0)
R.save('polynomial','V B right coefficient',[[*ijk,str(co)] for ijk,co in gp.terms()])
# The trace inequality uses q=integral (V+aB)^2+(U-bB)^2 over the triangle.
y=sy.Matrix([u,v,b]);Q=sy.hessian(sum(z*u**i*v**j*b**l for (i,j,l),z in pol.terms() if i+j+l==2),y)/2
cert=[]
for k in [1,2,3]:
    cert.append([k,str((Q-sy.eye(3)/10)[:k,:k].det())])
R.save('sylvester','order minor',cert)
R.check('quadratic_bound',all(F(z[-1])>0 for z in cert))
# M_l(t) is the transition weighted by the l-th power of the AVERAGE sign.
# Read derivatives in a source via a block triangular exponential.
def moments(n,t,N):
    L,rho,sig=model(n);m=len(sig)
    A=np.kron(np.eye(N+1),t*L)+np.kron(np.diag(np.ones(N),1),np.diag(sig))
    mtx=expm(A)
    return [mtx[:m,j*m:(j+1)*m]*factorial(j) for j in range(N+1)]
mom=[];bounds=[];kernels=[]
for n in [4,8,12]:
    L,rho,sig=model(n);one=np.ones_like(sig)
    left=moments(n,1.,6)
    U=[r@one for r in left]
    fV=U[1]+U[3]
    lim=-(rho*fV)@L@fV
    cumulant=rho@U[4]-3*(rho@U[2])**2
    kernels.append([n,rho@U[2],rho@U[4],cumulant,lim])
    # Conditional-independence determinant: polynomial OS Gram basis 1..U^3.
    for j in range(1,14):
        h=2.**(-j)
        mid=moments(n,h,6);right=moments(n,1-h,6)
        @lru_cache(None)
        def expectation(x,y,z): # E[V^x (B/h)^y (U-B)^z]
            return ((rho*U[x])@mid[y])@(right[z]@one)*(1-h)**z
        tri=sum(float(q)*expectation(x,y,z)*h**(y-2)
                for (x,y,z),q in gp.terms())
        local=expectation(0,2,0)
        mix=sum((1 if i==k else 2)*expectation(int(i==0)+int(k==0),2+int(i==1)+int(k==1),
                   int(i==2)+int(k==2))*h**(int(i==1)+int(k==1))
                   for i in range(3) for k in range(i,3))
        # Difference quotients H^{-1}(1-T(H)), first from direct transition.
        C=(rho*fV)@(np.eye(2*n)-mid[0])@fV/h
        # tri*h^2 = stationarity remainder - polynomial movement term
        J=lambda x,z:sy.expand(sy.integrate(f(a)*fp(z-a),(a,0,x)))
        if 'ja' not in globals():
            ja=sy.Poly(J(v+b,v+u+b)-J(v,v+u+b),v,b,u)
            jb=sy.Poly(f(v)*(f(u+b)-f(u)),v,b,u)
        vA=sum(float(q)*expectation(x,y,z)*h**y for (x,y,z),q in ja.terms())
        vB=sum(float(q)*expectation(x,y,z)*h**y for (x,y,z),q in jb.terms())
        e2=float((rho@mid[2])@one)
        exact=quad(lambda r: 2*(r*h+expm1(-r*h))/(r*h)**2,1.,2.,epsabs=1.e-10)[0]
        mom.append([n,j,h,local,exact,abs(e2-exact),mix,tri,C,lim,vA/h,vB/h,abs(vA-vB-tri*h*h)])
        cut=np.array(U[:4]).T
        gram=adj(cut)@np.diag(rho)@mid[0]@cut
        bounds.append([n,j,np.linalg.eigvalsh(herm(gram))[0],
                       .5*local+.05*mix,tri])
R.save('increments','n j h B2_h2 independent error B2Z2_h2 triangle_h2 D_h D_limit translation shift algebra_error',mom)
R.save('bounds','n j min_gram lower triangle_h2',bounds)
R.save('nonGaussian','n variance fourth cumulant energy',kernels)
R.metric('max_triangle_residual',max(z[-1] for z in mom))
R.metric('max_increment_error',max(z[5] for z in mom))
R.metric('k4',kernels[-1][-2])
R.check('nonGaussian',all(z[-2]<-.1 and z[-1]>0 for z in kernels))
R.check('increments',all(z[-1]<1.e-13 and z[5]<2.e-11 and z[8]<=z[9]+1.e-13
            and z[8]>=0 and z[7]>0 and z[6]>0 for z in mom))
R.check('triangle',all(z[2]>-1.e-14 and z[4]>z[3] for z in bounds))
R.check('convergence',max(abs(x-y) for x,y in zip(kernels[-1][1:],kernels[-2][1:]))<5.e-13)
R.done()

