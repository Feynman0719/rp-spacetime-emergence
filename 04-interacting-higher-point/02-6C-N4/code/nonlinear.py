"""A genuine stationary mixing field. Compact covariance Gaussian products + independent Gaussian.
The RP coefficient blocks use cumulant-normalized polynomial tests. No cumulants are dropped."""
from bench import *
from itertools import product
from functools import lru_cache
from math import factorial as fac, pi
import sympy as sp
from scipy.special import erf
R=Run('N4-nonlinear',614404)
mp.mp.dps=53
a=.3
w=.4
R.check('positive_Gaussian_remainder',a*a*((2/3)**4+32*(2/3)**3)<1)
# Exact traces of integral kernel 1-|x-y| on [0,1] by piecewise polynomial composition.
x,y,z=sp.symbols('x y z')
k=1+x-y
traces={};tab=[]
for j in range(1,9):
    t=sp.integrate(k.subs(y,x),(x,0,1))
    tab.append([j,str(t),str(t**3),float(t**3)])
    traces[j]=float(t**3)
    if j==8:break
    # x<=y, integrate z∈[0,x],[x,y],[y,1] in K(x,z) K^j(z,y)
    g=k.subs(x,z); h=k.subs({x:y,y:z},simultaneous=True)
    k=sp.expand(sp.integrate((1-x+z)*g,(z,0,x))+
                sp.integrate((1+x-z)*g,(z,x,y))+sp.integrate((1+x-z)*h,(z,y,1)))
R.save('traces','j trace_1d_exact trace_3d_exact value',tab)
R.check('spatial_square_norm',traces[2]==.125)
@lru_cache(None)
def heat(u):
    def integrand(q):
        t=np.exp(q);sq=np.sqrt(t)
        g=erf(.5/sq)+2*sq*np.expm1(-.25/t)/np.sqrt(pi)
        return (1-w*np.exp(-3*t)*np.expm1(-t)/t)*np.exp(-t-u*u/(4*t))*g**3*sq/np.sqrt(4*pi)
    return quad(integrand,-75,5,epsabs=4.e-15,epsrel=1.5e-13,limit=150)[0]
@lru_cache(None)
def precise(u):
    u=mp.mpf(u)
    def integrand(r):
        if not r:return 0
        t=r*r
        g=mp.erf(.5/r)+2*r*mp.expm1(-.25/t)/mp.sqrt(mp.pi)
        return (1-mp.mpf('0.4')*mp.exp(-3*t)*mp.expm1(-t)/t)*mp.exp(-t-u*u/(4*t))*g**3/mp.sqrt(mp.pi)
    return mp.quad(integrand,[0,.1,.25,.5,1,2,5,13])
@lru_cache(None)
def gram(u,scale):
    # Q of coefficients d^i d^j exp(K(x,y)), K has only mixed terms.
    r=max(1-u,0)
    cov=heat(u)
    J=np.zeros((5,5));J[1,1]=cov
    for n in [4,6,8]:
        for bits in product((0,1),repeat=n):
            i=sum(bits);j=n-i
            if max(i,j)>4 or not i*j:continue
            cnt=sum(s!=t for s,t in zip(bits,bits[1:]+bits[:1]))
            J[i,j]+=traces[n]*scale**n*r**cnt/n
    U=np.zeros((5,5));U[0,0]=1;G=U.copy()
    for l in range(1,5):
        V=np.zeros((5,5))
        for i,j in zip(*np.nonzero(J)):
            V[i:,j:]+=U[:5-i,:5-j]*J[i,j]/l
        G+=V;U=V
    f=np.array([fac(j) for j in range(5)])
    G=G*f[:,None]*f
    assert np.max(abs(G-G.T))<2e-14
    assert abs(G[2,2]-(2*cov**2+scale**4*traces[4]*(4*r*r+2*r**4)))<1e-14
    return G
rows=[];matrix=[];coefs=[];de=[];ctrl=[];C=np.array([1.,-2.,1.])
for a0,delta in product((0.,.3,.15,.075),2.**(-np.arange(4,14))):
    t=.5+(np.arange(3)-1.5)*delta
    J=np.block([[gram(float(v+u),a0)[1:,1:] for u in t] for v in t])
    D=np.sqrt(np.diag(gram(0.,a0))[1:])
    F=J/np.outer(np.tile(D,3),np.tile(D,3))
    q2=J[1::4,1::4]
    en=np.einsum('i,ij,j->',C,q2,C)
    free=np.array([[2*heat(float(u+v))**2 for u in t] for v in t])
    base=np.einsum('i,ij,j->',C,free,C)
    # x_+^2 fourth forward difference at 3: 9-16+6=-1
    pred=base+a0**4*traces[4]*(-4*delta**2+46*delta**4)
    de.append([a0,delta,base,en,pred,abs(en-pred),en/delta**2])
    for d in (1,2,3,4):
        idx=[j for j in range(12) if j%4<d]
        H=F[np.ix_(idx,idx)]
        val,v=np.linalg.eigh(H)
        rows.append([a0,delta,d,*t,val[0],val[-1],en])
        if a0==.3 and delta==1/64:
            for j,b in enumerate(v[:,0]):coefs.append([d,j,idx[j],b])
    if a0==.3 and delta==1/64:
        for i in range(12):
            for j in range(i+1):matrix.append([i,j,J[i,j],F[i,j]])
        for u in sorted(set(t1+t2 for t1 in t for t2 in t)):
            ctrl.append([u,heat(u),mp.nstr(precise(u),36),abs(heat(u)-float(precise(u)))])
R.save('hankel','amplitude step degree t0 t1 t2 min max difference',rows)
R.save('difference','amplitude step Wick total predicted abs_error total_over_step_sq',de)
R.save('selected_matrix','i j raw normalized',matrix)
R.save('selected_eigenvectors','degree index raw_index coefficient',coefs)
R.save('heat_integral','u double high_precision abs_error',ctrl)
R.check('independent_heat',R.metric('max_heat_error',max(x[-1] for x in ctrl))<1e-14)
R.check('coefficient_identity',R.metric('difference_error',max(x[-2] for x in de))<2.e-15)
R.check('negative_all_positive_amplitudes',all(min(x[3] for x in de if x[0]==u)<0 for u in (.3,.15,.075)))
R.check('free_control',min(x[6] for x in rows if x[0]==0)>-1e-13)
exact=[]
for j in [4,6,8,10]:
    e=mp.mpf(2)**(-j)
    u=[1+(k-3)*e for k in range(5)]
    base=2*sum(int(s)*precise(v)**2 for s,v in zip([1,-4,6,-4,1],u))
    tt=mp.mpf(int(sp.Rational(tab[3][2]).p))/int(sp.Rational(tab[3][2]).q)
    sig=mp.mpf('.3')**4*tt*(-4*e**2+46*e**4)
    exact.append([j,*[mp.nstr(t,31) for t in [e,base,sig,base+sig,(base+sig)/e**2]]])
R.save('precise_difference','j step Wick product total total_scaled',exact)
R.check('high_precision_negative',float(exact[-1][4])<0.)
R.metric('limiting_scaled',-4*.3**4*traces[4])
R.done()
