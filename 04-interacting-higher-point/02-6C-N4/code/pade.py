"""Local Pade filters on a positive mass band, exact pole cancellation only.
Independent calculation of the remaining fourth cumulant by radial differentiation.
"""
from radial import *
from collections import defaultdict
from scipy.special import eval_legendre
from scipy.integrate import simpson
from math import factorial
R=Run('N4-pade',614402)
F=Field(nm=84,nr=6144)
# For r>0: h=G*g, v=-h', z=1/r. h'=-v, v'=-h-3vz, z'=-z^2.
# encode cubic monomial h^(3-i) v^i z^k as (i,k)
def diff(p):
    q=defaultdict(float)
    for (i,k),a in p.items():
        if i<3:q[i+1,k]-=a*(3-i)
        if i:q[i-1,k]-=a*i
        q[i,k+1]-=a*(3*i+k)
    return {t:c for t,c in q.items() if c}
def apply(p,l,lam):
    q=defaultdict(float)
    for (i,k),a in p.items():
        q[i,k]+=lam*a
        q[i,k+2]+=l*(l+2)*a
    for (i,k),a in diff(p).items():q[i,k+1]-=3*a
    for idx,a in diff(diff(p)).items():q[idx]-=a
    return {t:c for t,c in q.items() if c}
def monomials(nodes):
    # 3v^2[A h +(4A-1)v/r], A=1/2+H_4
    a={(2,0):1.5,(3,1):3.}
    b={(2,0):3.,(3,1):12.}
    for val in nodes:
        a=apply(a,0,val); b=apply(b,4,val)
    return a,b
def integral13(nodes,d,N,kind):
    a,b=monomials(nodes)
    r,w=mesh([0,.65*F.b,.9*F.b,F.b],N)
    x,z=roots_chebyu(N)
    V=4*pi*(r**3*w*bump(r,F.b)[0])[:,None]*z
    t=r[:,None]*x;u=r[:,None]*np.sqrt(1-x**2)
    q=np.hypot(t-d,u)
    T=ang(t,u,d,0,4,kind)/q**4-.5
    h=F.g[0]*G(1,q);v=-F.g[0]*Gp(1,q)
    def at(p):return sum(c*h**(3-i)*v**i/q**k for (i,k),c in p.items())
    return -k0*np.sum(V*(at(a)+T*at(b)))
def fd(lam,r):
    t,w=mesh([0,.6*F.b,.9*F.b,F.b],102)
    m=np.sqrt(lam)
    return w0*(lam-1)**2*form(t,w,bump(t,F.b)[0],m)**2*G(m,r)
data=[];coefs=[];pred=[];ss=[];weights=[];h=[]
for n in range(13):
    if n:s,w=roots_legendre(n);s=4.5+.5*s;w=.5*w
    else:s=np.array([]);w=np.array([])
    for i,node in enumerate(s):coefs.append([n,i,node,w[i]])
    for j in range(2*n):
        val=np.dot(w,(s-4)**j)
        weights.append([n,j,val,1/(j+1),abs(val-1/(j+1))])
    for l in (0.,1.,5.):
        real=np.log1p(1/(l+4))
        appr=sum(w/(l+s))
        h.append([n,l,appr,real,abs(real-appr)])
    scale=1/comb(2*n,n)
    x=F.l[1:]; product_filter=np.prod(s[:,None]-x,axis=0)
    p=(-1)**n*eval_legendre(n,2*x-9)*scale
    assert np.max(abs(p-product_filter))<scale*1.e-12
    for d in [1.5,2.,4.,10.]:
        T=integral(F,d,22,gram=False,classes=(0,)) if n==0 else store[d]
        if n==0:
            if d==1.5:store={};ref={}
            store[d]=T
        B=F.cross(d)
        q11=np.sum(F.q[1:]*p*p*F.d[1:]**2*F.f[1:]**2*G(F.m[1:],d))
        y,v=mesh([4.,5.],116)
        q2=np.sum(v*fd(y,d)*np.prod((s[:,None]-y)**2,axis=0))
        q13=integral13(s,d,68,0)
        q13b=integral13(s[::-1],d,44,0)
        if n==0:ref[d]=q13
        J=T[0,0]
        q33=6*B[1,1]**3+9*k0*B[1,1]*J[0,2,0,2]+(k0**2/bnoise)*J[0,3,0,3]
        s3=np.prod(9.-s)
        ratio=q13**2/(q11*q33)
        lower=(ref[d]*s3)**2/(B[0,0]*scale**2*q33)
        data.append([n,d,q11,q13,q33,ratio,q11*q33-q13*q13,lower,scale,s3,
            abs(q13/ref[d]),q11/B[0,0]])
        pred.append([n,d,q2,abs(q11/q2-1),q13b,abs(q13b/q13-1),abs(ref[d]/(k0*J[1,0,0,3])-1)])
R.save('nodes','N j mass2 normalized_weight',coefs)
R.save('pade','N s approximant exact error',h)
R.save('moments','N j moment exact abs_err',weights)
R.save('filtered','N distance Q11 Q13 Q33 ratio det lower scale three_threshold abs_gain leakage',data)
R.save('refine','N distance Q11direct rel_error Q13second rel_error13 base_check',pred)
R.check('Pade_moments',R.metric('max_moment_error',max(a[-1] for a in weights))<5.e-15)
R.check('Legendre_filter',R.metric('mass_integral_difference',max(a[3] for a in pred))<1.e-10)
R.check('radial_derivatives',R.metric('parts_refinement',max(a[5] for a in pred))<1.e-9)
R.check('direct_vertex',R.metric('base_check',max(a[-1] for a in pred))<1.e-6)
R.check('no_exact_null',all(r[2]>0 for r in data))
R.check('spectral_lower_bound',all(r[10]>=r[9]*(1-1.e-12) and r[11]<=r[8]**2*(1+1.e-12) for r in data))
R.check('filter_reversal',all(r[5]<1 for r in data if not r[0]) and all(r[7]>1 for r in data if r[0]>=6))
for d in [1.5,2.,4.,10.]:
    R.say("distance",d,"first sampled failure",next(r[0] for r in data if r[1]==d and r[5]>1.),
          "first lower-bound failure",next(r[0] for r in data if r[1]==d and r[7]>1.))
R.done()
