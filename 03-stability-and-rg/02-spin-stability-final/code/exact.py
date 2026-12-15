"""Exact order-one skew and order-two negative Laguerre witnesses."""
from bench import *
import sympy as s
from model import Z,E,G,Sig,exch,n
run=Run('exact',61541)
i=s.I;r=s.sqrt(2);x=s.symbols('x',real=True)
def mat(h):return s.Matrix(h.tolist()).applyfunc(lambda z:s.nsimplify(z))
def skew(a):return ((a-a.conjugate().T)/(2*i)).applyfunc(s.simplify)
def cr(k):
    a,b,c=k
    return s.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
def lin(k,A):return sum((k[j]*mat(A[j]) for j in range(len(k))),s.zeros(4))
T=mat(E);B=mat(Z)
J=s.zeros(6);J[:3,3:]=i*s.eye(3);J[3:,:3]=-i*s.eye(3)
def emb(k):return s.diag(s.eye(3).col_join(i*cr(k)),s.eye(3).col_join(i*k.T))
# Check local energy coefficients over the polynomial ring, not fitted momenta
k=s.Matrix(s.symbols('a b c',real=True))
R=s.eye(3)+k*k.T;SS=(1+k.dot(k))*s.eye(3)-k*k.T
u,v,w=[s.eye(3)[:,j] for j in range(3)]
T1=i*(k*v.T-v*k.T)
B1=-R*cr(u)-i*k[2]*s.eye(3)
Q=(-R+T1).row_join(B1).col_join(B1.H.row_join(-SS+T1))
run.check("energy_identity", (J*emb(-k).T*B*emb(k)*J-Q).applyfunc(s.expand)==s.zeros(6))
rows=[]
for tag,sg,comp,ik in [('Hel',1,0,(0,1)),('Hel',-1,2,(2,3)),('LA',-1,0,(0,1)),('LF',-1,0,(1,5))]:
    q=sg*i*r
    p=s.Matrix([(1+q)/r,(1-q)/r,0,0])
    k=p[1:,:]
    if tag=='Hel':
        C=(s.eye(4)-i*lin(p,G))/8
        D=(-(s.eye(4)+i*lin(k,G[1:]))+mat(G[0])*lin(k,Sig))/2
        U=sg*mat(exch(tag,n))
        def sel(Y):return U*Y
    else:
        c=emb(k)*J*emb(-k).T
        C=(c*c-i*p[0]*c)/8
        D=B
        U=mat(exch(tag,n));V=T[:4,:] if tag=='LA' else T[4:,:]
        def sel(Y):return U*V*Y*V.T
    C=C.applyfunc(s.simplify)
    one=sel(-C*D*C).applyfunc(s.simplify)
    two=sel(C*D*C*D*C).applyfunc(s.simplify)
    if tag=="Hel":run.check("helicity_trace"+str(sg),s.simplify(s.trace(two)+r/32+sg*i/64)==0)
    d=s.simplify(s.re(two[comp,comp]))
    h=skew(one)[ik]
    rows.append([tag,sg,comp,str(d),*ik,str(h),float(d),float(abs(h))])
    run.say(tag,sg,d,h)
    run.check(tag+str(sg),d<0 and abs(h)>0)
run.save('witness','model sign component exact_second row col exact_skew second abs_skew',rows)
# B4 intertwiner for the reflection law in a standard irreducible spin frame.
from model import directions
from model import gam
for tag in ('W','D'):
    size=2 if tag=='W' else 4
    def pack(a):return np.r_[a.real.ravel(),a.imag.ravel()]
    basis=np.eye(4*size*size).reshape(-1,4,size,size)
    A=np.concatenate([basis,basis*1j],axis=0)
    eq=[]
    for n0 in directions()['fin']:
        U=gam(tag,n0)
        f=np.einsum("ij,tjab->tiab",refl(n0),A)
        m=np.einsum('ij,tkjl->tkil',U,f);b=np.einsum('ij,tkjl->tkil',U,A)
        t=m+b.conj().swapaxes(-1,-2)
        eq.append(np.column_stack([pack(z) for z in t]))
    v=np.linalg.svd(np.vstack(eq),compute_uv=False)
    z=(v<1e-10).sum()
    run.say(tag,'real dimension',z,'gap',v[-z-1])
    run.check(tag+"_dimension",z==(2 if tag=='D' else 1))
# Lorentzian multi-scale test normalization
psi=sum(2*x/s.pi*a*a*w/(a*a+x*x)**2 for a,w in zip([1,2,3],[1,-s.Rational(2,5),s.Rational(1,15)]))
run.check("filter",s.integrate(x*psi,(x,-s.oo,s.oo))==s.Rational(2,5) and s.limit(x**6*psi,x,s.oo)==0)
run.done()
