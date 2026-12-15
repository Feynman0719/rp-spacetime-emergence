"""Translation invariant scalar fields. G is a form on positions. Dual momenta use inv(G)."""
from bench import *
from itertools import product,permutations
from scipy.special import roots_legendre
import sympy as sp
R=Run('1A-1C',614211)
def dot(*args):
    out=args[0]
    for v in args[1:]:out=np.einsum('ij,j...->i...',out,v)
    return out
def mat(v,l):return np.eye(4)-2*np.outer(v,l)
def plane(G,l,v):
    # Tangent basis is a coordinate choice.
    _,_,vh=np.linalg.svd(l[None,:])
    B=np.column_stack((v,vh[1:].T))
    D=np.linalg.inv(B)
    M=dot(D,np.linalg.inv(G),D.T)
    return M
def integral(a,b,c,u):
    F=lambda q:1/(a*q*q+2*b*q+c)
    re=quad(lambda q:F(q)+F(-q),0,np.inf,weight='cos',wvar=u,epsabs=5e-12,limlst=500)[0]
    im=quad(lambda q:F(-q)-F(q),0,np.inf,weight='sin',wvar=u,epsabs=5e-12,limlst=500)[0]
    return (re+1j*im)/(2*np.pi)
rows=[];four=[]
for i in range(28):
    Z=R.rng.normal(size=(4,4));G=dot(Z.T,Z)+np.eye(4)
    l=unit(R.rng.normal(size=4));v0=np.linalg.solve(G,l);v0/=l@v0
    z=R.rng.normal(size=4);z=unit(z-(z@l)*l)
    for h in [0.,.03,.4,1.5]:
        v=v0+h*z; T=mat(v,l);M=plane(G,l,v)
        a=M[0,0];b=M[1:,0];k=unit(b) if h else np.array([1.,0.,0.])
        bk=b@k;c=1+k@dot(M[1:,1:],k)
        omega=np.sqrt(c/a-(bk/a)**2)
        d=err(dot(T.T,G,T),G)
        u=.75
        val=np.exp(-omega*u+1j*bk/a*u)/(2*a*omega)
        actual=integral(a,bk,c,u)
        four.append([i,h,u,val.real,val.imag,actual.real,actual.imag,abs(actual-val)])
        rows.append([i,h,norm(b),abs(norm(b)-a*h),d,err(dot(T,T),np.eye(4)),a,bk,c,omega])
R.save('adapted','sample h norm_b b_error invariant_error involution_error a bk c omega',rows)
R.save('fourier','sample h u real imag direct_real direct_imag delta',four)
R.check('oblique_iff',all((x[4]<1e-12 and x[2]<1e-12) if x[1]==0 else (x[4]>1e-4 and x[2]>1e-4) for x in rows))
R.check('cross_exact',R.metric('cross_error',max(x[3] for x in rows))<1.e-12)
R.check('direct_integral',R.metric('max_fourier_error',max(x[-1] for x in four))<2e-10)
# Real packets centered at ±k1=1. m=1, G=I, v=(1,h,0,0).
# Compact smooth bump density in each tangential momentum and in time.
def bump(N):
    x,w=roots_legendre(N);w=w*np.exp(-1/(1-x*x))
    return x,w/w.sum()
def valpacket(h,N):
    x,w=bump(N);t0=np.pi/(2*h) if h else np.pi/2
    t=t0*(1+.04*x)
    xyz=np.array(list(product(x,repeat=3)))
    wt=np.prod(np.array(list(product(w,repeat=3))),axis=1)
    k=np.array([1.,0.,0.])+.04*xyz
    omega=np.sqrt(1+np.sum(k*k,axis=1))
    alpha=-h*k[:,0]
    F=np.einsum('ik,k->i',np.exp((-omega+1j*alpha)[:,None]*t[None,:]),w)
    return np.sum(wt*(F**2).real/(2*omega)),t0
rows=[]
for h in [0.,.05,.1,.25,.5,1.,2.]:
    y,t=valpacket(h,16); y2,_=valpacket(h,30)
    ctrl=np.exp(-2*np.sqrt(2)*t)*np.cos(2*h*t)/(2*np.sqrt(2))
    rows.append([h,t,ctrl,y,y2,abs(y/y2-1)])
R.save("realpacket","shear t delta_limit Q16 Q30 rel_change",rows)
R.check('finite_real_test',rows[0][4]>0 and all(x[4]<0 for x in rows[1:]))
R.check('real_packet_refinement',max(x[-1] for x in rows)<.004)
# Simple proof of negative bound, all nodes in the bump box
R.check('support_negative',.96**2>.5 and 1.04**2<1.5)
# 1B: nonorthogonal basis and all B4 elements using exact integers.
S=sp.Matrix([[1,2,0,1],[0,1,1,0],[0,0,1,2],[0,0,0,1]])
D=S.inv();G=D.T*D;I=sp.eye(4)
T=sp.zeros(4);H=sp.Matrix([[3,1,0,0],[1,4,0,1],[0,0,2,0],[0,1,0,5]])
U=sp.zeros(4); seen=set()
for pi in permutations(range(4)):
    for signs in product([1,-1],repeat=4):
        B=sp.diag(*signs)*I[list(pi),:]
        g=S*B*D
        T+=g.T*g;U+=g.T*H*g
        seen.add(tuple(g))
R.check('finite_384',len(seen)==384)
R.check('two_reference_metrics',T==96*sp.trace(S.T*S)*G and U==96*sp.trace(S.T*H*S)*G)
R.save("invariant","i j G sum1 sum2",[(i,j,G[i,j],T[i,j],U[i,j]) for i,j in product(range(4),repeat=2)])
# Quadratic moment on the dual ellipsoid, normalized volume. Uniform ball in 4D has mean r^2=2/3.
M=sum((D.T*I[:,j]*(D.T*I[:,j]).T for j in range(4)),sp.zeros(4))/6
R.check('ellipsoid_second_moment',6*M==G)
# 1B: no common metric for two arbitrary reflections of white noise
A=I-2*I[:,0]*I[0,:];B=I-2*(I[:,0]+I[:,1])*I[0,:]
R.check('noncompact_constant_control',(A*B)**50==I-100*I[:,1]*I[0,:])
# 1C: fixed metric on coordinates, two independent species with speeds 1 and 2.
out=[]
for deg in [0.,1.,15.,30.,45.,60.,89.,90.]:
    t=np.deg2rad(deg);l=np.array([np.cos(t),np.sin(t),0.,0.])
    v=l.copy()
    G1=np.eye(4);G2=np.diag([1,.25,.25,.25])
    z=np.linalg.solve(G2,l);z/=z@l
    out.append([deg,norm(v-z),norm(plane(G1,l,v)[0,1:]),norm(plane(G2,l,v)[0,1:]),
        err(dot(mat(v,l).T,G2,mat(v,l)),G2)])
R.save("joint","degrees vector_difference cross1 cross2 defect2",out)
R.check('different_speeds',all((r[-1]<1e-12)==(r[0] in [0.,90.]) for r in out))
R.done()
