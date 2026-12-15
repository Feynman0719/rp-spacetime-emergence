"""Orbit mixture with an exactly free mean covariance. No floating point null decision."""
from bench import *
import sympy as sp
from scipy.special import roots_legendre
from itertools import permutations,product
run=Run('N',614102)
p=sp.symbols('p0:4',real=True); s=sum(t*t for t in p)
C=[1/(1+s)+(x*x-s/4)/(1+s)**2 for x in p]
run.check('mean_is_exactly_free',sp.cancel(sum(C)/4-1/(1+s))==0)
run.check('DCD_polynomials',all(sp.cancel((1+s)**2*y-(1+s+x*x-s/4))==0 for x,y in zip(p,C)))
ops=[np.diag(sign)@np.eye(4)[list(pi)] for pi in permutations(range(4)) for sign in product([-1,1],repeat=4)]
def cov(x):
    z=x@x
    return 1/(1+z)+(x*x-z/4)/(1+z)**2
x=np.array([.5,1.,1.5,2.])
orbit=np.array([cov(m@x)[0] for m in ops])
run.check('orbit_multiplicities',len(ops)==384 and np.allclose(np.sort(orbit),np.repeat(np.sort(cov(x)),96)))
# Smooth probability density B in time and in the spatial radial Fourier measure.
def bump(x):return np.exp(-1/(1-x*x))
def kernels(N,w=.04):
    x,y=roots_legendre(N); A=np.dot(bump(x),y)
    t=.25+w*x; a=bump(x)*y/A
    # split the same-side integral into two triangles
    u=-1+(1+x[:,None])*(1+x[None,:])*.5
    weights=a[:,None]*(1+x[:,None])*bump(u)*y[None,:]/A
    d=w*(x[:,None]-u)
    z=t[:,None]+t[None,:]
    weight=a[:,None]*a[None,:]
    arr=np.zeros(6)
    for r,alpha in zip(.5+.3*x,a):
        E=np.hypot(1,r); l=1+4*r*r/3
        K=lambda t:np.exp(-E*t)/(2*E)
        L=lambda t:K(t)*(1-l*(1+E*t)/(2*E*E))
        arr+=alpha*np.array([np.sum(weight*K(z)),np.sum(weight*L(z)),
            np.sum(weights*K(d)),np.sum(weights*L(d)),np.sum(weight*K(z)*l),np.sum(weight*K(z+1)*l)])
    return arr
def gram(coeff,vec,eps=1):
    K,L,B,V,I,J=coeff
    d=eps*(vec*vec-.25)
    c=K+d*L;b=B+d*V
    r=-d*I; t=-d*J
    # basis (1, phi(g), R, phi(g)^2-B), R=phi(Dg)^2-phi(Dg_shift)^2
    G=np.zeros((4,4));G[0,0]=1;G[1,1]=c.mean()
    G[2,3]=G[3,2]=np.mean(2*r*r-2*t*t)
    G[3,3]=np.mean((b-B)**2+2*c*c)
    # odd basis (phi(Dg),phi(g)^3), first entry zero by DCD local support
    H=np.zeros((2,2)); H[0,1]=H[1,0]=np.mean(3*r*b);H[1,1]=np.mean(9*b*b*c+6*c**3)
    return G,H
def stable(a,b):return -2*a*a/(b+np.hypot(b,2*a)) if a else 0.
rows=[]; inputs=[]; Ns=(24,48,80,120)
for N in Ns:
    args=kernels(N);inputs.append([N,*args])
    for j,n in enumerate(directions()['fin']+[np.ones(4)*.5]):
        G,H=gram(args,n); d=np.mean((n*n-.25)**2)
        rows.append([N,j,d,G[2,3],G[3,3],np.linalg.eigvalsh(G)[0],stable(G[2,3],G[3,3]),
              H[0,0],H[0,1],H[1,1],-H[0,1]**2,np.linalg.eigvalsh(H)[0]])
run.save('kernels','order K L B V I J',inputs)
run.save('G2','order normal variance QRG QGG min_eig stable_min Q11 Q13 Q33 odd_det odd_min',rows)
run.check('all_simple_normals_strictly_negative',all(x[5]<-1e-5 and x[10]<-1e-6 for x in rows if x[1]<4))
run.check('quadrature_converges',run.metric('80_120_delta',max(abs(x[5]-y[5]) for x,y in zip(rows[-10:-5],rows[-5:])))<1.e-11)
run.check('flat_diagonal_blind_for_radial_witness',all(x[5]==0 and x[10]==0 for x in rows if x[1]==4))
run.check('stable_eigenformula',max(abs(x[5]-x[6]) for x in rows)<1e-14)
run.metric('axis_min',rows[-5][5]);run.metric('swap_min',rows[-4][5])
rr=[]
for n0,n in enumerate(directions()['fin']):
 for eps in (1.,.5,.1,.01,.001,.00001,0.):
    G,H=gram(args,n,eps)
    rr.append([n0,eps,G[2,3],G[3,3],stable(G[2,3],G[3,3]),-H[0,1]**2])
run.save('strength','normal epsilon offdiag diag stable_min exact_null_determinant_value',rr)
run.check('small_mixing_and_zero_control',all(x[4]<0 and x[5]<0 if x[1]>0 else x[4]==x[5]==0 for x in rr))
# Direct real normal momentum quadrature, independent of the pole expressions.
rr=[]
for r in [.22,.5,.79]:
 for u in [.43,.5,.57,1.5]:
    w=np.hypot(1,r); l=1+4*r*r/3
    for coef in [-.25,.25,.75]:
        f=lambda q:1/(q*q+w*w)+coef*(q*q-r*r/3)/(q*q+w*w)**2
        g=lambda q:-coef*l/(q*q+w*w) # D*C after subtracting contact
        val=np.exp(-w*u)/(2*w)
        for tag,func,ex in [('C',f,val*(1+coef*(1-l*(1+w*u)/(2*w*w)))),('DC',g,-coef*l*val)]:
            v=quad(func,0,np.inf,weight='cos',wvar=u,epsabs=3e-12,limlst=400)[0]/np.pi
            rr.append([r,u,coef,tag,v,ex,abs(v-ex)])
run.save('Fourier','r u d kind direct analytic error',rr)
run.check('independent_time_integrals',run.metric('real_integral_error',max(x[-1] for x in rr))<2e-11)
# Exact conditional sector means for swapped 0,1; normalize anisotropic variance difference to one.
a=sp.symbols('a',real=True)
V=sp.Matrix([[a+int(i==j) for j in range(4)] for i in range(4)])
R=sp.eye(4);R.row_swap(0,1)
Q=V*R*V.T/4
x=sp.Matrix([1,-1,0,0])
run.check('exact_swap_negative_quadratic',sp.simplify((x.T*Q*x)[0])==-sp.Rational(1,2))
run.done()
