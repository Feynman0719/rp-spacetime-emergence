"""Probe the nonlocal transfer of an anisotropic tensor through a scalar four-point kernel.
No six- or eight-point completion is assumed. 4D, two normal classes and both exchange signs.
"""
from radial import *
import sympy as sp
R=Run("N4-exchange",614406)
# Exact local jet identity using D applied to f, x_a f, x_a^2 f
x,z=sp.symbols('x z')
r=x+z/2;s=x-z/2
f=sp.Function('f')
expr=sp.expand(r*s-(r*r+s*s)/2)
R.check('jet_0',expr.subs(z,0)==0)
R.check('jet_2',-sp.diff(expr*f(r)*f(s),z,2).subs(z,0)==f(x)**2)
mE=1.35
# Mixed two-pair angular integral, rotated axis or coordinate swap.
def run(nu,L,kind,N):
    d=2*L
    r,t=mesh([0,.32*b0,.66*b0,.88*b0,b0],N+12);f=bump(r,b0,nu)[0]
    lam,q=mesh([4.,5.],N//2+2)
    m=np.sqrt(lam)
    h=[]
    for j in range(3):
        h.append((4*pi*pi/(2**j*m**(1+j)))*np.einsum('i,ji->j',r**(j+2)*t*f,iv(1+j,m[:,None]*r)))
    y,v=mesh([0,.5,1.5,4.,9.,20.,38.,68.],N)
    xi,u=roots_legendre(4)
    E=np.sqrt(lam[:,None]+y**2)
    wt=w0*q[:,None]*(lam[:,None]-1)**2*y**2*v*np.exp(-d*E)/(4*pi**2*E)
    h0,h1,h2=[p[:,None] for p in h]
    result=np.zeros((5,5),complex)
    for a,c in zip(xi,u):
        z1,z2=(-E,1j*a*y+E*0) if kind==0 else ((-E+1j*a*y)/np.sqrt(2),(E+1j*a*y)/np.sqrt(2))
        M=np.stack([h0+0*E,2*h1*z1,2*h1*z2,2*h1+4*h2*z1**2,2*h1+4*h2*z2**2])
        result+=np.einsum('iab,jab,ab->ij',M.conj(),M,wt*c/2)
    assert np.max(abs(result.imag))<1e-16
    Q=result.real
    P=np.zeros((2,5,5))
    for j in (0,1):
        P[j,j+1,j+1]=1.;P[j,0,3+j]=P[j,3+j,0]=-.5
    wick=2*np.einsum('aij,bkl,ik,jl->ab',P,P,Q,Q)
    # exact for disjoint radial balls by the mean-value property for Yukawa's kernel
    U=form(r,t,f*f,np.array([mE]))[0]**2*G(mE,d)
    Y=np.eye(2) if kind==0 else np.fliplr(np.eye(2))
    return Q,wick,U*Y
rows=[];points=[];checks=[];matrix=[];nr=[]
p=np.array([1.,-1.])/np.sqrt(2)
for nu in (0.,2.,4.,6.,8.,10.,12.,16.,20.,24.,32.,48.,64.,96.):
    field=Field(nu=nu,nm=20,nr=1024)
    for L in (.75,1.,2.):
        for kind in (0,1):
            H,W,E=run(nu,L,kind,62)
            h,A,B=run(nu,L,kind,40)
            Q=field.cross(2*L)[0,0]
            checks.append([nu,L,kind,abs(Q-H[0,0]),np.max(abs(W-A)),np.max(abs(E-B)),np.linalg.eigvalsh(H)[0]])
            for g in (1.e-2,1.e-5,1.e-8,-1.e-5,0.):
                Gt=W+g*E
                z=np.linalg.eigvalsh(Gt)
                a=np.einsum('i,ij,j->',p,W,p);b=np.einsum('i,ij,j->',p,E,p)
                rows.append([nu,L,kind,g,a,b,a+g*b,*z])
                if g==1.e-5 and L==1. and nu in (0.,12.,48.):
                    points.append([nu,kind,*Gt.ravel(),z[0]])
                    for i in range(5):
                        for j in range(i+1):matrix.append([nu,kind,i,j,H[i,j]])
R.save('exchange','nu L class k wick coefficient difference min max',rows)
R.save('two_by_two','nu class G00 G01 G10 G11 min',points)
R.save('linear','nu class i j val',matrix)
R.save('refinement','nu L class kl_00 wick transfer linear_min',checks)
R.check('cross_convergence',R.metric('other_quadrature_max',max(row[3] for row in checks))<1.e-15)
R.check('linear_positive_roundoff',min(row[6] for row in checks)>-1.e-16)
R.check('quadrature_refinement',R.metric('grid_shift',max(max(row[4:6]) for row in checks))<1.e-12)
R.check('axis_swap_exact_sign',all(a[5]*(-1 if a[2] else 1)>0 for a in rows))
R.check('free_control',min(r[7] for r in rows if not r[3])>-1.e-16)
R.check('positive_axis',min(r[7] for r in rows if r[3]>0 and not r[2])>0.)
R.check('negative_swap',max(r[7] for r in rows if r[3]>0 and r[2] and r[0]>=48.)<0.)
R.check('opposite_coupling',max(r[7] for r in rows if r[3]<0 and r[0]>=48.)<0.)
for row in points:R.say('test',*row)
R.done()
