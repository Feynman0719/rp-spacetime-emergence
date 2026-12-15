"""Coxeter harmonic characters, tensor Hessian examples and higher growth tests."""
from bench import *
from itertools import product
import sympy as sp
R=Run("3-growth",614213)
def mat(a,b):return np.einsum('ij,j...->i...',a,b)
def key(A):return tuple(np.rint(A.ravel()*1e7).astype(int))
def gen(m):
    Gram=np.eye(4)
    edges=[(i,i+1,k) for i,k in enumerate(m)] if m else [(0,i,3) for i in range(1,4)]
    for i,j,k in edges:Gram[i,j]=Gram[j,i]=-np.cos(np.pi/k)
    normals=np.linalg.cholesky(Gram)
    return normals,[refl(n) for n in normals]
def group(gens,n):
    I=np.eye(4); todo=[I]; d={key(I):I}
    while todo:
        g=todo.pop()
        for a in gens:
            b=mat(g,a);k=key(b)
            if k not in d:
                d[k]=b;todo.append(b)
                if len(d)>n:raise ArithmeticError("group order")
    return np.stack(list(d.values()))
def characters(W):
    x=np.trace(W,axis1=1,axis2=2)
    y=(x*x-np.einsum('kij,kji->k',W,W))/2
    det=np.linalg.det(W)
    c=[np.ones_like(x)]; h=[]
    for k in range(1,15):
        z=sum(a*c[k-j] for j,a in enumerate([None,x,-y,det*x,-det]) if 0<j<=k)
        c.append(z); h.append(np.mean(z-(c[k-2] if k>1 else 0.)))
    return h
# Hessian of sum over orbit of the degree-d powers, with trace removed.
def Hess(orb,p,d):
    w=np.einsum('ij,j->i',orb,p)
    M=np.einsum('i,ij,ik->jk',w**(d-2),orb,orb)/len(orb)
    return M-np.eye(4)*np.trace(M)/4
sets=[('A4',[3,3,3],120,3,4),('B4',[4,3,3],384,4,4),('D4',None,192,4,4),('F4',[3,4,3],1152,6,6),('H4',[5,3,3],14400,12,12)]
tab=[];chars=[];grams=[];growth=[]
for name,edge,size,d,even in sets:
    normals,gens=gen(edge);W=group(gens,size)
    h=characters(W)
    first=next(i for i,x in enumerate(h,1) if x>.5)
    ev=next(i for i,x in enumerate(h,1) if x>.5 and not i%2)
    R.check('degrees_'+name,len(W)==size and first==d and even==ev and max(abs(x-round(x)) for x in h)<1e-8)
    for i,x in enumerate(h,1): chars.append([name,i,x,round(x)])
    if name in ('A4','D4'):v=unit(np.linalg.solve(normals,np.eye(4)[3]))
    else:v=normals[0]
    points=np.einsum('kij,j->ki',W,v)
    _,ix=np.unique(points.round(7),axis=0,return_index=True);orb=points[ix]
    p=unit(R.rng.normal(size=4));g=np.linalg.qr(R.rng.normal(size=(4,4)))[0]
    H=lambda x:Hess(orb,x,d)
    C=lambda x:np.outer(H(x),H(x))/(1+x@x)
    def dist(a):
        K=np.kron(a,a)
        return norm(C(mat(a,p))-mat(mat(K,C(p)),K.T))/norm(C(p))
    werr=max(map(dist,gens))
    # Null cone: the numerator cannot be a contact if the rotated difference is nonzero at p^2=-1.
    off=dist(g)
    R.check('anisotropy_'+name,werr<1e-8 and off>1e-6 and abs(np.trace(H(p)))<1e-12)
    tab.append([name,len(W),len(orb),first,ev,werr,off,d-3])
    for rad in [2.,8.,32.,128.]:
        rr=norm(C(p*rad))/norm(C(p))
        predict=2*rad**(2*d-4)/(1+rad**2)
        growth.append([name,rad,rr,predict,abs(rr/predict-1)])
    for j,(n,J) in enumerate(zip(normals,gens)):
        k=p-(p@n)*n;omega=np.hypot(1,norm(k));z=k-1j*omega*n
        h=H(z).ravel()
        G=mat(np.kron(J,J),np.outer(h,h))
        grams.append([name,j,norm(G-np.outer(h.conjugate(),h))/norm(G),psd_min(G)])
R.save('systems','W size orbit d2 first_even defectW defectO exponent_s',tab)
R.save('multiplicities','W ell mean rounded',chars)
R.save('pole','W index factorization_error relative_eig',grams)
R.save('growth','W radius ratio predicted rel_error',growth)
R.check('pole_psd',max(x[-2] for x in grams)<1e-9 and min(x[-1] for x in grams)>-1e-10)
R.check('growth_power',max(x[-1] for x in growth)<1e-11)
# Exact projected B4 Hessian test: D(p) components on a plane.
x,y=sp.symbols('x y',real=True);p=sp.Matrix([x,y,0,0])
d=lambda p:sp.Matrix([t*t-p.dot(p)/4 for t in p])
U=sp.diag(1,1,1,1);U[:2,:2]=sp.Matrix([[1,-1],[1,1]])/sp.sqrt(2)
w=U*p
R.check('B4_not_contact',sp.simplify(d(w).dot(d(w))-d(p).dot(d(p))).subs({x:sp.I,y:0})==-sp.Rational(1,2))
# Angular degree of the projected Hessian covariance for B4.
angles=np.arange(128)*2*np.pi/128
v=np.array([[np.cos(t)**2-.25,np.sin(t)**2-.25,-.25,-.25] for t in angles])
y=np.einsum('ij,ij->i',v,v)
L=np.abs(np.fft.rfft(y))/len(y)
R.save('B4_fourier','j amplitude',list(enumerate(L)))
R.check('fourth_mode',abs(L[4]-1/8)<1e-14 and max(L[5:])<1e-14)
R.done()
