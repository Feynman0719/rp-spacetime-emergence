"""Orthogonal reflections, test labels, symmetric two-point B, and an antilinear caveat."""
from bench import *
import sympy as s
R=Run('2-boson',614212)
I=s.eye(2);Z=s.diag(1,-1);X=s.Matrix([[0,1],[1,0]])
R.check('real_involutions',Z*X+X*Z==s.zeros(2) and Z**2==X**2==I)
a,b,c=s.symbols('a b c',real=True);U=s.Matrix([[a,b],[b,c]])
constraints=list(X.T*U*X-U)+list(Z.T*U*Z-U)
R.check('constant_fibre_B',s.linsolve(constraints,[a,b,c])==s.FiniteSet((c,0,c)))
V=X;W=s.I*Z
u=s.Matrix([1-s.I,1+s.I])
B=u*u.T
R.check('ordinary_anticommutator',V*W+W*V==s.zeros(2))
R.check('antilinear_commutes',V*W.conjugate()==W*V.conjugate() and W*W.conjugate()==I)
R.check('bosonic_B',B.T==B and B.rank()==1)
R.check('positive_pullback',all((T.T*B-u.conjugate()*u.T).applyfunc(s.simplify)==s.zeros(2) for T in [V,W]))
R.check('complex_full_counterexample',all((T.T*u-u.conjugate()).applyfunc(s.simplify)==s.zeros(2,1) for T in [V,W]))
rows=[]
for j in range(64):
    t=R.rng.uniform(.01,2,4); w=R.rng.uniform(.5,3)
    H=np.exp(-w*np.add.outer(t,t))/(2*w)
    F=R.rng.normal(size=8)+1j*R.rng.normal(size=8)
    for i,(A,M) in enumerate([(Z,X),(X,Z)]):
        Q=np.kron(H,np.array(A,float));T=np.kron(np.eye(4),np.array(M,float))
        G=np.einsum('ij,j->i',T,F.conjugate())
        f=np.einsum('i,ij,j->',F.conjugate(),Q,F)
        g=np.einsum('i,ij,j->',G.conjugate(),Q,G)
        eig=np.linalg.eigvalsh(Q)
        rows.append([j,i,w,f.real,g.real,abs(g+f.conjugate()),eig[0],eig[-1]])
R.save('orthogonal','sample label omega Q Qref error min max',rows)
R.check('Q_changes_sign',R.metric('max_sign_error',max(r[5] for r in rows))<1e-12)
R.check('indefinite',all(r[-2]<0<r[-1] for r in rows))
R.say('Complex symmetric B=',B,'V=',V,'W=',W,'G=',s.simplify(V.T*B))
R.done()
