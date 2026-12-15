"""Finite reflection tests. Sym^2_0 inside R^4 tensor R^4, and exact phase enumeration."""
from bench import *
import sympy as sp
from fractions import Fraction as F
from itertools import combinations,product
run=Run('T',614101)
u=[sp.eye(4)[:,i] for i in range(4)]
def ref(n):return sp.eye(4)-2*n*n.T/n.dot(n)
def lift(a):return sp.kronecker_product(a,a)
def v(a,b):return sp.kronecker_product(a,b)
def P(x):return x*x.T/x.dot(x)
dl=[v(x,x) for x in u]
T=P(sum(dl,sp.zeros(16,1)))
Pd=sum([P(x) for x in dl],sp.zeros(16))-T
Po=sum([P(v(x,y)+v(y,x)) for x,y in combinations(u,2)],sp.zeros(16))
K=2*Pd+Po; Dt=[u[0]]+[u[j]-u[j+1] for j in range(3)]
run.check('positive_traceless_contact', Pd*Po==sp.zeros(16) and Pd**2==Pd and Po**2==Po and K.rank()==9 and K*T==sp.zeros(16))
run.check('B4_exact',all(K==lift(ref(n))*K*lift(ref(n)) for n in Dt))
R=sp.eye(4);R[:2,:2]=sp.Matrix([[1,-1],[1,1]])/sp.sqrt(2)
def fro(A):return sp.simplify(sp.trace(A.H*A))
run.check('continuous_defect_squared_two',fro(K-lift(R)*K*lift(R).T)==2)
basis=[]; tab=[]
for i,j in combinations(range(4),2):
    a,b=u[i],u[j]
    z1,z2=v(a,a)-v(b,b),v(a,b)+v(b,a)
    basis.extend([z1,z2]); U=P(z1)+P(z2)
    J,H=lift(ref(a)),lift(ref(a-b))
    tab.append((i,j,U.rank(),fro((J+H)*U),fro((H*J+sp.eye(16))*U)))
run.save('planes','i j dimension opposite_defect2 rotation_defect2',tab)
run.check('Jm_equals_minus_Jn_six_planes',all(x[3]==x[4]==0 for x in tab))
run.check('planes_span_Sym0',sp.Matrix.hstack(*basis).rank()==9)
tab=[]
for angle,a,b,c in [(45,u[0],u[1],u[2]),(60,(u[0]-u[1])/sp.sqrt(2),
                         (u[0]+u[1]-2*u[2])/sp.sqrt(6),u[3])]:
    d=(u[0]+u[1]+u[2])/sp.sqrt(3) if angle==60 else u[3]
    z=(a-sp.I*b)/sp.sqrt(2)
    for idx,h in enumerate([c,d]):
        tab.append((angle,'2_minus1_transverse'+str(idx),fro(v(z,z).H*K*(v(z.conjugate(),h)+v(h,z.conjugate()))/sp.sqrt(2))))
    tab.append((angle,'2_to_minus2',fro(v(z,z).H*K*v(z.conjugate(),z.conjugate()))))
run.save('jzero','degrees block squared_modulus',tab)
run.check('both_resonances_nonzero',tab[2][-1]==sp.Rational(1,4) and tab[4][-1]==sp.Rational(2,9))
# Compare full Wick Gram, 1, X, X^2 and mixed monomials. Positive-side
# variables independent of their negative-side images for white noise.
rows=[]
for group in ['B4','other']:
 for j,n in enumerate(Dt if group=='B4' else [2*u[0]+u[1]]):
    J=lift(ref(n))
    # Work on all 16 tensor coordinates (the antisymmetric ones have zero variance).
    vec=lambda A:np.r_[1,np.zeros(16),np.array(A,float).ravel()]
    x,y=vec(K),vec(J*K*J)
    G=np.outer(y,x); gram=(G+G.T)*.5
    rows.append((group,j,norm(x-y),norm(G-G.T),float(np.linalg.eigvalsh(gram)[0]),np.linalg.matrix_rank(G)))
run.save('white_Wick','group index vacuum_defect Q_skew min_symmetric rank',rows)
run.check('full_B4_cross_gram_control',all(r[3]==0 and r[4]>-1e-11 and r[5]==1 for r in rows[:-1]) and rows[-1][3]>1)
# Congruent basis on a two-dimensional plane. All signed trial residues have opposite norms.
rows=[]
for _ in range(32):
    x=run.rng.normal(size=(2,2)); x=x@x.T
    lam=np.linalg.eigvalsh(x)
    rows.append((lam[0],lam[1],np.linalg.eigvalsh(-x)[0],norm(x)))
run.save('opposite','min plus_max minus_min norm',rows)
run.check('opposite_nonzero_residue_fails',all(r[2]<0 for r in rows))
rows=[]
for L in (1,2):
 for j,a,b in product(range(-2,3),range(-L,L+1),range(-L,L+1)):
    u0=abs(a-b-j)
    angles=['all'] if u0==0 else sorted({F(k,u0) for k in range(1,u0) if 2*k<u0})
    for q in angles:rows.append((L,j,a,b,a-b,str(q)))
run.save('resonances','maxweight j a b difference beta_div_pi',rows)
run.check('low_spin_full_alias_set',{(j,d,q) for L,j,a,b,d,q in rows if L==1 and j>=0 and q!='all'}==
           {(1,-2,'1/3'),(2,-2,'1/4'),(2,-1,'1/3')})
run.check('spin2_j0_alias_set',{(d,q) for L,j,a,b,d,q in rows if L==2 and j==0 and q!='all'}==
          {(4,'1/4'),(-4,'1/4'),(3,'1/3'),(-3,'1/3')})
# Exact Pin matrices; verify all signs, powers, conjugations.
from sympy.physics.matrices import msigma
def gamma(A):return sp.zeros(2).row_join(A.H).col_join(A.row_join(sp.zeros(2)))
g=[gamma(x) for x in [sp.eye(2)]+[sp.I*msigma(i) for i in [1,2,3]]]
J=[sum([n[i]*g[i] for i in range(4)],sp.zeros(4))/sp.sqrt(n.dot(n)) for n in Dt]
tab=[]
for i,j in combinations(range(4),2):
    h=4 if (i,j)==(0,1) else (3 if j==i+1 else 2)
    for s in product([-1,1],repeat=4):
        X=sp.simplify((s[i]*s[j]*J[i]*J[j])**h)
        e=(1 if h==3 else -1)*(s[i]*s[j])**h
        tab.append((i,j,h,*s,e,fro(X-e*sp.eye(4))))
run.save('pin','i j order s0 s1 s2 s3 sign defect',tab)
run.check('Pin_96_exact',all(x[-1]==0 for x in tab))
run.done()
