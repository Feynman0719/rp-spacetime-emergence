"""Independent Coxeter and matrix checks, using simple-root coordinates."""
from bench import *
import sympy as sy
from itertools import combinations
run=Run('Coxeter',614103)
rows=[]; roots=[]
for key,chain,gcount in [('A4',(3,3,3),20),('B4',(4,3,3),32),
                         ('D4',None,24),('F4',(3,4,3),48),('H4',(5,3,3),120)]:
    edges=[(i,i+1,m) for i,m in enumerate(chain)] if chain else [(0,i,3) for i in range(1,4)]
    # 2 times the Gram matrix, with entries 0,2,-1,-sqrt(2),-phi.
    # Store a+b*z as (a,b), z^2=u+v*z. For A,D only b=0 occurs.
    u,v=(1,1) if key=='H4' else (2,0)
    z=(sy.sqrt(5)+1)/2 if v else sy.sqrt(2)
    B=2*sy.eye(4)
    for i,j,m in edges:B[i,j]=B[j,i]=-1 if m==3 else -z
    def move(t,i):
        w=list(t)
        a,b=w[2*i:2*i+2]; a,b=-a,-b
        for j,k,m in edges:
            if i not in (j,k):continue
            h=j+k-i; c,d=t[2*h:2*h+2]
            if m>3:c,d=u*d,c+v*d
            a+=c;b+=d
        w[2*i:2*i+2]=[a,b]
        return tuple(w)
    todo=[tuple(int(k==2*i) for k in range(8)) for i in range(4)]
    seen=set(todo)
    while todo:
        t=todo.pop()
        for i in range(4):
            t1=move(t,i)
            if t1 not in seen:
                seen.add(t1);todo.append(t1)
                assert len(seen)<=gcount
    for t in sorted(seen):roots.append([key,*t])
    d=sy.symbols('d0:10'); X=sy.zeros(4)
    for a,(i,j) in zip(d,[(i,j) for i in range(4) for j in range(i,4)]):X[i,j]=X[j,i]=a
    equations=[]
    for i in range(4):
        R=sy.eye(4)-sy.eye(4)[:,i]*B[i,:]
        equations+=list((R.T*X*R-X).applyfunc(sy.expand))
    rank=sy.linear_eq_to_matrix(equations,d)[0].rank()
    minors=[sy.simplify(B[:n,:n].det()/2**n) for n in range(1,5)]
    rows.append((key,len(seen),gcount,10-rank,*map(str,minors)))
    run.check(key+'_orbit_and_metric',len(seen)==gcount and rank==9 and all(m.is_positive for m in minors))
run.save('systems','type roots expected invariant_dimension G1 G2 G3 G4',rows)
run.save('roots','type a0 b0 a1 b1 a2 b2 a3 b3',roots)
# General matrices X(p) need not already satisfy Clifford relations.
def rand(n):return run.rng.normal(size=(n,n))+1j*run.rng.normal(size=(n,n))
def uni(n):return np.linalg.qr(rand(n))[0]
def phi(A,B):return A@adj(B)+B@adj(A)
rows=[]
for i in range(32):
    C,M,E,B,V=[rand(5) for _ in range(5)];U=uni(5)
    rows.append((i,err(phi(C@adj(U),B@adj(U)),phi(C,B)),
                 err((M@adj(U))@(U@adj(V)),M@adj(V)),
                 err(phi(C@adj(E),B@adj(E)),phi(C,B))))
run.save('rebase','sample phi_error product_error nonunitary_control',rows)
run.check('right_rebase',max(max(x[1:3]) for x in rows)<1e-13 and min(x[3] for x in rows)>1e-2)
rows=[]
for h in range(-9,10):
    U=np.zeros((4,4),complex);U[:2,:2]=uni(2);U[2:,2:]=uni(2)
    P=np.diag([1.,1.,2.,2.]); W=P@U; S=rand(4)
    S1=np.linalg.matrix_power(np.linalg.inv(W),h)@S@np.linalg.matrix_power(adj(W),h)
    H=np.linalg.matrix_power(adj(U),h)
    S2=H@np.linalg.matrix_power(P,-h)@S@H@np.linalg.matrix_power(P,h)
    rows.append((h,err(S1,S2),norm(S1[:2,2:])/norm(S[:2,2:]),2.**h))
run.save('powers','h rel_error ratio expected',rows)
run.check('commuting_powers',max(max(r[1],abs(r[2]/r[3]-1)) for r in rows)<2e-14)
x,y,X,Y=sy.symbols('x y X Y',real=True)
D=sy.Matrix([[sy.Rational(9,8)*a*b-sy.Rational(3,4)*c*d for b,d in [(x,X),(y,Y)]] for a,c in [(x,X),(y,Y)]])
run.check('two_exponential_det',sy.expand(D.det()+sy.Rational(27,32)*(x*Y-y*X)**2)==0)
r=sy.Symbol('r',real=True)
# squared spatial norm on the unit sphere
v=(sy.Rational(25,16)-r/2)**2+r*(1-r)/4
run.check('two_helicity_det',sy.simplify(v.diff(r)+sy.Rational(21,16))==0 and v.subs(r,1)==sy.Rational(17,16)**2)
run.done()
