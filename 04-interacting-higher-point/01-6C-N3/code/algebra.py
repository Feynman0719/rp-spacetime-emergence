"""Independent exact checks of support geometry, normal derivatives and on-shell ideals."""
from bench import *
from itertools import combinations, combinations_with_replacement as cr, product
from math import comb,prod
import sympy as sp
R=Run('N3-algebra',614307)
# Indicator of the upper of two distinct axis levels; fix point 0 in the lower set.
rows=[]
for d in range(3,11):
    r=d//2
    bits=[] if d%2 else [sum(1<<j for j in q) for q in combinations(range(1,d),r)]
    n=1+len(bits)
    def good(x,y):
        w=[((x>>j)&1)+((y>>j)&1) for j in range(d)]
        a=min(w);b=max(w)
        return a==b or (len(set(w))==2 and w.count(a)==w.count(b))
    test=[int(good(x,y)) for x,y in product([0]+bits,repeat=2)]
    J=np.array(test).reshape(n,n)
    actual=np.sum(J)
    R.check('equipartition_pairs_'+str(d),actual==1+3*len(bits))
    N=0;ok=0
    if d<=8:
        for v in cr(range(n),4):
            N+=1
            if all(J[a,b] for a,b in combinations(v,2)):ok+=1
        R.check('exhaustive_orbits_'+str(d),ok==1+4*len(bits) and N==comb(n+3,4))
    rows.append([d,n,n*n,actual,N,ok,n**4,1+15*len(bits)])
R.save('geometry','arity axis_types pairs accepted_pairs enumerated4_orbits accepted4_orbits ordered4 implied_accepted4',rows)
def power(maxd):return [x for x in product(range(maxd+1),repeat=4) if sum(x)<=maxd]
k=sp.symbols('k0:4')
prime=10009
assert sp.isprime(prime)
ii=int(sp.sqrt_mod(prime-1,prime))
def modular(A):
    # Check rank over F_p with integer arithmetic; a nonzero minor lifts.
    A=np.asarray(A,dtype=np.int64).copy()%prime
    u=0
    for c in range(A.shape[1]):
        test=np.flatnonzero(A[u:,c])
        if len(test)==0:continue
        v=u+test[0]
        A[[u,v]]=A[[v,u]]
        A[u]=(A[u]*pow(int(A[u,c]),-1,prime))%prime
        A[u+1:]=(A[u+1:]-A[u+1:,c,None]*A[u:u+1])%prime
        u+=1
        if u>=len(A):break
    return u
def mul(X,Y):
    Z={}
    for a,u in X.items():
        for b,v in Y.items():
            d=tuple(x+y for x,y in zip(a,b)); Z[d]=(Z.get(d,0)+u*v)%prime
    return {k:v for k,v in Z.items() if v}
zero=(0,0,0,0)
def make(masses,z):
    pol={zero:1}
    for la in masses:
        q={zero:la+sum(x*x for x in z)}
        for j,a in enumerate(z):
            q[tuple(int(j==i) for i in range(4))]=-2*a
            q[tuple(2*int(j==i) for i in range(4))]=1
        pol=mul(pol,q)
    return pol
def reduce(f,P,L):
    rem=f.copy()
    while rem:
        v=max(rem)
        if v[0]<2*L:break
        a=(v[0]-2*L,*v[1:])
        for w,u in mul(P,{a:rem[v]}).items():
            t=(rem.get(w,0)-u)%prime
            if t:rem[w]=t
            elif w in rem:del rem[w]
    return rem
rows=[]
for masses in [(0,),(1,),(0,1),(1,4),(0,1,4)]:
    P=make(masses,zero);l=len(masses);bs=power(2*l-2)
    for z in [zero,(1,0,0,0),(1,ii,0,0),(1,3,7,9),(0,0,0,2*ii)]:
        W=make(masses,z)
        rem=[reduce(mul(W,{b:1}),P,l) for b in bs]
        ind=sorted(set().union(*(set(x) for x in rem)))
        rank=0 if not ind else modular([[p.get(i,0) for p in rem] for i in ind])
        rows.append(['-'.join(map(str,masses)),*z,sum(x*x for x in z)%prime,len(bs),len(ind),rank])
R.save('symbol','masses z0 z1 z2 z3 z_squared_mod columns nonzero_rows rank_mod_10009',rows)
R.check('normal_operator_nonzero_injective',all(q[-1]==(q[-3] if any(q[1:5]) else 0) for q in rows))
extended=[]
for deg in [1,3,5,7]:
    bs=[x for x in power(deg) if x[0]<2]
    P=make([1],zero)
    for z in [zero,(1,ii,0,0),(1,3,7,9),(0,0,0,2*ii)]:
        W=make([1],z)
        rem=[reduce(mul(W,{b:1}),P,1) for b in bs]
        ind=sorted(set().union(*(set(x) for x in rem)))
        rank=0 if not ind else modular([[p.get(i,0) for p in rem] for i in ind])
        extended.append([deg,*z,len(bs),len(ind),rank])
R.save('symbol_high','quotient_degree z0 z1 z2 z3 columns nonzero_rows rank_mod_10009',extended)
R.check('high_normal_remainders',all(x[-1]==(x[-3] if any(x[1:5]) else 0) for x in extended))
# Four-point B4-invariant symmetric quartics and test constraints. 0 denoting the temporal component.
def shellvec():
    x=[sp.Rational(int(i),10) for i in R.rng.integers(-4,5,size=3)]
    r=sum(y*y for y in x)
    return [(1+r)*sp.I/(1-r)]+[2*y/(1-r) for y in x]
def integer():return list(map(int,R.rng.integers(-5,6,size=4)))
def conserve(v):return [[-sum(x) for x in zip(*v)]]+v
def features(v):
    norms=[sum(i*i for i in h) for h in v]
    t=sum(norms)
    return [1,t,t*t,sum(i*i for i in norms),
        sum(sum(x*y for x,y in zip(a,b))**2 for a,b in combinations(v,2)),
        sum(y**4 for a in v for y in a),sum(sum(y*y for y in a)**2 for a in zip(*v)),
        sum(prod(a) for a in zip(*v))]
def exact(M):return sp.Matrix(M).rank()
def cubic(v,h):
    # A third finite difference. Independent of direction and offset if a polynomial has degree <=2.
    u=[]
    for z in range(4):
        w=[[x+z*y for x,y in zip(v[0],h)],[x-z*y for x,y in zip(v[1],h)],v[2],v[3]]
        u.append(features(w))
    return [a-3*b+3*c-d for a,b,c,d in zip(*u)]
gen=[];der=[];one=[];two=[];rs=[]
for j in range(20):
    p=conserve([integer(),integer(),integer()])
    y=conserve([shellvec() for _ in range(3)])
    z=conserve([integer(),shellvec(),shellvec()])
    assert all(sp.simplify(sum(t*t for t in h)+1)==0 for h in y[1:]+z[2:])
    gen.append(features(p));der.append(cubic(p,integer()));one.append(features(y));two.append(features(z))
for name,M in [('ambient',gen),('two_leg_degree',der),('three_shell',one),('two_shell',two),
               ('degree_and_three_shell',der+one),('degree_and_two_shell',der+two)]:
    rank=exact(M);rs.append([name,len(M),len(M[0]),rank,len(M[0])-rank])
allrows=[[tag,i,*map(str,x)] for tag,G in [('general',gen),('degree',der),('three',one),('two',two)] for i,x in enumerate(G)]
R.save('quartic_samples','kind index unit sum_s sq_sum_s sum_s2 gram2 sum_p4 axis2 diagonal_vertex',allrows)
R.save('quartic_rank','test rows nominal_columns exact_rank nullity',rs)
R.check('quartics_no_survivor',rs[-2][3]==rs[0][3] and rs[-1][3]==rs[0][3])
# A formal completion V=sum_i H_i prod_{j!=i} D_j versus the proposed V.
tests=[]
for j in range(14):
    z=conserve([integer(),shellvec(),shellvec()])
    L=[1+sum(i*i for i in a) for a in z]
    H=[sum(i**4 for i in a)-(l-1)**2/2 for a,l in zip(z,L)]
    u=sp.simplify(sum(x*prod(L[:i]+L[i+1:]) for i,x in enumerate(H)))
    w=sp.simplify(sum(prod(a) for a in zip(*z)))
    tests.append([j,str(u),str(w)])
R.save('pair_ideal','sample contact directed',tests)
R.check('two_shell_comparison',all(x[1]=='0' for x in tests) and any(x[2]!='0' for x in tests))
R.done()
