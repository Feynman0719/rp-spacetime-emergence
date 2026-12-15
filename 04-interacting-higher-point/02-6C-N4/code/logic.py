"""Algebraic and geometric stress tests for the proof.
These finite tests check identities and conventions, not a theorem about arbitrary measures.
"""
from bench import *
from itertools import combinations_with_replacement, permutations, product
import sympy as sp
from math import comb
R=Run('N4-logic',614408)
x,z,y,D=sp.symbols("x z y D")
proj=[];bp=[];dis=[]
for b in (1,2,3,5,8,10,16,24):
    Z=sp.integrate((1-x*x)**(b-1),x)
    p=sp.Poly((Z-Z.subs(x,-1))/(Z.subs(x,1)-Z.subs(x,-1)),x)
    plus=sp.rem(p,sp.Poly((x+1)**b,x)).is_zero
    minus=sp.rem(1-p,sp.Poly((1-x)**b,x)).is_zero
    r=sp.expand(p.as_expr()+p.as_expr().subs(x,-x)-1)
    proj.append([b,p.degree(),int(plus),int(minus),int(r==0),str(p.LC())])
for l in range(1,14):
    # polynomial Bezout identity with two powers of relatively shifted z
    q=2*l-1
    w=sum(comb(q,i)*z**i*(D-z)**(q-i) for i in range(l,q+1))
    v=sum(comb(q,i)*z**i*(D-z)**(q-i) for i in range(l))
    bp.append([l,q,int(sp.expand((w+v)-D**q)==0),
               int(sp.rem(w,z**l,z)==0),int(sp.rem(v,(D-z)**l,z)==0)])
R.save('projector','B degree left right partition leading',proj)
R.save('bezout','l order exact first second',bp)
R.check('projector_zeros',all(r[1]==2*r[0]-1 and r[2:5]==[1]*3 for r in proj))
R.check('bezout',all(r[2:]==[1]*3 for r in bp))
# Finite Laurent expansion as rational functions: asymptotic model p=R e+eta.
# At negative R the projected center swaps. Track the degree at infinity exactly.
for b in (3,6,9):
    Z=sp.integrate((1-x*x)**(b-1),x)
    p=sp.Poly((Z-Z.subs(x,-1))/(Z.subs(x,1)-Z.subs(x,-1)),x)
    for side,branch,sign in product([-1,1],[0,1],[1,-1]):
        # degree after setting y=1/R at 0. Shape is polynomial in y.
        eta=sp.Rational(2,7);eP=sp.Rational(1,3);H=sp.Rational(3,5)
        P=side*(1+eta*y+y**2*sp.Rational(5,7))
        Q=side*(1+(eta-eP)*y+sp.Rational(13,17)*y**2)
        centre=P if not branch else H*y-Q
        f=sp.Poly(p.as_expr().subs(x,sign*centre),y)
        leading=min(v[0] for v in f.as_dict())
        active=(side*(1-2*branch)==sign)
        near=centre-sign*(1+eta*y)-(H-sign*eP)*y*int(branch==1)
        shift=min(v[0] for v in sp.Poly(near,y).as_dict())
        dis.append([b,side,branch,sign,int(active),leading,shift])
R.save('laurent','B side branch projection active leakage shift_plus_one',dis)
R.check('laurent_signs',all((r[5]==0 and r[6]==2) if r[4] else r[5]>=r[0] for r in dis))
# A polynomial identity for each gap: after exchanging the labels, apply the same map twice.
gaps=[]
for n in range(3,19):
    Dm=np.zeros((n-1,n),dtype=int)
    for i in range(n-1):Dm[i,i]=-1;Dm[i,i+1]=1
    for j in range(n-1):
        M=np.eye(n-1,dtype=int);M[j,j]=-1
        if j>0:M[j-1,j]=1
        if j<n-2:M[j+1,j]=1
        a=Dm.copy();a[:,[j,j+1]]=a[:,[j+1,j]]
        gaps.append([n,j,int(np.max(abs(M@Dm-a))),int(np.max(abs(M@M-np.eye(n-1))))])
R.save('gaps','points swapped zero_err involution_err',gaps)
R.check('all_adjacent',max(max(t[-2:]) for t in gaps)==0)
# Plan a path for each equal-time pair. 0,1 are paired, distinct outside labels.
axes=np.eye(4)
from fractions import Fraction as Fr
# Use unnormalized integer normals. Every coordinate and sign test is rational.
A4=np.eye(4,dtype=int)
def drive(q):
    q=np.array([[Fr(int(z)) for z in row] for row in q],dtype=object)
    margins=[];moves=[]
    def step(n,group,d):
        I=np.array(sorted(group),int)
        J=np.array([k for k in range(len(q)) if k not in I],int)
        assert len(I) and len(J) and 0 not in I and 1 not in I
        u=q@n
        margin=u[J].min()-u[I].max()-max(0,d*int(n@n))
        assert margin>0
        margins.append(margin)
        q[I]+=n.astype(object)*d;moves.append((n,I,d))
        assert q[0,0]==q[1,0]
    old=len(q)
    for j in range(len(q)):
        E=sorted([k for k in range(2,len(q)) if q[k,0]<0],key=lambda k:q[k,0])
        if not E:break
        assert old>len(E)
        old=len(E)
        i=E[-1]
        def mingap():return np.min(np.diff(np.sort(q[1:,0])))
        dx=q[0,1:]-q[i,1:]
        if max(abs(dx))==0:
            n=A4[0]+A4[1];u=q@n
            group=[k for k,v in enumerate(u) if v<-abs(u[i])/5]
            step(n,group,-mingap()/10)
        dx=q[0,1:]-q[i,1:]
        v=int(np.argmax(abs(dx)))
        c=abs(dx[v])
        n=A4[0]+(1 if dx[v]>0 else -1)*A4[1+v]
        a=min(-q[i,0]/3,mingap()/8,c/(16*len(q)))
        step(A4[0],E,-q[i,0]-a)
        u=q@n;pts=np.sort(u[(u>=u[i]) & (u<=0)])
        l=int(np.argmax(np.diff(pts)))
        h=(pts[l]+pts[l+1])/2
        group=[k for k,v in enumerate(u) if v<h]
        step(n,group,Fr(9,5)*a)
        assert q[i,0]>0 and mingap()>0
    assert np.all(q[2:,0]>0)
    m=min(margins)
    return len(moves),float(m),str(m),float(np.min(q[2:,0]))
paths=[]
for n in (3,4,5,6,8,10,12,16,20):
    for kind in range(4):
        for j in range(40):
            u=min((j%(n-1))+1,n-2)
            q=R.rng.integers(-25,26,(n,4))
            q[:2]=0
            t=np.arange(1,n-1)*7
            t[:u]*=-1
            q[2:,0]=R.rng.permutation(t)
            if kind==1:q[:,1:]=0
            if kind==2:q[:,1]=-q[:,0];q[:,2:]=0
            if kind==3:q[2::2,1:]=0
            z=drive(q)
            paths.append([n,kind,j,*z])
R.save('paths','points family trial moves min_separation exact_min final_margin',paths)
R.check('tilted_paths',R.metric('smallest_separation',min(a[-3] for a in paths))>0)
# Symmetric 2-tensor signs and projection from +/- carrier pairs
def sym(v,w):return (np.outer(v,w)+np.outer(w,v))/2
signs=[]
for i in range(4):
    for j in range(i+1,4):
        U=(sym(axes[i],axes[i])-sym(axes[j],axes[j]))/np.sqrt(2)
        V=sym(axes[i],axes[j])*np.sqrt(2)
        for k,n in enumerate([axes[i],unit(axes[i]-axes[j])]):
            for l,H in enumerate([U,V]):
                a=(-1)**(k+l)
                r=refl(n)
                signs.append([i,j,k,l,a,norm(r@H@r-a*H)])
R.save('signs','i j swap offdiag sign error',signs)
R.check('tensor_signs',max(t[-1] for t in signs)<2.e-15)
# Separation of all even jet evaluations 0,2,4 with a rational Vandermonde
jets=[]
for k in (2,4,6):
    cols=[u for q in range(0,k+1,2) for u in combinations_with_replacement(range(4),q)]
    points=R.rng.integers(-8,9,(len(cols)+15,4))
    V=np.array([np.prod(points[:,c],axis=1,dtype=np.int64) if c else np.ones(len(points),np.int64) for c in cols],np.int64).T
    # rank over F_p is a rigorous lower bound on rank over the rationals.
    p=1000003;V=V%p; rank=0; mine=0
    for j in range(len(cols)):
        q=np.nonzero(V[rank:,j])[0]
        if not len(q):continue
        h=rank+q[0]
        V[[rank,h]]=V[[h,rank]]
        V[rank]=(V[rank]*pow(int(V[rank,j]),-1,p))%p
        V[rank+1:]=(V[rank+1:]-V[rank+1:,j,None]*V[rank])%p
        rank+=1
    jets.append([k,len(points),len(cols),p,rank])
R.save('jets','highest samples columns prime rank',jets)
R.check('jet_separation',all(t[2]==t[4] for t in jets) and sp.isprime(p))
R.done()
