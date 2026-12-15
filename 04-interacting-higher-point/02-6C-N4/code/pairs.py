"""Finite geometric certificates for the Q22 route. All sign decisions are integer.
The checks do not test analyticity of an arbitrary field.
"""
from bench import *
from itertools import product,combinations
R=Run('N4-pairs',432171)
E=np.eye(4,dtype=np.int64)
N=np.array(list(E)+[E[i]+s*E[j] for i,j in combinations(range(4),2) for s in (-1,1)])
H=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
def gap(v):
    w=np.sort(v,axis=-1)
    return w[...,2]-w[...,1]
# For a row with no strict median gap, count the sign choices that enforce it.
p=np.array([v for v in product(range(-2,3),repeat=4) if (sorted(v)[1:3]==[0,0])])
q=[]
for x in p:
    notnested=0; fail=0;both=0
    for y in p:
        if not (set(np.nonzero(x)[0])<=set(np.nonzero(y)[0]) or
                set(np.nonzero(y)[0])<=set(np.nonzero(x)[0])):
            notnested+=1
            sign=sum(gap(x+s*y)>0 for s in [-1,1])
            fail+=int(sign==0); both+=int(sign==2)
    q.append([*x,notnested,fail,both])
R.save('rows','r1 r2 r3 r4 nonnested failed two_signs',q)
R.metric('row_pairs',int(sum(x[4] for x in q)))
R.check('row_cover',len(q)==65 and all(x[5]==0 for x in q))
# Enumerate 89^3 triples (ternary plus eight long axes) in hadamard coordinates. Check against sorted real projections.
P=np.array(list(product([-1,0,1],repeat=4)),dtype=np.int64)
P=np.concatenate((P,3*E,-3*E))
n=len(P)
R.save('vectors','i w x y z',[[j,*z] for j,z in enumerate(P)])
X=np.einsum('ij,kj->ki',N,P)
G=np.abs(X); TAB=[]
toaudit=[];case=[0]*4
for a,A in enumerate(P):
    bs,cs=np.indices((n,n)).reshape(2,-1)
    B,C=P[bs],P[cs]
    D=np.stack([np.broadcast_to(A,B.shape),B,C],axis=1)
    sep=np.array([x for x in combinations(range(3),2)])
    keep=np.ones(len(D),dtype=bool)
    for j,k in sep:
        keep&=np.any(D[:,j]!=D[:,k],axis=1)&np.any(D[:,j]!=-D[:,k],axis=1)
    D=D[keep];bs=bs[keep];cs=cs[keep]
    Dp=np.abs(D@N.T)
    big=Dp>np.maximum(np.roll(Dp,1,axis=1),np.roll(Dp,2,axis=1))
    CEN=H@D
    measured=gap((CEN@N.T).transpose(0,2,1))
    w=np.sort(Dp,axis=1)
    assert np.all(measured==2*(w[:,2]-w[:,1]))
    St=big.any(axis=2);num=St.sum(axis=1)
    loc=St[:,0]
    special=(np.all(B[keep]==0,axis=1)|np.all(C[keep]==0,axis=1))
    direct=np.any(Dp[:,1]>Dp[:,2],axis=1)
    route=np.where(special,3,np.where(St[:,1],0,np.where(direct,1,2)))
    counts=[int(sum(loc&(route==k))) for k in range(4)]
    TAB.append([a,len(D),sum(special),*np.bincount(num,minlength=4),*counts])
    for r in range(4):
        ids=np.flatnonzero(loc&(route==r))
        case[r]+=len(ids)
        if not len(ids):continue
        for k in R.rng.choice(ids,min(len(ids),14),replace=False):
            toaudit.append((a,int(bs[k]),int(cs[k]),r))
R.save('triples','a distinct opposite_zero none one two three already direct detour diagonal',TAB)
R.check('separation',all(x[3]==0 for x in TAB))
R.metric('all_distinct',int(sum(x[1] for x in TAB)))
R.metric('counts',case)
R.check('all_routes_visited',min(case)>0)
# Path from a point of the open exterior to a large coordinate vector.
# Two segments, with one fixed signed facet positive on each whole segment.
def route_to(Y,Z,W,axis):
    b=np.maximum(abs(N@Z),abs(N@W));z=N@Y
    j=int(np.argmax(abs(z)-b));a=N[j]
    s=1 if z[j]*a[axis]>=0 else -1
    Y1=(20+10*max(np.max(abs(x)) for x in (Y,Z,W)))*s*E[axis]
    Y2=Y1+Y
    margins=[min(np.sign(z[j])*(a@x) for x in (Y,Y2))-b[j],
             min(s*x[axis] for x in (Y2,Y1))-b[axis]]
    return Y1,min(margins)
def good(Y,Z,W):
    return np.max(abs(N@Y)-np.maximum(abs(N@Z),abs(N@W)))
def disjoint(y):return np.flatnonzero(~np.any(N[y]!=0,axis=0))[0]
paths=[]
for a,b,c,r in toaudit:
    A=P[a];B=P[b];C=P[c]
    marg=good(A,B,C)
    j=m=-1
    if r==0:
        marg=min(marg,good(B,A,C))
    if r in [1,2]:
        j=int(np.argmax((G[b]-G[c])*(3-2*r)))
        m=int(np.argmax(abs(B)))
        A1,m1=route_to(A,B,C,disjoint([j,m]))
        marg=min(marg,m1)
        if r==1:
            marg=min(marg,good(B,A1,C))
        else:
            C1,m2=route_to(C,A1,B,disjoint([m]))
            marg=min(marg,m2,good(B,A1,C1))
    if r==3:
        if not B.any():T=C
        else:T=B
        j=next(i for i,k in enumerate(N) if 0<(k@T)**2<(k@k)*(T@T))
        k=N[j]
        m=int(np.flatnonzero(k)[0])
        A1,m1=route_to(A,B,C,m)
        marg=min(marg,m1,abs(A1@k)-abs(T@k))
        for sg in [-1,1]:
            U=sg*A1+T;V=sg*A1-T
            F=(k@k)*E-2*np.outer(k,k)
            L=np.array([F@U,F@V,(k@k)*U,(k@k)*V])
            triples=H.T@L
            assert all(np.any(z) for z in triples)
            assert len(set(map(tuple,L)))==4
            marg=min(marg,np.min(np.max(abs(triples),axis=1)))
    paths.append([a,b,c,r,j,m,marg])
R.save('paths','a b c route j m min_integer_margin',paths)
R.check('paths_and_diagonals',min(x[-1] for x in paths)>0)
R.metric('path_min',int(min(x[-1] for x in paths)))
R.done()
