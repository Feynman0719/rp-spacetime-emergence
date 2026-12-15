"""Strictly supported four-dimensional radial tests for a local quartic vertex.
Quadrature is diagnostic. The nulls, signs and support are proved in the paper."""
from bench import *
from scipy.special import roots_legendre, kv
from scipy.linalg import eigh
from itertools import combinations_with_replacement as cr, combinations as comb, product
from functools import lru_cache
from math import comb as binom
from math import pi
C0=.45
m=3
basis=[u for d in range(5) for u in cr(range(m),d)]
def mesh(knots,N):
    x,w=roots_legendre(N)
    pairs=[(x*(b-a)/2+(b+a)/2, w*(b-a)/2) for a,b in zip(knots,knots[1:]) if b>a]
    return tuple(np.concatenate(row) for row in zip(*pairs))
def radial(r,b): # columns f1 f2 h and the respective d/dr
    z=(r/b)**2
    l=np.maximum(1-z,.0001);l=np.where(z>=1,1.,l)
    c=np.where(z<1,np.exp(1-1/l),0.)
    cp=-2*r*c/(b*b*l*l)
    s=np.sqrt(r*r+C0*b*b*c)
    h=kv(1,s)/s
    hp=-kv(2,s)/s*(r+.5*C0*b*b*cp)/s
    return np.stack([c,z*c,h],-1),np.stack([cp,z*cp+2*r*c/b**2,hp],-1)
def normalise(b,N):
    r,w=mesh([0,b*.7,b,2*b,4*b,9*b,30*b],N)
    f,g=radial(r,b);vol=w*2*pi*pi*r**3
    def gram(u):return np.einsum('i,ia,ib->ab',vol,u,u)
    S=gram(f)+gram(g)
    B=np.linalg.inv(np.linalg.cholesky(S))
    # rows 0 and 1 remain compact potentials. Last row retains a pure exterior tail.
    assert abs(B[0,2])+abs(B[1,2])<1e-12
    v=np.einsum('ij,nj->ni',B,g)
    # all four tests on the same side. Sum of four fourth moments on S^3 is 1/2.
    fourth={q:.5*np.sum(vol*np.prod(v[:,q],axis=1)) for q in cr(range(m),4)}
    return B,S,fourth
def geom(a,b,N,tail=22.):
    # distances from two centres, t>=0, spherical average of an S^2 tangent vector
    t,u=mesh([0,a-b,a-.65*b,a,a+.65*b,a+b,a+2*b,a+4*b,a+tail],N)
    r,w=mesh([0,.6*b,b,2*b,4*b,tail],N)
    t,r=np.meshgrid(t,r,indexing='ij')
    v=(4*pi*r**2*u[:,None]*w).ravel()
    t,r=t.ravel(),r.ravel()
    return np.r_[t,-t],np.r_[r,r],np.r_[v,v]
def ang(t,r,a,j,A):
    u,v=t+a,t-a
    p=u**j*v**(4-j)
    h=sum(binom(j,i)*binom(4-j,2-i)*u**(j-i)*v**(2-j+i)
          for i in range(3) if i<=j and 2-i<=4-j)
    return A*p+(1-A)/3*r*r*h+(2+A)/5*r**4
def angular_direct(t,r,a,j,n):
    # Exact spherical design for polynomials of degree 4, independent cubature
    V=np.linalg.svd(n[None,:],full_matrices=True)[2][1:]
    s,b=roots_legendre(4); z=0.
    for y,w in zip(s,b):
        for q in np.arange(12)*pi/6:
            x=r*(np.sqrt(1-y*y)*(V[0]*np.cos(q)+V[1]*np.sin(q))+V[2]*y)
            z+=w*np.sum(((t+a)*n+x)**j*((t-a)*n+x)**(4-j))/24
    return z
def tensors(a,b,N,tail=22.):
    B,S,T0=normalise(b,max(70,N))
    t,r,w=geom(a,b,N,tail)
    l=np.hypot(t+a,r);g=np.hypot(t-a,r)
    fl,dl=radial(l,b);fr,dr=radial(g,b)
    x=np.einsum('ij,nj->ni',B,dl)/l[:,None]
    y=np.einsum('ij,nj->ni',B,dr)/g[:,None]
    # independent integration by parts check on the two-point matrix
    q=np.einsum('n,ni,nj->ij',w*(t*t-a*a+r*r),x,y)
    q+=np.einsum('n,ni,nj->ij',w,np.einsum('ij,nj->ni',B,fl),np.einsum('ij,nj->ni',B,fr))
    qex=np.zeros((m,m));qex[-1,-1]=4*pi*pi*B[-1,-1]**2*kv(1,2*a)/(2*a)
    K=np.block([[np.eye(m),qex],[qex,np.eye(m)]])
    Agrid=[1.,.5,.25]
    T=[{} for _ in Agrid]
    for j in (1,2):
        yj=4-j
        coeff=[w*ang(t,r,a,j,A) for A in Agrid]
        for u in cr(range(m),j):
            for v in cr(range(m),yj):
                if j==2 and u>v:continue
                if max([u[-1],v[-1]])<m-1 or (u[0]<m-1 and v[0]<m-1):
                    vals=[0.]*len(T)
                else:
                    d=np.prod(x[:,u],axis=1)*np.prod(y[:,v],axis=1)
                    vals=[np.sum(d*c) for c in coeff]
                for dct,val in zip(T,vals):
                    dct[u+tuple(z+m for z in v)]=val
                    dct[v+tuple(z+m for z in u)]=val
    for j,val in T0.items():
        for dct in T:
            dct[j]=val;dct[tuple(i+m for i in j)]=val
    assert all(len(dct)==126 for dct in T)
    return B,S,K,T,norm(q-qex)
def grams(K,T,g):
    # Formal effective closure. Only cumulants 2 and 4 are retained.
    @lru_cache(None)
    def moment(u):
        if len(u)%2:return 0.
        if len(u)==0:return 1.
        a=u[0];l=len(u)
        s=sum(K[a,u[i]]*moment(u[1:i]+u[i+1:]) for i in range(1,l))
        if l>=4 and g:
            s+=g*sum(T[a,u[i],u[j],u[k]]*moment(u[1:i]+u[i+1:j]+u[j+1:k]+u[k+1:])
                 for i,j,k in comb(range(1,l),3))
        return s
    def mat(side):
        return np.array([[moment(tuple(sorted(u+tuple(side*m+i for i in v)))) for v in basis] for u in basis])
    G,A=mat(1),mat(0);moment.cache_clear()
    assert err(G,G.T)<1e-10 and err(A,A.T)<1e-10
    return herm(G),herm(A)
def score(G,A,degree,schur=False):
    ix=[j for j,u in enumerate(basis) if (not schur and len(u)<=degree) or (schur and len(u)==2)]
    if schur:
        G=G-np.outer(G[0],G[0]);A=A-np.outer(A[0],A[0])
    a=A[np.ix_(ix,ix)];g=G[np.ix_(ix,ix)]
    t,v=eigh(g,a,subset_by_index=[0,0]);v=v[:,0]
    return t[0],np.linalg.eigvalsh(g)[0],np.linalg.eigvalsh(a)[0],norm(np.einsum('ij,j->i',g-t[0]*a,v)),ix,v
def witness(G):
    x,y,z,j=map(basis.index,[(0,0),(2,2),(0,),(2,2,2)])
    H=G-np.outer(G[0],G[0])
    a,b=H[x,y],G[z,j]
    return [H[x,x],a,H[y,y],-(a*a),G[z,z],b,G[j,j],-(b*b)]
if __name__=='__main__':
    R=Run("N3-vertex",614303)
    from scipy.special import roots_chebyu
    def pole_check(a,b,A,N):
        # Change to polar coordinates in the left ball. Use integration by parts
        # in the 1+3 entry instead of a fourth product of derivatives.
        B,_,_=normalise(b,max(N,70))
        d,w=mesh([0,b*.7,b],N);x,u=roots_chebyu(N)
        f,fp=radial(d,b)
        vol=4*pi*(w*d**3)[:,None]*u
        f=f[:,0,None]*B[0,0];fp=fp[:,0,None]*B[0,0]
        d=d[:,None];t=a+d*x;r=d*np.sqrt(1-x*x)
        s=np.hypot(t+a,r)
        h=kv(1,s)/s*B[2,2];hp=-kv(2,s)/s*B[2,2]
        a4=ang(t,r,a,4,A)/s**4
        u22=np.sum(vol*(fp*hp)**2*ang(t,r,a,2,A)/(d*s)**2)
        u13=-np.sum(vol*f*3*hp**2*(h*a4+hp/s*(1-4*a4)))
        return u22,u13
    direct=[]
    for j,n in enumerate(directions()['fin']+[unit(R.rng.normal(size=4))]):
        for t,r in ((.3,.7),(1.4,2.1),(-.8,.6)):
            for k in range(5):
                x=ang(t,r,.53,k,np.sum(n**4));y=angular_direct(t,r,.53,k,n)
                direct.append([j,k,t,r,x,y,abs(x-y)])
    R.save('spherical','orientation power t rho closed cubature abs_error',direct)
    R.check('S2_angular_moment_formula',R.metric('angular_error',max(x[-1] for x in direct))<1e-12)
    scan=[];null=[];coeff=[];matrix=[];conv=[];TS=[];best={};rad=[];ctrl=[];pure=[]
    Blist=(.45,.55,.7,.85);ll=(1.035,1.08,1.2,1.45)
    for b,u in product(Blist,ll):
        a=b*u
        B,S,K,T,rr=tensors(a,b,28)
        for j in [0,1]:
            for k in (-.02,.02):
                G,A=grams(K,T[j],k)
                for d in [2,3,4]:
                    val,mi,lo,res,ix,v=score(G,A,d)
                    scan.append([j,k,b,a,u,d,val,mi,lo,res,rr])
                    key=j,k,d
                    if key not in best or val<best[key][0]:best[key]=val,b,a
    R.check("matched_best_geometry",len(set(x[1:] for x in best.values()))==1)
    _,b,a=next(iter(best.values()))
    R.metric('radius',b);R.metric('centre',a)
    R.save('grid','class kappa b a a_over_b degree_le normalized raw ordinary_min residual green_error',scan)
    R.check('whole_grid_negative',max(x[6] for x in scan)<-1.e-12 and min(x[8] for x in scan)>.01)
    for N,tail in [(20,18.),(32,18.),(48,22.),(68,26.)]:
        B,S,K,T,rr=tensors(a,b,N,tail)
        for j,H in enumerate([1.,.5]):
            z,t=pole_check(a,b,H,90)
            w,v=T[j][0,0,5,5],T[j][0,5,5,5]
            conv.append([j,N,tail,rr,w,z,abs(w-z),v,t,abs(t-v)])
    R.save('integration','class order tail propagator_error T22 polar22 err22 T13 parts13 err13',conv)
    R.check('Green_identity',R.metric('free_error',max(x[3] for x in conv[-2:]))<2e-12)
    R.check('polar_and_parts',R.metric('polar_error',max(max(x[6],x[-1]) for x in conv[-2:]))<1e-11)
    R.check('strict_signs',all(x[4]>0>x[7] for x in conv))
    R.save('basis_transform','row col factor raw_free_matrix',[[i,j,B[i,j],S[i,j]] for i in range(3) for j in range(3)])
    for j,dct in enumerate(T):
        for q,x in sorted(dct.items()):
            TS.append([j,''.join(map(str,q)),x])
    R.save('vertex_tensor','class indices entry',TS)
    selected=[]
    for n in range(4):
        j=0 if not n else 1
        for k in (-.02,0.,.02):
            G,A=grams(K,T[j],k)
            if not k:
                ctrl.append([n,score(G,A,4)[0]])
                continue
            for d in [0,2,3,4]:
                val,mi,lo,res,ix,v=score(G,A,d,schur=(d==0))
                selected.append([n,k,d,val,mi,lo,res])
                for idx,vi in zip(ix,v):
                    coeff.append([n,k,d,idx,''.join(map(str,basis[idx])) or 'unit',vi])
            for i in range(len(G)):
                for l in range(i+1):matrix.append([n,k,i,l,G[i,l],A[i,l]])
            null.append([n,k,*witness(G)])
    R.save('selected','normal kappa block_0_is_schur generalized raw ordinary_min residual',selected)
    R.save('coefficients','normal kappa block idx monomial coefficient',coeff)
    R.save('gram','normal kappa i j reflected ordinary',matrix)
    R.save('exact_null_rows','normal kappa QXX QXY QYY det22 Q11 Q13 Q33 det13',null)
    R.save('free','normal generalized',ctrl)
    R.check('free_psd_roundoff',max(abs(x[1]) for x in ctrl)<2e-12)
    R.check('null_and_strict_negative',all(r[2]==r[6]==0 and max(r[5],r[9])<0 for r in null))
    R.check('optimal_negative',max(r[3] for r in selected)<-1e-7)
    R.check('ordinary_control',min(r[5] for r in selected)>1e-2)
    R.check('residual',R.metric('max_residual',max(r[6] for r in selected))<1e-10)
    # Subtract the O(4) trace, using radial tests translated off the normal.
    # Reflected left centre = -d e and right centre = +d e with |e.n| >= 1/sqrt(2).
    for u in (1.5,1.8,2.1):
        d=u*b
        x,y=pole_check(d,b,1.,90)
        z,t=pole_check(d,b,.5,90)
        for n in range(4):
            w=d/(1 if n==0 else np.sqrt(2))-b
            pure.append([n,b,d,w,x-z,y-t,-(.02*(x-z))**2,-(.02*(y-t))**2])
    R.save('tracefree','normal b half_distance support_gap pure22 pure13 det22 det13',pure)
    R.check('traceless_tilted',all(r[3]>0 and max(r[-2:])<0 for r in pure))
    R.done()
