"""Continuous uniform B4 mixture. Extends the earlier discrete packet test. Grid, normalized polynomial Gram optimization and smooth retest."""
from bench import *
from itertools import combinations_with_replacement as cr,product
from functools import lru_cache
from scipy.linalg import eigh
from scipy.special import roots_legendre
import sympy as sp
R=Run('N3-continuous',614301)
p=sp.symbols('p0:4',real=True);s=sum(x*x for x in p);L=1+s;P=sum(x**4 for x in p)-s*s/2
c=[1/L+h*P/L**3 for h in (-1,1)]
R.check("mean_and_D2_contacts",sp.cancel(sum(c)/2-1/L)==0 and all(sp.cancel(L**4*b).is_polynomial(*p) for b in c))
R.check("B4_symmetric",sp.symmetrize(P,*p)[1]==0 and all(P.subs(t,-t)==P for t in p))
m=3
basis=[z for d in range(5) for z in cr(range(m),d)]
ds=np.array([len(z) for z in basis])
groups={**{'d'+str(i):np.flatnonzero(ds==i) for i in range(1,5)},
        **{'le'+str(i):np.flatnonzero(ds<=i) for i in range(2,5)}}
def wick(cov): # (...,2m,2m)
    @lru_cache(None)
    def E(q):
        if len(q)%2:return 0.
        if len(q)==0:return 1.
        return sum(cov[...,q[0],q[j]]*E(q[1:j]+q[j+1:]) for j in range(1,len(q)))
    Y=np.empty(cov.shape[:-2]+(len(basis),len(basis)))
    for i,u in enumerate(basis):
        for j,v in enumerate(basis[:i+1]):
            Y[...,i,j]=Y[...,j,i]=E(u+tuple(m+k for k in v))
    E.cache_clear()
    return Y
def matrices(K,H,eps=1.):
    # Covariance is affine in the uniform latent variable; Wick degree <= 4.
    z,w=roots_legendre(3)
    X=K[...,None,:,:]+eps*z[:,None,None]*H[...,None,:,:]
    G=np.einsum('...aij,a->...ij',wick(X),w/2)
    ind=[0,1,2]*2
    A=np.einsum('...aij,a->...ij',wick(X[...,ind,:][...,ind]),w/2)
    return G,A
def even_rule(K,H):
    # Independent exact rule for mean of an even quartic on [-1,1].
    y=wick(K);d1=(wick(K+H)+wick(K-H))/2-y
    d2=(wick(K+H/2)+wick(K-H/2))/2-y
    a4=(4*d1-16*d2)/3
    return y+(d1-a4)/3+a4/5
def parts(u,w,A,B,C):
    e=np.exp(-u*w);K=e/(2*w)
    H=A*K+(B-2*A*w*w)*e*(1+w*u)/(4*w**3)+(C-w*w*B+A*w**4)*e*(3+3*w*u+(w*u)**2)/(16*w**5)
    return K,H
def specs(T,r,axis):
    times=np.concatenate([-T,T],axis=-1)
    u=np.abs(times[...,None]-times[...,None,:])
    r=np.asarray(r)[...,None,None]
    return parts(u,np.hypot(1,r),.5*axis,-r*r,.5*r**4)
def opt(G,A,g):
    ids=groups[g];a=A[np.ix_(ids,ids)];q=G[np.ix_(ids,ids)]
    val,v=eigh(q,a,subset_by_index=[0,0]);v=v[:,0]
    return val[0],np.linalg.eigvalsh(q)[0],norm(np.einsum('ij,j->i',q-val[0]*a,v)),v
def bump(z):return np.exp(-1/(1-z*z))
def nodes(N):
    x,y=roots_legendre(N);a=y*bump(x)
    return x,a/a.sum()
def smooth(n,r,T,nt,ns,width=.005):
    # real wave packet: both +/-k0 centers. parity and symmetric tangent integration give identical values.
    e=np.eye(4)
    if n==0:B=e[[1,2,3]]
    else:
        a,b=[i for i in range(4) if i not in (n-1,n)]
        B=np.stack([e[a],e[b],(e[n-1]+e[n])/np.sqrt(2)])
    normal=directions()['fin'][n]
    x,y=nodes(ns);z=np.array(list(product(x,repeat=3)));weight=np.prod(np.array(list(product(y,repeat=3))),axis=1)
    k=np.einsum('ij,jk->ik',z*width+[r,0,0],B)
    r2=np.sum(k**2,axis=1); w=np.sqrt(1+r2)
    A=sum(normal**4)-.5
    D=6*np.sum(k*k*normal**2,axis=1)-r2;C=np.sum(k**4,axis=1)-r2*r2/2
    x,y=nodes(nt);time=np.r_[-T,T]
    out=np.zeros((2,6,6))
    # Integrate the kink at coincident times over a triangle with symmetry factor two.
    v=-1+(1+x[:,None])*(1+x[None,:])/2
    _,weights=roots_legendre(nt)
    tri=y[:,None]*(1+x[:,None])*weights*bump(v)/np.dot(weights,bump(x))
    for d in range(6):
        for j in range(d+1):
            u=np.abs(time[d]-time[j]+width*(x[:,None]-x)).reshape(-1)
            wt=np.outer(y,y).ravel()
            if j==d:
                u=width*(x[:,None]-v).ravel()
                wt=tri.ravel()/tri.sum()
            val=parts(u,w[:,None],A,D[:,None],C[:,None])
            out[:,j,d]=out[:,d,j]=[np.einsum('i,ij,j->',weight,v,wt) for v in val]
    return out
cache={}
grid=np.array(list(product([0.35,.7,1.2,2.,4.],[.03,.08,.16,.32,.64],[.2,.4,.7,1.,1.5])))
rs,a,h=grid.T;ts=(a[:,None]+h[:,None]*np.arange(3))/np.hypot(1,rs[:,None])
rows=[];summary=[];coefs=[];smooths=[];fm=[];base=[];rule=[];schur=[]
for axis in [1,0]:
    tag='axis' if axis else 'swap'
    K,H=specs(ts,rs,axis);G,A=matrices(K,H)
    rule.append(np.max(abs(G-even_rule(K,H))))
    vals=[[(opt(g,b,label)) for g,b in zip(G,A)] for label in groups]
    for label,scores in zip(groups,vals):
        q=int(np.argmin([v[0] for v in scores]))
        for j,(v,raw,res,_) in enumerate(scores):rows.append([tag,label,j,*grid[j],v,raw,res])
        v,raw,res,co=scores[q]
        summary.append([tag,label,q,*grid[q],v,raw,res])
        for idx,x in zip(groups[label],co):coefs.append([tag,label,q,idx,''.join(map(str,basis[idx])) or 'constant',x])
        if label=='d1':continue
        for n in ([0] if axis else [1,2,3]):
            for nt,ns in [(18,6),(32,8)]:
                key=(n,q,nt,ns)
                if key not in cache:cache[key]=matrices(*smooth(n,rs[q],ts[q],nt,ns))
                g,b=cache[key]
                a1,raw1,res1,vec=opt(g,b,label)
                smooths.append([n,label,q,nt,ns,a1,raw1,res1])
                if nt==32:
                    # Eliminate the constant using the mixed law, not individual means.
                    gg=g-np.outer(g[0],g[0]);aa=b-np.outer(b[0],b[0])
                    u,vr,er,w0=opt(gg,aa,'d2')
                    schur.append([n,label,q,u,vr,er])
                    for ii,x in zip(groups[label],vec):fm.append([n,label,q,ii,''.join(map(str,basis[ii])) or 'constant',x])
    for q in [0,62,124]:
        GG,AA=matrices(K[q],H[q],0.)
        base.append([tag,q,opt(GG,AA,'le4')[0]])
R.save("smooth_gram","normal q i j G A",[(n,q,i,j,g[i,j],b[i,j]) for (n,q,nt,ns),(g,b) in cache.items() if nt==32 for i in range(len(g)) for j in range(i+1)])
R.save('grid','kind block q r a h generalized raw residual',rows)
R.save('minima','kind block q r a h generalized raw residual',summary)
R.save('coefficients','kind block q idx monomial coeff',coefs)
R.save('smooth','normal block q time_order space_order generalized raw residual',smooths)
R.save('smooth_coefficients','normal block q idx monomial coeff',fm)
R.save('free_control','kind q generalized',base)
R.check("linear_null",max(abs(row[-3]) for row in summary if row[1]=='d1')<1e-10)
R.check("negative_optimized",all(row[-3]<-1e-8 for row in summary if row[1]!='d1'))
R.check("negative_smooth",all(row[-3]<-1e-8 for row in smooths))
R.check("free_psd",min(b[-1] for b in base)>-1e-9)
R.check('eigen_residuals',R.metric('largest_residual',max(row[-1] for row in rows+smooths))<1e-7)
R.metric('smooth_refinement_change',max(abs(a[-3]-b[-3]) for a,b in zip(smooths[::2],smooths[1::2])))
tests=[]
for axis,r,u in product([0,1],[.35,1.2,4.],[0.,.3,1.1]):
    w=np.hypot(1,r); f=lambda q:(axis*.5*q**4-r*r*q*q+.5*r**4)/(q*q+w*w)**3
    val=quad(f,0,np.inf,weight='cos',wvar=u,epsabs=1e-11,limlst=250)[0]/np.pi if u else quad(f,0,np.inf,epsabs=1e-12)[0]/np.pi
    y=parts(u,w,.5*axis,-r*r,.5*r**4)[1]
    tests.append([axis,r,u,val,y,abs(val-y)])
R.save('cosine','axis r u direct residue error',tests)
R.check('direct_cosine',R.metric('cosine_error',max(t[-1] for t in tests))<1e-10)
R.save('quadratic_schur','normal selected_by q generalized raw residual',schur)
R.check('centered_quadratic',all(x[3]<-1.e-7 for x in schur if x[1]=='d2'))
R.check('uniform_mean_exact_rule',R.metric('wick_vs_affine',max(rule))<1.e-12)
more=[]
for n in (0,1):
    for kind,lbl,q,*_ in summary:
        if kind!=('axis' if n==0 else 'swap') or lbl not in ['le2','le4']:continue
        g,b=cache[n,q,32,8];v,_,_,vec=opt(g,b,lbl)
        h,c=matrices(*smooth(n,rs[q],ts[q],42,10))
        ids=groups[lbl];x=opt(h,c,lbl)[0]
        fixed=np.einsum('i,ij,j->',vec,h[np.ix_(ids,ids)],vec)/np.einsum('i,ij,j->',vec,c[np.ix_(ids,ids)],vec)
        more.append([n,lbl,q,v,x,fixed,abs(v-x),abs(x-fixed),np.min(ts[q])-.005])
R.save('refinement','normal block index baseline refined optimized_vector_reused err_refinement err_vector support_gap',more)
R.check('third_rule_fixed_vector',R.metric('third_delta',max(t[6] for t in more))<2e-9 and all(t[5]<-1.e-4 and t[-1]>0 for t in more))
R.done()
