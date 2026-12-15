"""Genuine Poisson+Gaussian probability and formal 2+4 truncation tested in the same space."""
from radial import *
from scipy.linalg import eigh
from collections import Counter
from itertools import combinations
R=Run('N4-gram',614403)
R.check('ordinary_density_positive',bnoise*(1+w0)<1)
# Independent angular check by a spherical quadrature exact through order 8.
def sphere(t,r,a,j,k,n):
    V=np.linalg.svd(n[None,:],full_matrices=True)[2][1:]
    s,b=roots_legendre(6); z=0.
    for y,w in zip(s,b):
        for q in np.arange(16)*pi/8:
            x=r*(np.sqrt(1-y*y)*(V[0]*np.cos(q)+V[1]*np.sin(q))+V[2]*y)
            z+=w*np.sum((t*n+x)**j*((t-a)*n+x)**k)/32
    return z
check=[]
for i,n in enumerate(directions()['fin']):
    for j in [1,2,3,4]:
        for k in [1,2,3,4]:
            if (j+k)%2:continue
            t,r,a=.41,.87,1.62
            u=ang(t,r,a,j,k,int(i>0));v=sphere(t,r,a,j,k,n)
            check.append([i,j,k,u,v,abs(u-v)])
R.save('angles','normal j k formula quadrature abs_err',check)
R.check('angular_order_8',R.metric('angle_error',max(u[-1] for u in check))<1e-12)
def score(M,H,z,d):
    take=[i for i,b in enumerate(z) if sum(b)<=d and sum(b)]
    U=M[np.ix_(take,take)];V=H[np.ix_(take,take)]
    p=np.sqrt(np.diag(V));X=U/np.outer(p,p);Y=V/np.outer(p,p)
    lo=np.linalg.eigvalsh(Y)[0]
    if lo<=0: raise ValueError('nonpositive ordinary compression')
    w,c=eigh(X,Y,driver='gvd');vec=c[:,0]
    res=norm(np.einsum('ij,j->i',X-w[0]*Y,vec))
    return [w[0],np.linalg.eigvalsh(X)[0],lo,res],vec/p
def expand(F,K,T,H,law,k,z):
    # Independent derivation via ordinary moments from the 4-variable cumulant series.
    # Coordinates 0,1 left X,Y, 2,3 right X,Y. Includes same-side blocks.
    @lru_cache(None)
    def mom(e):
        if not e:return 1.
        if len(e)%2:return 0.
        a=e[0]
        u=0.
        for n in range(2,len(e)+1 if law else min(len(e),4)+1,2):
            for rest in combinations(range(1,len(e)),n-1):
                v=tuple([a]+[e[i] for i in rest])
                if n==2:
                    l,j=v
                    val=(F.u0 if l//2==j//2 else K)[l%2,j%2]
                else:
                    b=tuple(v.count(j) for j in range(4))
                    val=(T[b] if v[0]//2!=v[-1]//2 else H[b[0]+b[2],b[1]+b[3]])*k*(k/bnoise)**(n//2-2)
                u+=val*mom(tuple(e[i] for i in range(1,len(e)) if i not in rest))
        return u
    idx=[(0,)*a+(1,)*b for a,b in z]
    G=np.array([[mom(i+tuple(l+2 for l in j)) for j in idx] for i in idx])
    A=np.array([[mom(tuple(sorted(i+j))) for j in idx] for i in idx])
    # binomial inverse for the Appell basis coefficients
    W=np.zeros_like(A)
    for i,(a,b) in enumerate(z):
        W[i,i]=1.
        for j,(v,h) in enumerate(z[:i]):
            if v<=a and h<=b:
                W[i]-=comb(a,v)*comb(b,h)*mom((0,)*(a-v)+(1,)*(b-h))*W[j]
    def rotate(M):return np.einsum('ij,jk,lk->il',W,M,W)
    return rotate(G),rotate(A)
grid=[];elems=[];coeff=[];recheck=[];sector=[];free=[];bare=[];z=None
for nu in (0.,3.,6.,10.,16.,24.,36.,48.,64.):
    F=Field(nu=nu,nm=28,nr=4096)
    H=ordinary(F,N=68)
    for L in (.75,1.,1.5):
        sel=L==.75 and nu==0.
        K=F.cross(2*L)
        degree4=nu in (0.,6.,16.) and L in (.75,1.)
        J=integral(F,2*L,N=(32 if nu<=16 else 52),gram=degree4)
        for side,kind in product([0,1],repeat=2):
            T=J[side,kind]
            B=K[1,1]
            for k in (k0,.0002,-k0):
                a=2*K[0,0]**2+k*T[2,0,2,0]
                b=2*K[0,1]**2+k*T[2,0,0,2]
                c=2*B**2+k*T[0,2,0,2]
                aa=2*F.u0[0,0]**2+k*H[side][4,0]
                bb=2*F.u0[0,1]**2+k*H[side][2,2]
                cc=2*F.u0[1,1]**2+k*H[side][0,4]
                base=np.array([[aa,bb],[bb,cc]])
                v=np.linalg.eigvalsh([[a,b],[b,c]])[0]
                score2=eigh([[a,b],[b,c]],base,eigvals_only=True)[0] if aa>0 and aa*cc>bb**2 else 'NA'
                sector.append([side,kind,nu,L,k,K[0,0],a,b,c,a*c-b*b,v,score2,T[2,0,2,0],T[2,0,0,2]])
            if kind==0:
                # For radial tests the Haar average of the fourth direction polynomial is A=1/2.
                Y=J[side,1]
                for k in (k0,-k0):
                    a=2*K[0,0]**2+k*(T[2,0,2,0]-Y[2,0,2,0])
                    b=2*K[0,1]**2+k*(T[2,0,0,2]-Y[2,0,0,2])
                    c=2*B**2+k*(T[0,2,0,2]-Y[0,2,0,2])
                    bare.append([side,nu,L,k,a,b,c,a*c-b*b])
            if not degree4:continue
            for law,k in [(0,k0),(1,k0),(1,0.)]:
                M,z=moments((K,T),law,k)
                U=usual(F,H[side],law,k)
                if not k:
                    free.append([nu,L,side,kind,*score(M,U,z,4)[0]])
                    continue
                ab=z.index((0,3));cd=z.index((1,0))
                assert abs(M[cd,ab]-k*T[1,0,0,3])<1e-16
                assert np.isclose(M[ab,ab],6*B**3+9*B*k*T[0,2,0,2]+law*k*k/bnoise*T[0,3,0,3],rtol=1e-12,atol=0.)
                if sel:
                    G,A=expand(F,K,T,H[side],law,k,z)
                    p=np.sqrt(np.diag(U));S=np.outer(p,p)
                    recheck.append([side,kind,law,np.max(abs((G-M)/S)),np.max(abs((A-U)/S))])
                    for i in range(len(z)):
                        for j in range(i+1):
                            elems.append([side,kind,law,i,j,M[i,j],U[i,j]])
                for d in range(1,5):
                    values,c=score(M,U,z,d)
                    grid.append([side,kind,law,nu,L,d,*values])
                    if sel:
                        for j,u in enumerate(c,1):coeff.append([side,kind,law,d,j,*z[j],u])
R.save('quadratic','full normal nu L k Q11 QXX QXY QYY det eigen generalized TXXXX TXXYY',sector)
R.save('harmonic','full nu L k QXX QXY QYY det',bare)
R.save('degrees','full normal law nu L degree generalized normdiag ordinary_min residual',grid)
R.save('baseline','nu L full normal generalized normdiag ordinary_min residual',free)
R.save('selected_matrices','full normal law i j reflected ordinary',elems)
R.save('optimizers','full normal law degree index X Y coef',coeff)
R.save('cumulant_check','full normal law reflected_error ordinary_error',recheck)
R.save('basis','idx X Y',[[i,a,b] for i,(a,b) in enumerate(z)])
R.check('independent_moment_recursion',R.metric('other_moment_error',max(max(r[-2:]) for r in recheck))<2e-13)
R.check('free_control',min(r[4] for r in free)>-1e-13)
R.check('strict_Q11',min(a[5] for a in sector)>0)
R.check('strict_leading',min(r[6] for r in grid if r[5]==1)>0)
R.check('optimized_violations',max(r[6] for r in grid if r[5]>1)<-1e-13)
R.check('quadratic_both_signs',max(a[9] for a in sector if a[2]>=16)<0)
R.check('harmonic_both_signs',max(a[7] for a in bare if a[1]>=16)<0)
R.check('residual',R.metric('gen_eigen_residual',max(a[-1] for a in grid))<1e-12)
R.metric('ordinary_min',min(a[-2] for a in grid))
for a in grid:
    if a[1]==0 and a[3]==0 and a[4]==.75:R.say('full/normal/law/nu/L/degree/min',*a[:7])
R.done()
