"""6C-F. Two charges with an anti-linear order-reversing exchange.
Analytic residues, independent Fourier integration, and a Grassmann test."""
from bench import *
from itertools import combinations
from functools import lru_cache
from scipy.linalg import block_diag,eigh,expm,polar,eig
from scipy.special import roots_legendre
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
pauli=[X,Y,Z]
weyl=[I]+[1j*g for g in pauli]
def lift(a): return np.block([[0*a,adj(a)],[a,0*a]])
gam=[lift(a) for a in weyl]
def lin(C,p): return sum(A*t for A,t in zip(C,p))
def u_random(rng,d): return np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
def pos_pow(a,e):
    d,V=eigh(herm(a))
    if min(d)<=0: raise ValueError(d)
    return np.einsum('ij,kj,j->ik',V,V.conj(),d**e)
def tangent(n,v): return v-v.dot(n)*n
def models():
    z=np.zeros_like(I)
    A=np.array([[2.,.5j],[-.5j,1.]])
    M=np.array([[1.,.4],[.4,.6]])
    return [('Dirac',gam,1.1*np.eye(4)),('Dirac0',gam,np.zeros((4,4))),
            ('Weyl',weyl,z),('otherWeyl',[adj(c) for c in weyl],z),
            ('mixedDirac',[np.kron(c,A) for c in gam],np.kron(np.eye(4),M)),
            ('mixedWeyl',[np.kron(c,A) for c in weyl],np.zeros((4,4)))]
def control_models():
    d1=[I,-1j*X,-1j*Y,-1j*Z]
    d2=[I,-2j*X,-2j*Y,-2j*Z]
    return [('twoSpeeds',[block_diag(u,v) for u,v in zip(d1,d2)],np.zeros((4,4))),
            ('helicity',[np.eye(4)]+[-1j*np.kron(.75*Z+.25*I,s) for s in pauli],
             .75*np.kron(X,I)),
            ('oneWeylSlow',[I]+[.7j*s for s in pauli],np.zeros((2,2))),
            ('anisotropicD',[gam[0],2*gam[1],gam[2],gam[3]],np.eye(4))]
def pencil(C,M,n,k):
    # D(q)=i*q*B+T,  H(q)=U S(q). U is inferred by polar decomposition.
    B=lin(C,n); U=polar(B)[0]; T=M+1j*lin(C,k)
    return B,T,U
def residue(B,T,U,t):
    # General complex pencil, independent of any reflection assumption.
    val,P=eig(T,B)
    if min(abs(val.real))<1.e-13: raise ValueError(val)
    R=U@P
    RinvB=np.linalg.solve(P,np.linalg.inv(B))
    def branch(sign):
        a=np.where(np.sign(val.real)==sign,np.exp(-sign*t*val),0.)
        return (R*a)@RinvB
    return branch(1),branch(-1),val
def canonical(B,T,U):
    A=B@adj(U); K=T@adj(U)
    if max(err(A,adj(A)),err(K,adj(K)))>1.e-10: raise ValueError("R violated")
    R=pos_pow(A,-.5); h=herm(R@K@R)
    w,V=eigh(h)
    def kernel(t):
        a=np.where(w*t>0,np.exp(-np.abs(w*t)),0.)
        if t==0: a=.5*np.ones_like(w)
        return ((R@V)*a)@adj(R@V)
    return kernel,h,R,V,w
def integrate(B,T,U,t):
    # Direct real-q integral, split into sine and cosine. One quadratic form.
    n=len(B); v=unit(np.arange(1,n+1)+1j*np.arange(n,0,-1)**2)
    fn=lambda q: np.vdot(v,U@np.linalg.solve(T+1j*q*B,v))
    c=quad(lambda q:fn(q).real,0,np.inf,weight='cos',wvar=t,epsabs=1.e-11,limlst=400)[0]/np.pi
    s=quad(lambda q:fn(q).imag,0,np.inf,weight='sin',wvar=t,epsabs=1.e-11,limlst=400)[0]/np.pi
    return v,c-s,-(c+s)
def base(run):
    rng=run.rng; mats=[]; quadrows=[]; sp=[]
    for name,C0,M0 in models():
        d=len(M0)
        L,R=u_random(rng,d),u_random(rng,d)
        C=[L@x@adj(R) for x in C0]; M=L@M0@adj(R)
        for z,n in enumerate(directions()['fin']+directions()['dense']+[unit(rng.normal(size=4)) for _ in range(24)]):
            k=unit(tangent(n,rng.normal(size=4)))*10.**rng.uniform(-2,.5)
            t=.42
            B,T,U=pencil(C,M,n,k)
            P,N,spec=residue(B,T,U,t)
            f,h,W,V,lams=canonical(B,T,U)
            D=lambda p:M+1j*lin(C,p)
            v=rng.normal(size=4)
            rv=err(D(refl(n)@v),U@adj(D(v))@U)
            ant=err(U@np.linalg.inv(B),W@W)
            # CAR jump and the independent inverse-evolution comparison
            a,b,_=residue(B,T,U,0.)
            cm=err(a+b,U@np.linalg.inv(B))
            evolved=expm(-1j*t*np.linalg.solve(B,T))
            # Change basis to coefficients of U S in the normalized Hilbert metric.
            car=err(U@evolved@np.linalg.inv(B),W@expm(-1j*t*h)@W)
            euler=err(np.linalg.inv(W)@(a+b)@np.linalg.inv(W),np.eye(d))
            rankpos=int(np.sum(lams>0)); rankneg=int(np.sum(lams<0))
            mats.append((name,z,norm(k),rv,ant,cm,euler,car,err(P,f(t)),err(N,f(-t)),
                         psd_min(P),psd_min(N),rankpos,rankneg,d))
            if z<4:
                v,x,y=integrate(B,T,U,t)
                quadrows.append((name,z,x,y,abs(x-np.vdot(v,P@v)),abs(y-np.vdot(v,N@v))))
            if name=='Weyl':
                vp=(I-1j*lin(weyl,k)@adj(lin(weyl,n))/norm(k))/2
                sp.append((name,z,err(N*np.exp(t*norm(k)),L@vp@adj(L)),
                           err(P*np.exp(t*norm(k)),L@(I-vp)@adj(L))))
            elif name in ('Dirac','Dirac0'):
                om=np.hypot(norm(k),M0[0,0])
                vp=(np.eye(4)+(1j*lin(gam,n)@lin(gam,k)-lin(gam,n)@M0)/om)/2
                sp.append((name,z,err(N*np.exp(t*om),L@vp@adj(L)),
                           err(P*np.exp(t*om),L@(np.eye(4)-vp)@adj(L))))
    run.save('charges','case j norm_k R jump jump_sum whiten CAR_real_time eigpos eigneg minPos minNeg rankpos rankneg size',mats)
    run.save('Fourier','case j cos_minus_sin minus_sum deltaPos deltaNeg',quadrows)
    run.save('projector','case j Pminus_err Pplus_err',sp)
    run.check('polar_R_jump_and_real_time',run.metric('canonical_max_err',max(max(row[3:10]) for row in mats))<4e-11)
    run.check('charge_positivity',min(min(row[10:12]) for row in mats)>-2e-11)
    run.check('both_charge_ranks',all(x[-3]==x[-2]==x[-1]//2 for x in mats))
    run.check('oscillatory_integral',run.metric('Fourier_max_err',max(max(x[-2:]) for x in quadrows))<2e-10)
    run.check('spin_projectors',run.metric('projector_error',max(max(x[-2:]) for x in sp))<3e-11)

def controls(run):
    rows=[]; branch=[]; wrong=[]; rng=run.rng
    for name,C,M in control_models():
        for angle in [0.,.001,.03,.5,5.,15.,30.,45.,60.,85.,90.]:
            th=np.radians(angle)
            n=np.array([np.cos(th),-np.sin(th),0.,0.]); k=np.array([np.sin(th),np.cos(th),0.,0.])
            B,T,U=pencil(C,M,n,k)
            J=U@np.linalg.inv(B)
            p_tol=err(J,adj(J)); r_tol=err(T@adj(U),U@adj(T))
            t=.41
            P,N,w=residue(B,T,U,t)
            A=herm((P-adj(P))/(2j)); D=herm((N-adj(N))/(2j))
            es,V=eigh(A); ee,H=eigh(D)
            j=np.argmax(abs(es)); l=np.argmax(abs(ee))
            mat,v,tag=(P,V[:,j],'+') if abs(es[j])>abs(ee[l]) else (N,H[:,l],'-')
            val=np.vdot(v,mat@v)
            rows.append((name,angle,min(np.linalg.eigvalsh(herm(J))),p_tol,err(J,np.eye(len(J))),
                         r_tol,err(P,adj(P)),err(N,adj(N)),tag,val.real,val.imag,max(abs(w.imag))))
            if angle==45:
                for i,x in enumerate(v): wrong.append((name,tag,t/2,i,x.real,x.imag))
        for z in [.03,.8,3.,8.,30.]:
            B,T,U=pencil(C,M,np.eye(4)[0],np.array([0.,0.,0.,z]))
            P,N,w=residue(B,T,U,.25)
            observed=sorted(abs(w.real))
            if name=='helicity':
                formula=sorted([.75*np.hypot(z,1.)+s*.25*z for s in [-1,1]]*2)
            elif name=='twoSpeeds': formula=[z,z,2*z,2*z]
            elif name=='oneWeylSlow': formula=[.7*z,.7*z]
            else: formula=[np.hypot(z,1.)]*4
            branch.append((name,z,min(observed),max(observed),min(psd_min(P),psd_min(N)),norm(np.array(observed)-formula)))
    run.save('tilt','case angle_deg min_jump herm_jump jump_unit_error R_error P_herm N_herm branch real imag max_freq_imag',rows)
    run.save('witness','case branch t index real imag',wrong)
    run.save('dispersion','case k low high relative_min_gram freq_error',branch)
    run.check('P_does_not_give_R',min(r[2] for r in rows)>.49 and max(r[3] for r in rows)<1.e-11)
    run.check('time_axis_reproduced',all(max(r[5:8])<1.e-11 for r in rows if r[1]==0))
    run.check('helicity_and_species',max(x[-1] for x in branch)<1e-11 and min(x[-2] for x in branch)>-1e-10)
    run.check('tilted_imaginary_witness',all(abs(x[-2])>1.e-7 for x in rows if 0<x[1]<90.))
    run.metric('helicity_tilt_imag_45',next(x[-2] for x in rows if x[0]=='helicity' and x[1]==45))
    run.metric('twoSpeeds_tilt_imag_45',next(x[-2] for x in rows if x[0]=='twoSpeeds' and x[1]==45))
    # Extra polynomial denominator. At k=0 an eigenchannel of D is
    # (m+iq)(1+q^2/L^2). For positive time, contour gives a negative fast pole.
    m=1.; L=3.
    slow=L**2/(L**2-m**2); fast=L/(2*(m-L))
    t=np.array([.1,.9]); u=t[:,None]+t[None,:]
    H=slow*np.exp(-m*u)+fast*np.exp(-L*u)
    h,V=eigh(H)
    def check_int(u):
        fun=lambda q:1/((m+1j*q)*(1+(q/L)**2))
        c=quad(lambda q:fun(q).real,0,np.inf,weight='cos',wvar=u,epsabs=1e-12)[0]
        s=quad(lambda q:fun(q).imag,0,np.inf,weight='sin',wvar=u,epsabs=1e-12)[0]
        return (c-s)/np.pi
    R=np.vectorize(check_int)(u)
    run.save('cubic','m L t1 t2 H11 H12 H21 H22 min_eig w1 w2 delta',[(m,L,*t,*H.ravel(),h[0],*V[:,0],err(H,R))])
    run.check('cubic_negative_pole',run.metric('cubic_min',h[0])<-.01 and err(H,R)<2.e-12)

def grassmann(run):
    # Independent tree of raw Wick contractions vs determinants on Wick monomials.
    # Six positive-time generators at a fixed tangent k. Their mirror copies
    # are abstract generators N...2N-1. No product contains repeated points.
    rng=run.rng
    out=[]
    for case_id in [0,2,3,4]:
        name,C,M=models()[case_id]
        for j,n in enumerate(directions()['fin']):
            k=unit(tangent(n,rng.normal(size=4)))
            B,T,U=pencil(C,M,n,k)
            f,h,W,vecs,vals=canonical(B,T,U)
            def kernel(t): return (1 if t>0 else -1)*np.einsum('ij,jk->ik',adj(U),f(t))
            N=6; d=len(B)
            # g=(charge, time, coefficients), coefficients multiply without conjugation.
            pos=[(i%2,.16+.13*i,unit(rng.normal(size=d)+1j*rng.normal(size=d))) for i in range(N)]
            def theta(g):
                a,t,v=g
                return (1-a,-t,-(U if a==0 else U.T)@v.conj())
            neg=[theta(g) for g in pos]
            allg=pos+neg
            def pair(g,h):
                a,t,v=g; b,s,w=h
                if a==b: return 0j
                if a==0: return v@kernel(t-s)@w
                return -w@kernel(s-t)@v
            P=np.array([[pair(g,h) for h in allg] for g in allg])
            @lru_cache(maxsize=None)
            def wick(w):
                if len(w)==0:return 1.
                if len(w)%2:return 0.
                return sum((-1)**(a-1)*P[w[0],w[a]]*wick(w[1:a]+w[a+1:])
                           for a in range(1,len(w)))
            words=[w for r in range(N+1) for w in combinations(range(N),r)]
            J={w:i for i,w in enumerate(words)}
            reflected=lambda w:tuple(i+N for i in reversed(w))
            raw=np.array([[wick(reflected(u)+v) for v in words] for u in words])
            G=P[N:,:N]
            exterior=np.zeros_like(raw)
            for i,u in enumerate(words):
                for l,v in enumerate(words):
                    if len(u)==len(v):
                        exterior[i,l]=np.linalg.det(G[np.ix_(u,v)])
            # Normal-order triangles: :X1...Xr:=X1 :X2...Xr: - sum contractions.
            A=np.zeros_like(raw)
            A[0,0]=1
            for i,u in enumerate(words[1:],1):
                start=u[0]; tail=u[1:]
                for m,w in enumerate(words):
                    val=A[m,J[tail]]
                    if val!=0: A[J[(start,)+w],i]+=val
                for r,a in enumerate(tail):
                    A[:,i]-=(-1)**r*P[start,a]*A[:,J[tail[:r]+tail[r+1:]]]
            # Explicit sums avoid platform-specific large complex BLAS exception flags.
            normalized=np.einsum('ji,jk->ik',A.conj(),np.einsum('ij,jk->ik',raw,A))
            no_reverse=np.array([[wick(tuple(i+N for i in u)+v) for v in words] for u in words])
            out.append((name,j,max(norm(g[2]-theta(theta(g))[2]) for g in pos),
                err(raw,adj(raw)),psd_min(raw),psd_min(exterior),err(normalized,exterior),
                np.linalg.eigvalsh(herm(-G))[0],np.linalg.eigvalsh(herm(no_reverse))[0],
                err(no_reverse,adj(no_reverse)),norm(P[:N,:N])))
    run.save('Grassmann','case j theta2 herm raw_min_rel ext_min_rel error_to_exterior wrong_sign_min no_reversal_herm_part_min no_reversal_herm_error within_norm',out)
    run.check('theta2_and_positive_raw_Gram',all(max(x[2:4])<2.e-12 and min(x[4:6])>-1.e-12 for x in out))
    run.check('Wick_triangles_vs_all_exterior_powers',run.metric('Wick_max_err',max(x[6] for x in out))<2e-11)
    run.check('wrong_phase_and_order_controls',all(max(x[7:9])<-.001 for x in out))
    run.metric('reversal_omission_Herm_error',max(x[9] for x in out))

def nonunitary(run):
    rng=run.rng; rows=[]; component=[]
    # Test the common normalization even for arbitrary invertible exchanges.
    for case_id in [0,2,4,5]:
        name,C,M=models()[case_id]
        d=len(M)
        for j in range(16):
            L=u_random(rng,d)@np.diag(rng.uniform(.4,1.7,d))@u_random(rng,d)
            R=u_random(rng,d)@np.diag(rng.uniform(.4,1.7,d))@u_random(rng,d)
            c=[L@x@R for x in C]; m=L@M@R
            G=[unit(rng.normal(size=4)) for i in range(4)] if j>=8 else directions()['fin']
            def data(n):
                U=polar(lin(C,n))[0]
                V=adj(np.linalg.inv(R)@adj(U)@adj(L))*np.exp(rng.uniform(-1,1))
                return V,lin(c,n)@adj(V)
            V0,A0=data(G[0]); Q=pos_pow(A0,-.5)
            l=Q; r=adj(V0)@Q
            cc=[l@x@r for x in c]; mm=l@m@r
            worst=0; maxmass=0
            for i in range(4):
                maxmass=max(maxmass,err(mm@adj(cc[i]),cc[i]@adj(mm)))
                for o in range(4):
                    worst=max(worst,err(cc[i]@adj(cc[o])+cc[o]@adj(cc[i]),2*(i==o)*np.eye(d)))
            for ii,n in enumerate(G):
                V,A=data(n)
                k=tangent(n,rng.normal(size=4)); T=m+1j*lin(c,k)
                u=.39
                Hpos,Hneg,w=residue(lin(c,n),T,adj(np.linalg.inv(V)),u)
                E=adj(np.linalg.inv(r)@adj(V)@adj(l))
                P=lin(cc,n)@adj(E)
                rows.append((name,j,ii,min(eigh(herm(A),eigvals_only=True)),err(A,adj(A)),
                    err(T@adj(V),V@adj(T)),psd_min(Hpos),psd_min(Hneg),worst,maxmass,
                    err(herm(P),P),err(E,lin(cc,n)),err(adj(V)@V,np.eye(d))))
    run.save('nonunitary','case j index minA hermA hermT minPos minNeg clifford mass herm_after VminusC nonunitarity',rows)
    run.check('nonunitary_double_charge',all(x[3]>0 and max(x[4:6])<1e-11 and min(x[6:8])>-1.e-10 for x in rows))
    run.check('common_normalization',run.metric('normalized_error',max(max(x[8:11]) for x in rows))<2e-10)
    run.check('exchange_not_always_unitary',max(x[-1] for x in rows)>1)
    # Axis only: 4 distinct velocities. Local R and P for axes, different speeds remain.
    cs=[g*c for g,c in zip(gam,[1,.8,1.3,1.6])]
    for group,ns in directions().items():
        for j,n in enumerate(ns):
            B=lin(cs,n); J=polar(B)[0]
            d=max(err(lin(cs,refl(n)@p),-J@lin(cs,p)@J) for p in np.eye(4))
            component.append((group,j,np.linalg.norm(B)/2,d))
    run.save('graph','normals index scale R_error',component)
    run.check('orthogonal_axes_insufficient',max(x[-1] for x in component if x[0]=='axes')<1.e-13 and
              min(x[-1] for x in component if x[0]!='axes' and x[1]>0)>.03)

def precision_repeat(run,L,R,mat):
    # Reorthogonalize the same two input bases in multiprecision (keeping
    # column phases), use exact decimal residues and repeat the 16x16 sign.
    rows=[]
    for digits in [40,76]:
        with mp.workdps(digits):
            def m(z):
                return mp.matrix([[mp.mpc(str(x.real),str(x.imag)) for x in row] for row in z])
            def prod(A,B):
                return mp.matrix([[A[i//B.rows,j//B.cols]*B[i%B.rows,j%B.cols] for j in
                         range(A.cols*B.cols)] for i in range(A.rows*B.rows)])
            def orth(z):
                A=m(z);U,T=mp.qr(A)
                for i in range(U.cols):U[:,i]=U[:,i]*T[i,i]/abs(T[i,i])
                return U
            l,r=orth(L),orth(R)
            rad=mp.mpf('.01')
            B=mp.zeros(2)
            for T,a in zip(mat,[0,1,4]): B+=rad*m(T)/(rad**2+a)
            gs=[]; residual=mp.mpf(0)
            for g in gam:
                # odd block from the spectral mixture, directly without subtraction
                X=r*prod(m(g),B)*l.H
                A=mp.zeros(16);A[:8,8:]=X;A[8:,:8]=X.H
                d,V=mp.eighe(A)
                sign=V*mp.diag([mp.sign(x) for x in d])*V.H
                gs.append(sign)
                U=l*prod(m(g),mp.eye(2))*r.H
                residual=max(residual,mp.norm(U-sign[8:,:8]))
            cliff=max(mp.norm(x*y+y*x-2*int(i==j)*mp.eye(16))/max(1,8*int(i==j))
                      for i,x in enumerate(gs) for j,y in enumerate(gs))
            change=max(mp.norm(l-m(L)),mp.norm(r-m(R)))
            rows.append((digits,'0.01',mp.nstr(change,10),mp.nstr(residual,15),mp.nstr(cliff,15)))
    run.save('sign_precision','decimal_digits radius reorth_delta analytic_U_error cliff_error',rows)
    run.check('same_mixture_high_precision',all(float(x[2])<3e-14 and max(map(float,x[3:]))<10.**(-x[0]+8) for x in rows))


def generalized(run):
    # Two noncommuting spectral weights, one massless, two massive signed masses.
    # Compare time integration with covariance and recover the Clifford generators
    # from the odd part on axes and a common positive normalization at each radius.
    rng=run.rng; rows=[]; tilted=[]
    masses=[0.,1.,-2.]
    mat=[np.array([[1.,.4j],[-.4j,.16]]),np.array([[.5,.5],[.5,1.1]]),
         np.array([[.63,-.3j],[.3j,.5]])]
    ident=np.eye(4)
    L,R=u_random(rng,8),u_random(rng,8)
    precision_repeat(run,L,R,mat)
    def S(p):
        return R@sum(np.kron((m*ident-1j*lin(gam,p))/(p@p+m*m),T) for m,T in zip(masses,mat))@adj(L)
    def Xp(p):
        return lift(adj(.5j*(S(p)-S(-p))))
    def sign(x):
        w,V=eigh(herm(x)); return np.einsum('ij,j,kj->ik',V,np.sign(w),V.conj())
    for rad in [.01,.3,1.7,9.]:
        Xs=[Xp(rad*e) for e in np.eye(4)]
        gs=[sign(x) for x in Xs]
        mm=lambda a,b:np.einsum('ij,jk->ik',a,b)
        A=mm(gs[0],Xs[0])
        Jerr=max(err(mm(gs[i],Xs[i]),A) for i in range(4))
        cliff=max(err(mm(g,h)+mm(h,g),2*(i==j)*np.eye(16)) for i,g in enumerate(gs) for j,h in enumerate(gs))
        p=rng.normal(size=4); n=unit(p)
        ax=err(Xp(rad*n),lin(Xs,n))
        coord=err(sign(Xp(rad*n)),lin(gs,n))
        rows.append((rad,Jerr,cliff,ax,coord,np.min(np.linalg.eigvalsh(herm(A)))))
    run.save('nonlocal_axes','radius common_abs cliff odd_axis reconstructed_U min_abs',rows)
    run.check('spectral_mixture_noncommuting',norm(mat[0]@mat[1]-mat[1]@mat[0])>.1)
    run.check('unknown_reflection_recovery',run.metric('mixture_sign_error',max(max(x[1:5]) for x in rows))<2.e-10)
    for j,n in enumerate(directions()['fin']+directions()['dense']):
        k=tangent(n,rng.normal(size=4)); t=.39; gn=lin(gam,n)
        U=L@np.kron(gn,np.eye(2))@adj(R)
        P,N=np.zeros((8,8),complex),np.zeros((8,8),complex)
        for m,T in zip(masses,mat):
            om=np.hypot(norm(k),m)
            h=(m*ident+1j*lin(gam,k))@gn/om
            P+=.5*np.exp(-om*t)*np.kron(ident+h,T)
            N+=.5*np.exp(-om*t)*np.kron(ident-h,T)
        v=unit(rng.normal(size=8)+1j*rng.normal(size=8))
        fn=lambda q:np.vdot(v,U@S(k+q*n)@v)
        x=quad(lambda q:fn(q).real,0,np.inf,weight='cos',wvar=t,epsabs=5.e-11,limlst=400)[0]/np.pi
        y=quad(lambda q:fn(q).imag,0,np.inf,weight='sin',wvar=t,epsabs=5.e-11,limlst=400)[0]/np.pi
        # Fit D=S^-1 at one radius and test at a second radius.
        Q=lambda z:np.linalg.inv(S(z*n))
        nonaff=err(.5*(Q(1)+Q(3)),Q(2))
        tilted.append((j,psd_min(P),psd_min(N),abs(np.vdot(v,L@P@adj(L)@v)-(x-y)),
                       abs(np.vdot(v,L@N@adj(L)@v)+(x+y)),nonaff))
    run.save('nonlocal_residues','j min_pos min_neg delta_pos delta_neg non_affine',tilted)
    run.check('mixture_residue_sign',min(min(u[1:3]) for u in tilted)>-2.e-11)
    run.check('mixture_direct_quadrature',run.metric('mixture_quad_error',max(max(u[3:5]) for u in tilted))<1.e-9)
    run.check('reflection_positive_nonlocal_inverse',min(t[-1] for t in tilted)>1.e-4)
    # Mixed mass continuum, with divergent equal-time jump. Use power s^(-a).
    rows=[]
    for a in [.6,.8,.99]:
        for k in [.1,.7,2.]:
            for u in [.2,.5,1.,2.]:
                from scipy.special import gamma,kv
                nu=a-.5
                f=(u/(2*k))**nu*kv(nu,k*u)/(np.sqrt(np.pi)*gamma(a))
                g=k*(u/(2*k))**nu*kv(nu-1,k*u)/(np.sqrt(np.pi)*gamma(a))
                p=lambda x:np.sin(np.pi*a)/np.pi*np.exp((1-a)*x-u*np.sqrt(k*k+np.exp(x)))
                expected=[quad(lambda x:p(x)*.5*(1+sign*k/np.sqrt(k*k+np.exp(x))),-45/(1-a),12,
                                    points=[-30,-10,0.,4.],epsabs=1.e-12)[0] for sign in [1,-1]]
                rows.append((a,k,u,g+k*f,g-k*f,norm(np.array(expected)-[g+k*f,g-k*f])))
    run.save('nonlocal_continuum','a k u eigen_hi eigen_lo abs_error',rows)
    run.check('infinite_jump_continuum',min(r[-2] for r in rows)>0 and max(r[-1] for r in rows)<3e-10)

def exact_rank(run):
    import sympy as sy
    from sympy.physics.matrices import msigma
    # Unknown homogeneous coefficients are general complex matrices, not
    # restricted to a Clifford basis. Fixed U for the comparison only.
    rows=[]
    v=[sy.eye(4)[:,j] for j in range(4)]
    sets=dict(one=[v[0]],axes=v,fin=[v[0]]+[v[i]-v[i+1] for i in range(3)],
              dense=[v[0]]+[v[0]+2*v[i] for i in range(1,4)])
    w=[sy.eye(2)]+[sy.I*msigma(j) for j in [1,2,3]]
    def gl(x): return sy.zeros(2).row_join(x.H).col_join(x.row_join(sy.zeros(2)))
    for name,us in [('Weyl',w),('Dirac',list(map(gl,w)))]:
        d=us[0].rows
        for group,ns in sets.items():
            for affine in [False,True]:
                count=4 if affine else 1
                var=sy.symbols('z:'+str(count*d*d*2),real=True)
                def idx(a):return var[2*a]+sy.I*var[2*a+1]
                B=[sy.Matrix(d,d,lambda r,c:idx(h*d*d+r*d+c)) for h in range(count)]
                coeffs=[]
                for n in ns:
                    z=n.dot(n); U=sum([n[i]*us[i] for i in range(4)],sy.zeros(d))
                    for j in range(count):
                        if affine:
                            rhs=sum([n[i]*B[i] for i in range(4)],sy.zeros(d))
                            cmp=z*B[j]-2*n[j]*rhs+U*B[j].H*U
                        else: cmp=z*B[j]-U*B[j].H*U
                        for e in cmp:
                            coeffs.extend(e.expand().as_real_imag())
                A,_=sy.linear_eq_to_matrix([f for f in coeffs if f!=0],var)
                rank=sy.polys.matrices.DomainMatrix.from_Matrix(A).rank()
                rows.append((name,group,'C' if affine else 'M',len(var),A.rows,rank,len(var)-rank))
    run.save('fixed_U_rank','field normals unknowns real_vars equations rank nullity',rows)
    for field,linear,mass in [('Dirac',2,2),('Weyl',1,0)]:
        run.check('fixed_U_'+field,all(r[-1]==(linear if r[2]=='C' else mass)
                      for r in rows if r[0]==field and r[1] in ['fin','dense']))

if __name__=='__main__':
    run=Run('6C-F',614002)
    for task in [base,controls,grassmann,nonunitary,generalized,exact_rank]: task(run)
    run.done()
