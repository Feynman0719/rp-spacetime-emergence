"""Cross checks of the angular, spin and tensor arguments. Offline."""
from bench import *
import sympy as sy
from itertools import combinations
from scipy.linalg import block_diag
from scipy.special import roots_legendre
from fermion import gam, weyl, pos_pow, u_random, lin, lift
from vector import mm, exterior, rep, pairs, wedge
eye=np.eye(4)
def symbolic(run):
    r,q=sy.symbols('r q',real=True)
    E=(1-r)/(1+r)
    L=(1+sy.I*q)/(1-r-sy.I*(1+r)*q)
    def zero(x):return sy.cancel(sy.together(x))==0
    s1=zero(L+1/(1+r)-2/(1+r)**2/(E-sy.I*q))
    s2=zero((L-sy.conjugate(L))/(2*sy.I*q)-2/(1+r)**2/(E**2+q**2))
    s3=zero((L+sy.conjugate(L))+2/(1+r)-4*E/(1+r)**2/(E**2+q**2))
    run.check('Cayley_even_odd_laws',s1 and s2 and s3)
    b1,b2,d1,d2,t,s=sy.symbols('b1 b2 d1 d2 t s')
    z=t+sy.I*q; Z=t-sy.I*q
    f=z*b1+Z*b2+z**2*d1+Z**2*d2
    even,odd=(f+f.subs(q,-q))/2,(f-f.subs(q,-q))/(2*sy.I*q)
    run.check('plane_signed_coefficients',
        zero(even-(t*(b1+b2)+(t*t-q*q)*(d1+d2))) and zero(odd-(b1-b2+2*t*(d1-d2))))
    x,y=sy.symbols('x y',real=True)
    rot=sy.Matrix([[sy.Rational(1,2),-sy.sqrt(3)/2],[sy.sqrt(3)/2,sy.Rational(1,2)]])
    ref=sy.diag(1,-1)
    Y=lambda x,y:sy.Matrix([[x,-y],[-y,-x]])
    def cov(R):
        return (Y(*(R*sy.Matrix([x,y])))-R*Y(x,y)*R.T).applyfunc(sy.expand).is_zero_matrix
    run.check('alias_exactly_the_60_degree_pair',cov(ref) and cov(rot*ref*rot.T) and not cov(rot))
    rows=[]
    for angle in [3,4,5,6,7,8,10,12,24]:
        # beta=pi/angle. Check all equalities modulo the order of the product.
        for j in [0,1,2]:
            allowed=[x for x in range(-2,3) if (x-j)%angle==0]
            for w in allowed: rows.append((angle,j,w,'physical' if w==j else 'alias'))
    run.save('aliases','pi_over_beta j weight_difference status',rows)
    run.check('only_60deg_first_harmonic_alias',[(a,k) for a,j,k,c in rows if j==1 and c=='alias']==[(3,-2)])

def frame(run):
    v=[sy.eye(4)[:,i] for i in range(4)]
    a,b,c,d=v
    groups=dict(axes=v,fin=[a,a-b,b-c,c-d],dense=[a,a+2*b,a+2*c,a+2*d],
            D4=[a-b,b-c,c-d,c+d],chain=[a,a+b,b+3*c,2*c+d],
            star=[a+b+c+d,b,c,d],oblique_rank3=[a+2*c-b,d-c+b,a+d+2*b,c-2*b],
            oblique=[a+2*c-b,d-c+b,a+d+2*b,c-3*b],
            two_components=[a,a+b,c,c+d],small=[a,a+b,b+3*c])
    rows=[]
    for tag,ns in groups.items():
        mats=[]
        for n in ns:
            R=sy.eye(4)-2*n*n.T/n.dot(n)
            W=sy.Matrix([[R[i,k]*R[j,l]-R[i,l]*R[j,k] for k,l in pairs] for i,j in pairs])
            mats.append(sy.kronecker_product(sy.eye(6),W)-sy.kronecker_product(W.T,sy.eye(6)))
        A=sy.Matrix.vstack(*mats)
        rank=sy.polys.matrices.DomainMatrix.from_Matrix(A).rank()
        reach={0}
        for _ in ns:
            reach.update({i for i,u in enumerate(ns) if any(u.dot(ns[j]) for j in reach)})
        rows.append((tag,sy.Matrix.hstack(*ns).rank(),int(len(reach)==len(ns)),36-rank))
    run.save('wedge_commutant','group span_dim connected commutant_dim',rows)
    run.check('wedge_commutant_scalar',all((r[-1]==1)==(r[1]==4 and r[2]==1) for r in rows))
    # Direct average of the six generators over random nonorthogonal frames.
    rng=run.rng; tab=[]
    for ell in range(1,8):
        for j in range(4):
            T,_=np.linalg.qr(rng.normal(size=(4,4))); u=T[:,0]+1j*T[:,1]
            # Gaussian average on R^4, Gauss-Hermite is exact up to 2*ell+1.
            x,w=np.polynomial.hermite.hermgauss(ell+1)
            p=np.stack([a.ravel() for a in np.meshgrid(x,x,x,x,indexing='ij')],axis=1)
            weight=np.prod(np.array(np.meshgrid(w,w,w,w,indexing='ij')),axis=0).ravel()
            z=np.einsum('ij,j->i',p,u); avg=np.dot(weight,abs(z)**(2*ell))
            part=[np.dot(weight,abs(ell*z**(ell-1)*(p[:,i]*u[k]-p[:,k]*u[i]))**2)/avg for i,k in pairs]
            tab.append((ell,j,sum(part),ell*(ell+2),max(part),abs(sum(part)-ell*(ell+2))))
    run.save('angular_norm','degree index sum analytic largest abs_error',tab)
    run.check('Casimir_identity_and_degree2_cut',max(x[-1] for x in tab)<1e-11 and min(x[-2] for x in tab if x[0]>1)>1.0)
    # Product of the four simple lifts in B4. Distinct lifts give central signs.
    grp=directions()['fin']
    rows=[]
    for i,j in pairs:
        order=4 if (i,j)==(0,1) else (3 if j==i+1 else 2)
        R0=refl(grp[i])@refl(grp[j])
        G=lin(gam,grp[i])@lin(gam,grp[j])
        R=np.linalg.matrix_power(R0,order); g=np.linalg.matrix_power(G,order)
        center=1 if np.trace(g).real>0 else -1
        err0=max(err(G@lin(gam,x)@adj(G),lin(gam,R0@x)) for x in eye)
        rows.append((i,j,order,center,err(R,eye),err(g,center*eye),err0))
    run.save('spin_cover','i j order center spatial_error lift_error conjugation_error',rows)
    run.check('all_B4_coxeter_relations_up_to_spin_center',max(max(r[4:]) for r in rows)<4e-14 and set(r[3] for r in rows)=={1,-1})
    rs=[]
    for name,ns in directions().items():
        for j in range(16):
            g=eye.copy(); h=eye.copy(); scale=0.
            word=run.rng.integers(4,size=12)
            for l in range(0,12,2):
                i,k=word[l:l+2]
                g=mm(refl(ns[i]),refl(ns[k]),g)
                h=mm(lin(gam,ns[i]),lin(gam,ns[k]),h)
                scale+=(i-k)/8
            defect=max(err(mm(h,G,adj(h)),lin(gam,g@u)) for G,u in zip(gam,eye))
            rs.append((name,j,''.join(map(str,word)),defect,np.exp(scale)))
    run.save('spin_words','group j word conjugation_error possible_scale',rs)
    run.check('spin_conjugation_words',max(x[-2] for x in rs)<2e-14 and max(x[-1] for x in rs)>1.5)


def resonance(run):
    """Angular alias, allowed by covariance of a D3 pair. Positivity fails."""
    e,n,w,f=eye
    def rot(beta):
        A=np.eye(4)
        A[:2,:2]=[[np.cos(beta),-np.sin(beta)],[np.sin(beta),np.cos(beta)]]
        return A
    rows=[]; data=[]
    for size in [4,6]:
        from vector import Q
        F=np.stack([e,n],axis=1) if size==4 else np.stack([wedge(e)@f,wedge(n)@f],axis=1)
        Id=np.eye(size)
        def num(p):
            Y=np.array([[p[0],-p[1]],[-p[1],-p[0]]])
            return .5*Id+Q(p,size)+.1*p[2]*mm(F,Y,F.T)
        def density(p):return Id+num(p)/(1+p@p)
        points=run.rng.normal(size=(16,4))
        for deg in [0,60,30,45]:
            R=rot(np.radians(deg)); m=R@n; J=rep(refl(m),size)
            v=rep(R,size)@F@np.array([1,-1j])/np.sqrt(2.)
            cov=max(err(density(refl(m)@p),mm(J,density(p),J)) for p in points)
            mine=min(np.linalg.eigvalsh(density(p))[0] for p in points)
            data.append((size,deg,mine,cov))
            if deg not in [0,60]:continue
            for x in [0.3,1.,2.,4.,12.,90.]:
                k=R@(x*e+w); om=np.hypot(norm(k),1)
                u=.24
                H=J@num(k-1j*om*m)
                y=np.vdot(v,H@v)
                closed=(om-x)**2/2+.1*(x+om)*np.cos(np.radians(3*deg))
                val=closed*np.exp(-om*u)/(2*om)
                def fun(q):
                    p=k+q*m
                    return np.vdot(v,J@(num(p)/(q*q+om*om)-Q(m,size))@v)
                a=quad(lambda q:fun(q).real,0,np.inf,weight='cos',wvar=u,limlst=400,epsabs=8e-12)[0]
                b=quad(lambda q:fun(q).imag,0,np.inf,weight='sin',wvar=u,limlst=400,epsabs=8e-12)[0]
                integ=(a+b)/np.pi
                rows.append((size,deg,x,u,y.real,closed,abs(y-closed),val,integ,abs(val-integ),err(H,adj(H))))
    run.save('resonance','size deg tangential u numerator analytic numerator_error expected integral integral_error herm_defect',rows)
    run.save('D3_covariance','size deg ordinary_min covariance_error',data)
    run.check('D3_vs_SO2',all(x[2]>.949 and (x[3]<1e-12 if x[1] in [0,60] else x[3]>.005) for x in data))
    run.check('resonant_Fourier',run.metric('resonance_direct_error',max(x[-2] for x in rows))<8e-12 and
               max(x[-1] for x in rows)<3e-13 and max(x[6] for x in rows)<3e-11)
    run.check('opposite_resonant_witness',all((r[4]<-.79 if r[1] else r[4]>.85) for r in rows if r[2]==4))
    # Time bump has integral 1, each tangent bump has L2 norm 1, with normalized
    # Lebesgue momentum measure. Tensor Gauss-Legendre. No spatial box cutoff.
    bumps=[]
    for h in [.08,.03,.01]:
        for d in [12,24,48,64]:
            z,a=roots_legendre(d)
            B=np.exp(-1/(1-z*z))
            a1=a*B; a1/=a1.sum()
            a2=a*B*B; a2/=a2.sum()
            x,z2,z3=np.meshgrid(4+h*z,1+h*z,h*z,indexing='ij')
            om=np.sqrt(1+x*x+z2*z2+z3*z3)
            F=sum(b*np.exp(-(0.12+t*h)*om) for t,b in zip(z,a1))
            mass=np.einsum('i,j,k->ijk',a2,a2,a2)*F**2/(2*om)
            for sign in [1,-1]:
                v=(om-x)**2/2+sign*.1*z2*(x+om)
                bumps.append((h,d,0 if sign==1 else 60,v.min(),v.max(),np.sum(mass*v)))
    run.save('resonance_bumps','halfwidth order deg min_num max_num norm',bumps)
    run.check('smooth_both_resonance_signs',all((r[-1]<-.032 and r[4]<0) if r[2]==60 else
                                                (r[-1]>.034 and r[3]>0) for r in bumps))
    run.check('smooth_resonance_refined',max(abs(a[-1]-b[-1]) for a,b in zip(bumps,bumps[2:]) if a[1]==48)<1e-11)

def highest(run):
    # Test leading-weight selection in both tensor representations, also nearly orthogonal.
    rows=[]
    for beta in np.radians([.01,.5,11,30,45,60,72,89.99]):
        R=eye.copy(); R[:2,:2]=[[np.cos(beta),-np.sin(beta)],[np.sin(beta),np.cos(beta)]]
        for d in [4,6]:
            J=rep(refl(eye[1]),d); K=rep(refl(R@eye[1]),d)
            U=np.exp(2j*beta)*mm(K,J)
            val=np.linalg.svd(U-np.eye(d),compute_uv=False)
            for m in [0,1,-1]:
                v0=eye[0]+1j*eye[1] if m==-1 else eye[0]-1j*eye[1] if m else eye[2]
                v=unit(v0 if d==4 else wedge(v0)@eye[3])
                vv=np.outer(v,np.conj(v))
                geom=mm(U,vv)
                rows.append((d,np.degrees(beta),m,int(np.sum(val<1e-11)),
                            err(geom,np.exp(2j*beta*(1+m))*vv),err(geom,vv)))
    run.save('top_mode','size deg weight fixed_dimension phase_error defect',rows)
    run.check('only_minus_weight_survives',all(a[3]==(1 if a[0]==4 else 2) and a[4]<2e-14 and
                                            (a[-1]<2e-14 if a[2]==-1 else a[-1]>1.e-4) for a in rows))


def nonlocal_exchange(run):
    """Unknown, invertible, not necessarily unitary, exchanges and a common nullspace."""
    rng=run.rng; rows=[]; factors=[]
    # The gamma and spectral multiplicity axes have sizes 4 and 2. A further
    # independent two-dimensional multiplicity allows noncommuting positive parts.
    masses=[0.,1.,-2.]
    weights=[np.array([[1,.4j],[-.4j,.16]]),np.array([[.5,.5],[.5,1.1]]),
        np.array([[.63,-.3j],[.3j,.5]])]
    I2=np.eye(2); I16=np.eye(16); zeros=np.zeros((2,2))
    def randinv(d):
        return mm(u_random(rng,d),np.diag(rng.uniform(.45,1.7,d)),u_random(rng,d))
    def S0(p):
        return block_diag(np.kron(sum(np.kron((m*eye-1j*lin(gam,p))/(p@p+m*m),B)
                       for B,m in zip(weights,masses)),I2),zeros)
    for j in range(12):
        if j%3==0:ns=directions()['fin']
        elif j%3==1:ns=directions()['dense']
        else:ns=[unit(rng.normal(size=4)) for o in range(4)]
        L,R=randinv(18),randinv(18)
        def S(p):return mm(L,S0(p),R)
        def X(p):return .5j*(S(p)-S(-p))
        Ws=[]
        for n in ns:
            P=randinv(2); P=mm(P,adj(P))
            # Active to inactive block must vanish, the converse is permitted.
            W=block_diag(np.kron(np.kron(lin(gam,n),I2),P),randinv(2))
            W[:16,16:]=rng.normal(size=(16,2))*.3
            Ws.append(mm(adj(R),W,np.linalg.inv(L)))
        # Infer the two physical complements solely from X(a). No latent basis is reused.
        a=ns[0]
        E,sig,Fh=np.linalg.svd(X(a))
        HE=E[:,:16]; HF=adj(Fh)[:,:16]
        projE=mm(HE,adj(HE));projF=mm(HF,adj(HF))
        def phys(p):return mm(adj(HE),S(p),HF)
        us=[mm(adj(HF),W,HE) for W in Ws]
        A=mm(us[0],adj(HE),X(a),HF)
        V=pos_pow(A,-.5); l,r=mm(V,us[0]),V
        def field(p):return mm(l,phys(p),r)
        def U(n):return adj(.5j*(field(n)-field(-n)))
        inferred=[U(x) for x in eye]
        cliff=max(err(mm(adj(z),v)+mm(adj(v),z),2*int(ii==kk)*I16)
                  for ii,z in enumerate(inferred) for kk,v in enumerate(inferred))
        Pset=[]
        for idx,(n,W,H) in enumerate(zip(ns,Ws,us)):
            Wp=mm(adj(r),H,np.linalg.inv(l))
            Us=lin(inferred,n)
            P=mm(Wp,adj(Us)); Pset.append(P)
            p=unit(rng.normal(size=4))*[.07,.64,1.31,8.][idx]
            S1=field(p); Rn=refl(n); C=pos_pow(P,-.5)
            cov=err(mm(W,S(Rn@p)),adj(mm(W,S(p))))
            kernel=max(err(mm(projE,S(p),projF),S(p)),err(mm(projF,W,HE),mm(W,HE)))
            conj=err(mm(C,Wp,S1,C),mm(Us,S1))
            rot=err(field(Rn@refl(a)@p),mm(adj(Us),S1,adj(Us)))
            unitarity=err(mm(adj(W),W),np.eye(18))
            posmin=np.linalg.eigvalsh(herm(P))[0]
            negerr=max(err(P,adj(P)),err(mm(P,S1),mm(S1,P)),err(mm(P,Us),mm(Us,P)))
            rows.append((j,idx,int(np.sum(sig>1e-11)),cov,kernel,cliff,conj,rot,negerr,posmin,unitarity))
        factors.append((j,err(Pset[0],I16),err(mm(Pset[1],Pset[2]),mm(Pset[2],Pset[1]))))
    run.save('nonlocal_exchange','case axis rank cov_error nullspace clifford congruence pair_rotation commutators min_P W_nonunitary',rows)
    run.save('positive_factors','case origin_error adjacents_noncommutation',factors)
    run.check('unknown_nonnormal_exchange',run.metric('normalization_max',max(max(x[3:9]) for x in rows))<3e-11 and
        all(x[2]==16 and x[9]>0 and x[-1]>.2 for x in rows))
    run.check('directional_factors_not_mutually_commuting',max(x[-1] for x in factors)>.05 and max(x[1] for x in factors)<2e-12)
    # Test the noncommuting rho,tau bound without simultaneous diagonalization.
    rows=[]
    for delta in [-.2,-.001,0.,.001,.2]:
        for j in range(8):
            A=randinv(2);B=mm(A,adj(A))
            R=pos_pow(B,.5); x=u_random(rng,2); mass=1.3
            D=mm(x,np.diag([-mass/3,mass*(1+delta)]),adj(x))
            T=mm(R,D,R)
            n=unit(rng.normal(size=4)); k=rng.normal(size=4); k-=k.dot(n)*n
            E=np.hypot(mass,norm(k)); J=lin(gam,n)
            H=np.kron(J,T)-1j*np.kron(mm(J,lin(gam,k)),B)
            W=np.kron(eye,B)*E
            bad=min(psd_min(W+H),psd_min(W-H))
            rows.append((delta,j,norm(k),norm(B@T-T@B),bad))
    run.save('tau_rho','excess case k commutator min_weight',rows)
    run.check('noncommuting_mass_bound_sharp',all((x[-1]<-1e-7 if x[0]>0 else
                      x[-1]>-5e-13) for x in rows) and max(x[-2] for x in rows)>1)


def contact(run):
    from vector import Q, close
    eta=np.array([1.,0.,0.,0.,0.,1.])/np.sqrt(2)
    K=.25*np.eye(6)-.35*np.outer(eta,eta)
    rng=run.rng; data=[]
    cov=lambda p:K+Q(p,6)/(p@p)
    for j,n in enumerate(directions()['fin']+directions()['dense']+[unit(rng.normal(size=4)) for j in range(56)]):
        u=unit(rng.normal(size=4)); p=rng.normal(size=4); proj=Q(u,6)
        J=exterior(refl(n)); D=cov(refl(n)@p)-mm(J,cov(p),J)
        data.append((j,eta@proj@eta,np.linalg.eigvalsh(cov(u))[0],
             .35*eta@np.linalg.solve(.25*np.eye(6)+proj,eta),norm(D),err(D,K-mm(J,K,J)),
             norm(close(u)@cov(u))))
    run.save('contact','sample projection min_C update_ratio reflection_error defect_error Bianchi',data)
    run.check('invisible_indefinite_contact',np.linalg.eigvalsh(K)[0]<-.0999 and
              all(abs(x[1]-.5)<2e-14 and x[2]>.01 and abs(x[3]-.84)<2e-14 and x[5]<2e-14 for x in data))
    run.check('contact_vacuum_block_distinguishes',data[0][4]>.49 and min(x[-1] for x in data)>.1)
    # Show promotion only within each connected block for the pullback counterexamples.
    T=np.diag([1.,1.,1.6,1.6]); inv=np.linalg.inv(T)
    rows=[]
    for d in [4,6]:
        def C(p):
            B=rep(inv,d)
            return mm(B,Q(T@p,d),B.T)/(1+(T@p)@(T@p))
        for angle in np.linspace(.015,np.pi/2-.01,16):
            for axis in [1,2]:
                n=eye[0]*np.cos(angle)+eye[axis]*np.sin(angle); J=rep(refl(n),d)
                R=refl(n)
                deficit=max(err(C(R@p),mm(J,C(p),J)) for p in eye)
                D=lambda p:C(R@p)-mm(J,C(p),J)
                nonconstant=max(norm(D(p)-D(2*p)) for p in eye)
                rows.append((d,angle,axis,deficit,nonconstant))
    run.save('disconnected','size angle_rad axis geometric_defect varying_defect',rows)
    run.check('disconnected_multiple_geometries',all(max(x[-2:])<2.e-14 if x[2]==1 else min(x[-2:])>1e-4 for x in rows))

if __name__=='__main__':
    run=Run('6C-common',614004)
    for task in [symbolic,frame,resonance,highest,nonlocal_exchange,contact]: task(run)
    run.done()

