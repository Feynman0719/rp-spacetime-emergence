"""6C-V: geometric vector and two-form tests. Use p p^T, never p p^*,
inside Euclidean polynomial symbols evaluated at complex poles."""
from bench import *
from itertools import combinations, permutations, product
from scipy.linalg import norm as snorm
from scipy.special import roots_legendre
from scipy.integrate import quad_vec

pairs=list(combinations(range(4),2))
e=np.eye(4)
def mm(a,*rest):
    for b in rest:
        a=np.einsum('ij,jk->ik',a,b)
    return a
def wedge(p):
    return np.array([p[i]*e[j]-p[j]*e[i] for i,j in pairs])
def close(p):
    ident=np.eye(6)
    return np.array([p[i]*ident[pairs.index((j,k))]-p[j]*ident[pairs.index((i,k))]
                     +p[k]*ident[pairs.index((i,j))] for i,j,k in combinations(range(4),3)])
def exterior(A):
    return np.array([[A[i,k]*A[j,l]-A[i,l]*A[j,k] for k,l in pairs] for i,j in pairs])
def Q(p,d):
    return np.outer(p,p) if d==4 else mm(wedge(p),wedge(p).T)
def rep(R,d):return R if d==4 else exterior(R)
def scale(p,d):
    return p*p if d==4 else np.array([p[i]**2+p[j]**2 for i,j in pairs])
def tan(n,z): return z-n*(n@z)
def rank(H,tol=1.e-10):
    a=np.linalg.eigvalsh(herm(H)); return int(np.sum(a>a[-1]*tol))
def poly(p,d,a,b): return a*np.eye(d)+b*Q(p,d)
def pole(n,k,m,d,a,b):
    om=np.hypot(norm(k),m)
    return mm(rep(refl(n),d),poly(k-1j*om*n,d,a,b))
def direct(n,k,m,d,a,b,u,v):
    # Remove the known constant polynomial in q. The rest is C0.
    J=rep(refl(n),d); w=np.hypot(norm(k),m)
    contact=b*Q(n,d)
    def fn(q):
        p=k+q*n
        return np.vdot(v,J@(poly(p,d,a,b)/(q*q+w*w)-contact)@v)
    # f(-q)=f(q)^* by reflection symmetry of the polynomial and Hermiticity
    x=quad(lambda q:fn(q).real,0,np.inf,weight='cos',wvar=u,epsabs=3e-11,limlst=400)[0]
    y=quad(lambda q:fn(q).imag,0,np.inf,weight='sin',wvar=u,epsabs=3e-11,limlst=400)[0]
    return (x+y)/np.pi
def standard(run):
    rows=[]; quadr=[]; ident=[]; rng=run.rng
    for i,n in enumerate(directions()['fin']+directions()['dense']+[unit(rng.normal(size=4)) for _ in range(72)]):
        k=unit(tan(n,rng.normal(size=4)))*10.**rng.uniform(-1.,.48)
        for m in [0.,.05,.8,2.5]:
            w=np.hypot(m,norm(k)); pc=k-1j*w*n
            for d in [4,6]:
                for label,a,b,expected in [('Q',0.,1.,1 if d==4 else (2 if m==0 else 3)),
                                  ('m2I+Q',m*m,1.,(1 if d==4 else 2) if m==0 else 3),
                                  ('mixed',.4*m*m,1.,(1 if d==4 else 2) if m==0 else d)]:
                    H=pole(n,k,m,d,a,b)
                    ev=np.linalg.eigvalsh(herm(H))
                    rows.append((i,d,m,norm(k),label,err(adj(H),H),ev[0]/ev[-1],rank(H),expected,ev[-1]))
                    if i<5:
                        v=unit(rng.normal(size=d)+1j*rng.normal(size=d)); u=.71
                        val=direct(n,k,m,d,a,b,u,v)
                        res=np.vdot(v,H@v)*np.exp(-w*u)/(2*w)
                        quadr.append((i,d,m,label,val,res.real,abs(val-res)))
            L=wedge(pc); GP=poly(pc,4,m*m,1.)
            ident.append((i,m,norm(close(pc)@L),err(mm(L,GP,L.T),m*m*Q(pc,6)),
                          err(mm(L.T,Q(pc,6)),-m*m*L.T),
                          norm(pc@GP),err(mm(Q(pc,6),Q(pc,6)),-m*m*Q(pc,6))))
    run.save('polarization','j d m k mode herm min_over_max rank expected max_eig',rows)
    run.save('direct_fourier','j d m mode direct residue abs_err',quadr)
    run.save('shell','j m d2 proca_F divergence pGP Q_squared',ident)
    run.check('correct_pole_ranks',all(x[7]==x[8] for x in rows))
    run.check('physical_residues',run.metric('min_over_max',min(x[6] for x in rows))>-2e-11 and max(x[5] for x in rows)<2e-11)
    run.check('subtracted_integrals',run.metric('Fourier_err',max(x[-1] for x in quadr))<2.e-10)
    run.check('identities_on_shell',run.metric('shell_max_abs_or_scaled',max(max(x[2:]) for x in ident))<2.e-10)
    # Control: geometric factor omitted on the normal component.
    k=e[1]; n=e[0]; m=.8
    wrong=(np.eye(4)+np.outer(k-1j*np.hypot(m,1.)*n,k-1j*np.hypot(m,1.)*n)/m**2)[0,0]
    run.check('wrong_internal_reflection_negative',wrong.real<0 and abs(wrong.imag)<1e-14)
    run.metric('no_reflection_nn',wrong.real)

def mass_limit(run):
    rows=[]; checks=[]; gauges=[]; rng=run.rng
    k=e[1]; n=e[0]
    # Normalized residues are tabulated before multiplication by exp(-w u)/(2w).
    for m in [1.,.3,.1,.03,.01,.003,.001,1e-4,1e-6,1.e-8,0.]:
        w=np.hypot(m,1.)
        H=pole(n,k,m,6,0.,1.)
        A=pole(n,k,m,4,m*m,1.)
        # At k=e1, the third eigenvalue is exactly m^2 even at tiny m.
        exact_H=np.array([0.,0.,0.,m*m,2+m*m,2+m*m])
        exact_A=np.array([0.,m*m,m*m,2+m*m])
        vals=np.linalg.eigvalsh(herm(H)); a=np.linalg.eigvalsh(herm(A))
        p=k-1j*w*n
        # Reflected joint (F,mA) residue. F=i L A. Each transpose uses analytic p.
        J=exterior(refl(n)); R=refl(n)
        cross=1j*m*mm(J,wedge(p))
        whole=np.block([[H,cross],[-1j*m*mm(R,wedge(p).T),A]])
        difference=norm(H-pole(n,k,0.,6,0.,1.))
        rows.append((m,w,m*m,vals[-3],rank(H),rank(A),rank(whole),err(exact_H,vals),
                    err(exact_A,a),difference,norm(cross),psd_min(whole),err(whole,adj(whole))))
    run.save('limit','m omega long_exact computed_3rd F_rank_numeric mA_rank_numeric joint_rank err_F err_mA norm_delta_F cross_norm joint_min joint_herm',rows)
    run.check('exact_rank_spectra',max(max(x[7:9]) for x in rows)<1.e-13)
    run.check('joint_rank_and_sign',all(x[6]==3 and x[11]>-1.e-13 and x[12]<1.e-13 for x in rows))
    run.metric('limit_cross_m1e-6',rows[-3][10])
    for j in range(84):
        p=rng.normal(size=4)
        L=wedge(p); s=p@p; m=10.**rng.uniform(-1.,.6)
        F=Q(p,6)/(s+m*m); V=poly(p,4,1.,1./(m*m))/(s+m*m)
        w=unit(rng.normal(size=6)); current=L.T@w
        checks.append((j,m,norm(p),abs(p@current),err(mm(L,V,L.T),F),
                       abs(current@V@current-w@F@w),abs(current@V@current-current@current/(s+m*m)),
                       err(mm(L.T,Q(p,6)/s),L.T),err(mm(close(p),F),np.zeros((4,6)))))
        for xi in [0.,1.,2.,5.]:
            gauge=(np.eye(4)+(xi-1)*np.outer(p,p)/s)/s
            gauges.append((j,xi,err(mm(L,gauge,L.T),Q(p,6)/s),
                           abs(current@gauge@current-current@current/s)))
    run.save('Ward','j m p p_dot_j A_to_F currents F_equals_conserved Maxwell_contact Bianchi',checks)
    run.save('gauge','j xi F_delta j_delta',gauges)
    run.check('conserved_current_and_contact',run.metric('ward_max',max(max(x[3:]) for x in checks))<1.e-11)
    run.check('gauge_independence',run.metric('gauge_max',max(max(x[2:]) for x in gauges))<3e-12)
    # Averaged distributional m->0 test on R^4 with exp(-s), normalized volume.
    rates=[]
    from scipy.special import exp1
    for m in [1.,.1,.01,1e-3,1e-4,1e-5]:
        z=m*m
        # int s exp(-s) tr(C_F(0)-C_F(m)) ds
        integral=3*z*quad(lambda v:np.exp(-np.exp(v)+2*v)/(np.exp(v)+z),-75,5,
                           points=[np.log(z),0.],epsabs=3.e-13,epsrel=5e-13)[0]
        exact=3*z*(1-z*np.exp(z)*exp1(z))
        rates.append((m,integral,exact,integral/z,abs(integral/exact-1)))
    run.save('weak_limit','m integral exact divided_by_m2 relerr',rates)
    run.check('weak_mass_limit',max(x[-1] for x in rates)<2e-12 and abs(rates[-1][3]-3)<1e-7)
def defect(run):
    # Signed-permutation covariant, with extra diagonal sum of squares.
    # Coefficients are a,b,z in [a I + b Q + z diag(scale)]/(s+lambda).
    rows=[]; rng=run.rng
    n0=e[0]; nd=unit(e[0]-e[1]); tt=unit(e[0]+e[1]); g=unit(e[1]-e[2]); h=unit(e[1]+e[2])
    for d in (4,6):
        for eps in (-1.,-.01,-1.e-5,0.,1.e-5,.01,1.):
            a=.5; b=1.0
            for k2 in [1.,1.e2,1.e4,1.e6]:
                for sign,n,k,t in [('-',n0,np.sqrt(k2)*h,g),('+',nd,np.sqrt(k2)*e[2],tt)]:
                    mode=t if d==4 else wedge(t)@e[3]
                    p=k-1j*np.sqrt(1+k2)*n
                    H=rep(refl(n),d)@(poly(p,d,a,b)+eps*np.diag(scale(p,d)))
                    y=np.vdot(mode,H@mode)
                    expected=a+eps*k2/2 if sign=='-' else a-eps*(1+k2)/2
                    # test at time-sum 1/w to avoid masking an ultraviolet negative pole
                    u=1/np.sqrt(1+k2)
                    rows.append((d,eps,k2,sign,y.real,expected,abs(y-expected)/max(1.,k2),
                                 u,y.real*np.exp(-1)*u/2))
    run.save('defect','size epsilon k_sq channel witness prediction scaled_error u time_value',rows)
    run.check('both_defect_signs',all(min(x[-1] for x in rows if x[0]==d and x[1]==eps)<0
                for d in (4,6) for eps in (-1.,-.01,-1.e-5,1.e-5,.01,1.)))
    run.check('defect_scaling',max(x[6] for x in rows)<3.e-14)
    run.check('control_zero_defect',min(x[-1] for x in rows if x[1]==0)>0)
    # Model a=.5, b=0, epsilon=1. All coordinate signs positive; a diagonal fails.
    cov=[]; axis=[]
    for d in (4,6):
        C=lambda p:(.5*np.eye(d)+np.diag(scale(p,d)))/(1+p@p)
        for j in range(20):
            p=rng.normal(size=4)
            rot=np.linalg.qr(rng.normal(size=(4,4)))[0]
            y=rep(rot,d)
            de=max(err(C(refl(n)@p),mm(rep(refl(n),d),C(p),rep(refl(n),d))) for n in directions()['fin'])
            cov.append((d,j,de,err(C(rot@p),mm(y,C(p),y.T))))
        for j,n in enumerate(directions()['axes']+[nd]):
            k=e[2] if j==4 else tan(n,rng.normal(size=4))
            p=k-1j*np.hypot(1.,norm(k))*n
            H=rep(refl(n),d)@(.5*np.eye(d)+np.diag(scale(p,d)))
            axis.append((d,j,norm(k),psd_min(H)))
    run.save('permutation','d j D_fin_error SO4_error',cov)
    run.save('axis','d j k relative_min',axis)
    run.check('finite_symmetry_only',max(x[2] for x in cov)<1e-13 and max(x[3] for x in cov)>.2)
    run.check('axes_vs_diagonal',all(x[3]<0 if x[1]==4 else x[3]>0 for x in axis))
    # Worsening spin-1 and spin-0 parts in the isotropic tensor ansatz.
    parts=[]
    for d in (4,6):
        for a,b in [(-1.,1.),(2.,1.),(.5,1.),(0.,1.),(1.,1.)]:
            H=pole(n0,.01*e[1],1.,d,a,b)
            parts.append((d,a,b,psd_min(H)))
    run.save('parts','d alpha beta relative_min',parts)
    run.check('mass_sector_inequalities',all(x[-1]<-.01 if x[1]<0 or x[1]>x[2] else x[-1]>-1.e-13 for x in parts))

def anisopoles(run):
    # Sum four anisotropic Maxwell-type F covariances with permuted metrics.
    # Every summand is a pullback of the standard rational two-form propagator.
    rng=run.rng; pmetric=[np.eye(4)+2*np.outer(n,n) for n in e]
    inv=[np.linalg.inv(g) for g in pmetric]
    def mf(p,m):
        L=wedge(p)
        return sum(mm(L,J,L.T)/(p@G@p+m*m) for G,J in zip(pmetric,inv))
    rows=[]; crows=[]
    nd=unit(e[0]-e[1]); tt=unit(e[0]+e[1])
    b=wedge(tt)@e[2]; J=exterior(refl(nd))
    for m in [0.,.3,1.,2.]:
        for x in [.4,1.,2.5,5.]:
            for fact in [1.,2.,3.]:
                u=fact*2*np.pi/x
                w=np.sqrt(.75*x*x+.5*m*m); omega=np.hypot(x,m)
                v=x*x*(np.exp(-u*w)*np.cos(x*u/2)/(2*w)+2*np.exp(-u*omega)/(3*omega))
                direct=quad(lambda q:b@J@mf(q*nd+x*tt,m)@b,0,np.inf,
                            weight='cos',wvar=u,limlst=400,epsabs=3.e-12)[0]/np.pi
                rows.append((m,x,fact,u,w,omega,v,direct,abs(v-direct)))
        for j in range(32):
            p=rng.normal(size=4); C=mf(p,m)
            dc=max(err(mf(refl(n)@p,m),mm(exterior(refl(n)),C,exterior(refl(n)))) for n in directions()['fin'])
            n=e[j%4]; k=tan(n,rng.normal(size=4))
            lows=[]
            for g,ig in zip(pmetric,inv):
                q=-1j*np.sqrt((k@g@k+m*m)/(n@g@n))
                L=wedge(k+q*n)
                H=mm(exterior(refl(n)),L,ig,L.T)
                lows.append(psd_min(H))
            crows.append((m,j,norm(close(p)@C),dc,min(lows),psd_min(C)))
    run.save('aniso_Gram','m x multiple u decay1 decay2 exact integral abs_error',rows)
    run.save('aniso_control','m j Bianchi discrete_cov axis_rel_min Euclidean_min',crows)
    run.check('permuted_metrics_invariant_closed_axes',all(max(r[2:4])<1.e-12 and min(r[-2:])>-1.e-12 for r in crows))
    run.check('oscillatory_pole_test',run.metric('aniso_integral_error',max(x[-1] for x in rows))<1.e-10)
    sample=[r for r in rows if r[0]==0 and r[1]==1 and r[2]==1][0]
    run.check('tilted_closed_negative',run.metric('closed_Gram_exact',sample[6])<-.001 and sample[7]<-.001)
    # Local polynomial with the same RP as ordinary Maxwell for D_fin, not SO(4).
    # Numerical witnesses are obtained before discarding contact terms.
    polynomial=[]
    for j in range(64):
        p=unit(rng.normal(size=4)); rot=np.linalg.qr(rng.normal(size=(4,4)))[0]
        H=lambda z:sum(z**4)
        c=lambda z:H(z)**2*Q(z,6)/(z@z)
        n=directions()['fin'][j%4]; J=exterior(refl(n)); k=unit(tan(n,rng.normal(size=4)))
        pc=k-1j*n
        Y=exterior(rot)
        polynomial.append((j,err(c(refl(n)@p),mm(J,c(p),J)),
                          err(c(rot@p),mm(Y,c(p),Y.T)),psd_min(H(pc)**2*mm(J,Q(pc,6))),
                          norm(close(p)@c(p)),abs(H(pc).imag)))
    run.save('UV_polynomial','j finite_symmetry generic_rotation pole_rel_min Bianchi H_imag',polynomial)
    run.check('high_derivative_closed_example',all(max(r[1],r[4],r[5])<3.e-12 and r[3]>-1.e-12 for r in polynomial)
              and max(r[2] for r in polynomial)>.1)

def proca4(run):
    # Temporal Schwinger function of the spatial potential for the 4th-stage example.
    # For tau>0: sqrt(R) exp(-tau*h(k)) sqrt(R)/(2 omega).
    # Test the spatial transpositions in D_fin, independent of any A_0 convention.
    from scipy.linalg import expm
    eye=np.eye(3); x,y,z=eye
    def skew(t):
        a,b,c=t
        return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
    rows=[]
    for lam in [0.,.01,.1,.2]:
        def data(k):
            w=np.hypot(norm(k),1.)
            v=lam*y; b=lam*x
            W=np.cross(v,k)+w*b-k*(b@k)/(w+1)
            h=((1-lam)*w-lam*k[2])*eye+1j*skew(W)
            D=eye+np.outer(k,k)/(w+1)
            return h,D,w
        def K(k,u):
            h,D,w=data(k)
            return mm(D,expm(-u*h),D)/(2*w)
        for r in [0.,.2,1.,4.]:
            k=r*z
            R=refl(unit(y-z)); u=.8
            h,D,w=data(k)
            branch=np.array([(1-i*lam)*w-i*lam*r for i in (2,1,0)])
            p,q=K(k,u),K(R@k,u)
            rows.append((lam,r,err(p,adj(p)),psd_min(p),err(p,mm(R,q,R)),abs(np.trace(h)-np.trace(data(R@k)[0])),
                         err(np.linalg.eigvalsh(h),branch),err(K(k,0.),(eye+np.outer(k,k))/(2*w))))
    run.save('Proca4','lambda k herm min covariance_error trace_h_difference branches u0_error',rows)
    run.check('Proca4_reference_recovery',max(max(x[2],x[6],x[7]) for x in rows)<1e-12 and min(x[3] for x in rows)>0)
    run.check('Proca4_spatial_swap',all(x[4]>1.e-6 if x[0]>0 and x[1]>0 else x[4]<2.e-12 for x in rows if x[1]>0))
    run.metric('Proca4_swap_error',next(x[4] for x in rows if x[0]==.2 and x[1]==1.))

def exact_rank(run):
    # Exact linear covariance constraints. No tensor type is selected in advance.
    import sympy as sy
    import itertools
    def symmetric(R,sym=True):
        n=R.rows
        ix=list(combinations(range(n),2))
        if sym: ix=[(i,i) for i in range(n)]+ix
        def entry(i,j,u,v):
            return R[i,u]*R[j,v]+(1 if sym else -1)*R[i,v]*R[j,u] if u!=v else R[i,u]*R[j,v]
        return sy.Matrix([[entry(i,j,u,v) for u,v in ix] for i,j in ix])
    basis=[sy.eye(4)[:,j] for j in range(4)]
    ns=dict(axes=basis,fin=[basis[0]]+[a-b for a,b in zip(basis,basis[1:])],
            dense=[basis[0]]+[basis[0]+2*x for x in basis[1:]])
    rows=[]
    for d in [4,6]:
        for group,vv in ns.items():
            for degree in [0,1,2]:
                systems=[]
                for v in vv:
                    R=sy.eye(4)-2*v*v.T/(v.dot(v))
                    Y=R if d==4 else symmetric(R,False)
                    # coordinate column of quadratic monomials transforms by symmetric(R).
                    F=symmetric(Y,degree!=1)
                    Z=[sy.eye(1),R,symmetric(R)][degree]
                    # Matrix of unknowns X solves X Z = F X, in row-major order.
                    A=sy.kronecker_product(sy.eye(F.rows),Z.T)-sy.kronecker_product(F,sy.eye(Z.rows))
                    systems.append(sy.SparseMatrix(A))
                D=sy.SparseMatrix.vstack(*systems)
                rank=sy.polys.matrices.DomainMatrix.from_Matrix(D).rank()
                rows.append((d,group,degree,D.cols,rank,D.cols-rank))
    run.save('tensor_rank','size group degree variables rank nullity',rows)
    run.check('tensor_covariance_dimensions',all(r[-1]==([1,0,3] if r[1]=='fin' else [1,0,2])[r[2]]
                     for r in rows if r[1]!='axes'))
    p=sy.Matrix(sy.symbols('p0:4'))
    L=sy.Matrix([list(p[i]*basis[j]-p[j]*basis[i]) for i,j in pairs])
    zz=sy.eye(6)
    W=sy.Matrix([list(p[i]*zz[:,pairs.index((j,k))]-p[j]*zz[:,pairs.index((i,k))]
                   +p[k]*zz[:,pairs.index((i,j))]) for i,j,k in combinations(range(4),3)])
    Q=L*L.T
    z=sy.diag(*[p[i]**2+p[j]**2 for i,j in pairs])
    s=p.dot(p)
    def zero(A):return all(x.expand()==0 for x in A)
    run.check('symbolic_Ward_and_Q',zero(W*Q) and zero(L.T*Q-s*L.T) and zero(Q*Q-s*Q) and zero(L*p))
    polys=[W,W*s,W*Q,W*z]
    equations=[]
    for row in range(4):
        for col in range(6):
            coeffs=[sy.Poly(x[row,col],*p) for x in polys]
            for v in set.union(*[set(b.monoms()) for b in coeffs]):
                equations.append([b.coeff_monomial(v) for b in coeffs])
    T=sy.Matrix(equations)
    run.check('closed_numerator_dimension_one',T.rank()==3 and T[:,2].is_zero_matrix)

def continuum(run):
    # d beta=exp(-lambda)/sqrt(pi lambda) dlambda, d alpha = .37 lambda d beta
    from scipy.special import erfcx
    rng=run.rng
    rows=[]
    for d in [4,6]:
        for idx,n in enumerate(directions()['fin']+directions()['dense']):
            k=unit(tan(n,rng.normal(size=4)))*rng.uniform(.15,1.3)
            u=.85
            J=rep(refl(n),d)
            v=unit(rng.normal(size=d)+1j*rng.normal(size=d))
            def ab(s):
                b=np.sqrt(np.pi/s)*erfcx(np.sqrt(s))
                return .37*(1-s*b),b
            def fn(q):
                a,b=ab(q*q+k@k)
                return np.vdot(v,J@(poly(k+q*n,d,a,b)-Q(n,d))@v)
            x=quad(lambda q:fn(q).real,0,np.inf,weight='cos',wvar=u,epsabs=2.e-10,limlst=500)[0]
            y=quad(lambda q:fn(q).imag,0,np.inf,weight='sin',wvar=u,epsabs=2.e-10,limlst=500)[0]
            def integrand(m):
                w=np.hypot(norm(k),m)
                return np.exp(-m*m-u*w)/(w*np.sqrt(np.pi))*pole(n,k,m,d,.37*m*m,1.)
            K,est=quad_vec(integrand,0,12,epsabs=1e-12,epsrel=1e-12)
            val=np.vdot(v,K@v)
            rows.append((d,idx,norm(k),psd_min(K),val.real,(x+y)/np.pi,abs(val-(x+y)/np.pi),est))
    run.save('continuum','size j k relative_min residue_integral momentum_integral abs_diff estimate',rows)
    run.check('continuous_vector_and_form_spectrum',run.metric('continuum_error',max(r[6] for r in rows))<1.e-9
                 and min(r[3] for r in rows)>-1.e-12)

if __name__=='__main__':
    run=Run('6C-V',614003)
    for task in [standard,mass_limit,defect,anisopoles,proca4,exact_rank,continuum]:task(run)
    run.done()
