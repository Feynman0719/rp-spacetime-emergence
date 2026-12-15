"""6C-M: transverse slices, Hankel tests, Gaussian shells and infrared checks."""
from bench import Run,err,norm,unit,adj,psd_min,directions,refl,mp,np,quad
from scipy.special import kv, gamma, j1, roots_legendre
from scipy.interpolate import BSpline
import sympy as sy

def K(alpha,k,t):
    nu=alpha-.5
    return (t/(2*k))**nu*kv(nu,k*t)/(np.sqrt(np.pi)*gamma(alpha))
def Kmp(a,k,t):
    nu=a-mp.mpf('.5')
    return (t/(2*k))**nu*mp.besselk(nu,k*t)/(mp.sqrt(mp.pi)*mp.gamma(a))
def schwinger(alpha,k,t):
    # Independent heat-kernel integral, log of the proper time.
    z=k*t
    f=lambda x: np.exp((alpha-.5)*x-np.exp(x)-.25*z*z*np.exp(-x))
    cuts=sorted(set([2*np.log(z)-7.,2*np.log(z)-2.,np.log(z),0.,5.]))
    return k**(1-2*alpha)*sum(quad(f,a,b,epsabs=3.e-14,epsrel=5.e-13)[0]
                        for a,b in zip(cuts,cuts[1:]))/(2*np.sqrt(np.pi)*gamma(alpha))
def infrared(run):
    rows=[]
    for a in [.5,1.,1.5]:
        for k0 in ['1','0.1','0.001','0.000001','0.0000000001']:
            k=float(k0)
            for mode in ['fixed_t','fixed_kt']:
                den=1. if mode=='fixed_t' else k
                t1=.23/den; t2=.89/den
                us=np.array([2*t1,t1+t2,2*t2])
                z=K(a,k,us)
                x=np.array([schwinger(a,k,t) for t in us])
                independent=max(abs(x/z-1))
                dets=[]
                for prec in [55,90]:
                    with mp.workdps(prec):
                        w=mp.mpf(k0)
                        denm=1 if mode=='fixed_t' else w
                        y=[Kmp(mp.mpf(a),w,mp.mpf(t)/denm) for t in ['.46','1.12','1.78']]
                        dets.append(1-y[1]**2/(y[0]*y[2]))
                rows.append((a,k,mode,t1,t2,*z,independent,1-z[1]**2/(z[0]*z[2]),
                             mp.nstr(dets[1],30),float(abs(dets[0]-dets[1]))))
    run.save('IR','alpha k mode t1 t2 H11 H12 H22 rel_heat det_norm64 det_norm90 delta55_90',rows)
    run.check('heat_kernel_vs_Bessel',run.metric('rel_heat_max',max(r[8] for r in rows))<8e-12)
    run.check('two_precisions',max(r[-1] for r in rows)<1e-51)
    run.check('fractional_signs_and_massless_null',
              all(float(r[10])*(1-r[0])>0 if r[0]!=1 else abs(float(r[10]))<1e-85 for r in rows))
    run.metric('alpha1p5_det_norm_k1',float(rows[20][10]))
    run.metric('alpha1p5_det_norm_k1e-10',float(rows[28][10]))
    # Independent cosine integral for k=1, also conditionally convergent alpha=1/2.
    rows=[]
    for a in [.5,1.,1.5]:
        for u in [.13,.46,1.12,1.78,3.0,6.3]:
            val,bound=quad(lambda q:(1+q*q)**(-a),0,np.inf,weight='cos',wvar=u,
                          limlst=500,epsabs=4e-13)
            rows.append((a,u,val/np.pi,K(a,1.,u),abs(val/np.pi-K(a,1.,u)),bound/np.pi))
    run.save('cosine','alpha u cosine exact abs_error quad_err_est',rows)
    run.check('direct_cosine',run.metric('abs_cosine_max',max(r[4] for r in rows))<2e-12)
    rows=[]
    for a in [.5,1.,1.5]:
        for width in [.08,.03,.01,.003]:
            for order in [20,40]:
                z,w=roots_legendre(order)
                bump=w*np.exp(-1/(1-z*z)); bump/=bump.sum()
                # Tangent packet in radius centred at k=1 and two time bumps.
                t=np.array([.23,.89])[:,None]+width*z
                u=t[:,None,:,None]+t[None,:,None,:]
                H=sum(c*np.einsum('abij,i,j->ab',K(a,k,u),bump,bump)
                      for k,c in zip(1+width*z,bump))
                e,V=np.linalg.eigh(H)
                rows.append((a,width,order,*H.ravel(),*e,*V[:,0],np.linalg.det(H)))
    run.save('bump','alpha width order H11 H12 H21 H22 min_eig max_eig w1 w2 det',rows)
    run.check('smooth_wavepacket_negative_for_3over2',all(r[7]<-.001 if r[0]>1 else r[7]>0 for r in rows))
    run.metric('negative_bump_width0p03',rows[19][7])
    run.check('bump_refinement',run.metric('bump_delta_orders',max(abs(a[7]-b[7]) for a,b in zip(rows[::2],rows[1::2])))<1e-7)

def measure(run):
    # Matrix measure with atoms and a continuum d(lambda)/(pi sqrt(lambda)).
    Z=np.array([[1.,.5],[.5,.25]])
    A=np.array([[1.,.75],[.75,2.]])
    B=np.array([[.4,.6],[.6,.9]])
    run.check('noncommuting_residues',norm(Z@B-B@Z)>.15 and norm(Z@A-A@Z)>.15)
    f=lambda s:Z/s+A/(s+2)+B/np.sqrt(s)
    rows=[]
    for s in np.logspace(-16,6,23):
        # lambda = s * tan(theta)^2
        x=quad(lambda t: 2/(np.pi*np.sqrt(s)*np.cos(t)**2*(1+np.tan(t)**2)),
               0,np.pi/2,epsabs=1e-10,epsrel=2e-12)[0]
        # independent log integration of the continuum
        y=quad(lambda t:1/(np.pi*np.cosh(t)), -45,45,epsabs=2e-13,epsrel=1e-12)[0]/np.sqrt(s)
        recomposed=Z/s+A/(s+2)+B*y
        rows.append((s,err(recomposed,f(s)),norm(s*f(s)-Z),norm(s*f(s)-Z)/np.sqrt(s),
                     abs(x/y-1)))
    run.save('atom','s error_spectral residual_Z0 divided_sqrt_s spectral_integral_delta',rows)
    run.check('IR_residue',run.metric('atom_residual_s1e-16',rows[0][2])<2e-8 and abs(rows[0][3]-norm(B))<3e-8)
    run.check('spectral_quadratures',max(max(r[1],r[4]) for r in rows)<4e-13)
    rows=[]
    for k in [1.e-6,.003,.27,1.,6.]:
        t=np.array([.12,.35,.62,1.3,2.2])
        u=t[:,None]+t[None,:]
        H=np.kron(K(1,k,u),Z)+np.kron(K(1,np.hypot(k,np.sqrt(2)),u),A)+np.kron(K(.5,k,u),B)
        rows.append((k,psd_min(H),np.linalg.eigvalsh(H)[-1],np.trace(H)))
    run.save('matrix_gram','k relative_min max_eig trace',rows)
    run.check('mixed_matrix_gram',min(q[1] for q in rows)>-1.e-12)
    rows=[]
    for i in range(48):
        a=10.**run.rng.uniform(-5,1); b=a+10.**run.rng.uniform(-4,2)
        lams=np.array([0.,.2,3.4]); W=[Z,A,B]
        def moments(y,j):
            return sum(w/((1+lam+y)**(j+1)) for w,lam in zip(W,lams))
        # reconstruct support from Hankel generalized eigenvalues of scalar trace.
        from scipy.linalg import eigvalsh
        def atoms(y):
            h=np.array([np.trace(moments(y,j)) for j in range(6)])
            idx=np.add.outer(np.arange(3),np.arange(3))
            v=eigvalsh(h[idx+1],h[idx])
            return np.sort(1/v-1),np.linalg.cond(h[idx])
        ya,ca=atoms(a); yb,cb=atoms(b)
        rows.append((a,b,ca,cb,max(abs(ya-a-lams)),max(abs(yb-b-lams)),max(abs(ya+b-a-yb))))
    run.save('shift','a b condA condB support_errorA support_errorB shift_error',rows)
    run.metric('shift_raw_max',max(x[-1] for x in rows))
    clean=[r for r in rows if max(r[2:4])<1e8]
    run.metric('shift_conditioned_count',len(clean))
    run.check('shift_atoms_conditioned',len(clean)>20 and max(r[-1] for r in clean)<1e-5)
    # Repeat all 48 shifts by arbitrary-precision Hankel recurrence/root extraction.
    precrows=[]
    for r in rows:
        with mp.workdps(85):
            a,b=map(lambda v:mp.mpf(str(v)),r[:2])
            def masses(y):
                h=[sum(w/(1+z+y)**(i+1) for z,w in zip(
                    [0,mp.mpf('.2'),mp.mpf('3.4')],[mp.mpf('1.25'),3,mp.mpf('1.30')])) for i in range(6)]
                H=mp.matrix([[h[u+v] for v in range(3)] for u in range(3)])
                c=mp.lu_solve(H,-mp.matrix(h[3:6]))
                return sorted([1/z-1 for z in mp.polyroots([1]+list(c)[::-1],maxsteps=300,extraprec=150)])
            ya,yb=masses(a),masses(b)
            errors=[abs(t-a+b-u) for t,u in zip(ya,yb)]
            precrows.append((str(a),str(b),mp.nstr(max(errors),14)))
    run.save('shift_mp','a b shift_error85',precrows)
    run.check('shift_high_precision_all',run.metric('shift_85digit_max',max(float(r[2]) for r in precrows))<1.e-55)

def rotation(run):
    rows=[]; ns=directions()
    for _ in range(90):
        p=run.rng.normal(size=4)
        f=lambda x:np.prod(1/(1+x*x))
        n=ns['fin'][1]
        x=unit(p); y=unit(np.ones(4))
        rows.append((*p,abs(f(p)-f(refl(n)@p)),abs(f(x)-f(y))))
    run.save('permutation','p0 p1 p2 p3 reflected generic_rotation',rows)
    run.check('discrete_not_continuous',max(r[-2] for r in rows)<2e-14 and max(r[-1] for r in rows)>.04)
    # f(q) = (1+q^2/2)^(-2), Fourier constant times (1+w*u)exp(-w*u).
    t,h,w=sy.symbols('t h w',positive=True)
    g=lambda s:(1+w*s)*sy.exp(-w*s)
    run.check('diagonal_double_pole_negative',sy.simplify(
        g(2*t)*g(2*t+2*h)-g(2*t+h)**2+(h*w)**2*sy.exp(-w*(4*t+2*h)))==0)
    # Boundedness estimate of analytic charts on sectors, also small angles.
    rows=[]
    for ang in [0.001,1,30,45,60,89.999]:
        beta=np.deg2rad(ang); d=np.sqrt((1-abs(np.cos(2*beta)))/2)
        for theta in np.arange(0,360,.5):
            phi=np.deg2rad(theta); v=max(abs(np.sin(2*phi)),abs(np.sin(2*(phi-beta))))
            rows.append((ang,theta,d,v))
    run.save('charts','beta_deg theta_deg lower peak',rows)
    run.check('angular_chart_bound',min(x[3]-x[2] for x in rows)>-1e-11)

def realspace(run):
    # Test the 3-dimensional KG propagator after convolution with a compact radial probe.
    p=12; h=.32/p; t=1.
    b=BSpline.basis_element(np.arange(p+1),extrapolate=False)
    def marginal(z):
        return 0. if abs(z)>=h*p else float(b((z+p*h)/(2*h))/(2*h))
    def avg(r,d):
        return (marginal(r-d)-marginal(r+d))/(4*np.pi*r*d)
    def physical(m,d):
        shell=t*avg(t,d)
        def integrand(r):
            z=m*np.sqrt(max(t*t-r*r,0.))
            return -m*m*r*r*avg(r,d)*(.5 if z==0 else j1(z)/z)
        edges=sorted({0.,t}|{d+j*2*h for j in range(-p//2,p//2+1) if 0<d+j*2*h<t})
        return shell+sum(quad(integrand,x,y,epsabs=2e-13)[0] for x,y in zip(edges,edges[1:]))
    rows=[]
    for m in [0,1e-6,.3,2.3,5.1]:
        for d in [.45,.9,1.,1.1,1.35,1.7]:
            exact=physical(m,d)
            for order,cut in [(24,240),(36,480),(48,960)]:
                z,w=roots_legendre(order)
                k=(np.arange(0.,cut,2.)[:,None]+1+z).ravel()
                freq=np.hypot(k,m)
                vals=k*k*np.sinc(k*d/np.pi)*np.sinc(k*h/np.pi)**p*np.sin(freq*t)/freq
                got=np.sum(w*vals.reshape(-1,order))/(2*np.pi**2)
                tail=(cut*h)**(1-p)/(2*np.pi**2*d*(p-1)*h)
                rows.append((m,d,order,cut,exact,got,abs(got-exact),tail))
    run.save('KG','m radius order cutoff position momentum abs_diff tail_bound',rows)
    run.check('shell_inside_outside',all(r[4]==0 for r in rows if r[1]>1.32 or (r[1]<.68 and r[0]==0)))
    run.check('Fourier_tail_consistency',all(r[-2]<r[-1]+4e-13 for r in rows))
    run.metric('KG_max_abs_diff_960',max(r[6] for r in rows if r[3]==960))
    run.metric('KG_outside_abs_960',max(abs(r[5]) for r in rows if r[3]==960 and r[1]>1.32))
    run.metric('KG_massless_peak',[r[4] for r in rows if r[0]==0 and r[1]==1][0])
    run.check('massive_inside_nonzero',max(abs(r[4]) for r in rows if r[1]==.45)>.1)

def weak_ir(run):
    """4D Gaussian pairing with normalized d^4p/pi^2, and a separate momentum atom."""
    from scipy.special import exp1
    rows=[]
    for mass in [1.,.25,.03,.01,.001,1.e-6,1.e-10]:
        z=mass**2
        # Compute the small difference, not 1 minus two nearly equal numbers.
        diff=z*quad(lambda v:np.exp(-np.exp(v))*np.exp(v)/(np.exp(v)+z),-100,5,
                    points=[np.log(z),0.],epsabs=2e-13,epsrel=2e-13)[0]
        exact=z*np.exp(z)*exp1(z)
        rows.append((mass,diff,exact,abs(diff/exact-1),diff/z))
    run.save('scalar_weak_limit','m difference_integral analytic rel_error scaled',rows)
    run.check('massless_4D_gaussian_pairing',max(r[3] for r in rows)<5e-13 and
              all(q[1]<p[1] and q[4]>p[4] for p,q in zip(rows,rows[1:])))
    rows=[]
    for x in [0.,.03,1.,5.,12.,30.,90.,150.,400.]:
        exact=1. if x==0 else -4*np.expm1(-x*x/4)/(x*x)
        integral=quad(lambda t:np.exp(-t*x*x/4),0,1,
                 points=[min(1.,40./(1+x*x)),min(1.,180./(1+x*x))],
                 epsabs=1e-14,epsrel=1e-12)[0]
        # delta has assigned weight .7 in the normalized pairing convention.
        rows.append((x,exact,integral,integral+.7,abs(integral-exact)))
    run.save('cluster_atom','x shell_only heat plus_atom error',rows)
    run.check('cluster_distinguishes_momentum_atom',max(x[-1] for x in rows)<5e-14 and
              rows[-1][2]<.00003 and rows[-1][3]>.7)


if __name__=='__main__':
    run=Run("6C-M",614001)
    for task in [infrared,measure,rotation,realspace,weak_ir]: task(run)
    run.done()
