"""Ergodic continuum shot fields with shared scale and lognormal marks.
The pair basis carries zero total spatial momentum in a wave-packet limit.
Logs are natural. No probability completion of order >4 is used in the test.
"""
from bands import *
R=Run("N4-heat",614415)
R.save('perpendicular','time_indices h2_power coefficient',coeff)
dis=[]
for z in (.6,.75,.94):
    for a,b in ((1,1),(1,2),(2,2)):
        for N in (1,3,11,60,300,1000):
            p=a*N,a,b*N,b,z
            u,v=connected(*p,0),exact_s(*p)
            h=connected(*p,0,160,48,9,170.)
            w,g=connected(*p,1),connected(*p,1,160,48,9,170.)
            dis.append([z,a,b,N,u,v,abs(u-v),abs(u-h),abs(w-g)])
R.save('independent','zeta a b N log_axis QuadBessel independent_error refinement_axis refinement_swap',dis)
R.check("axis_exact_gaussian",R.metric('max_Bessel_log_error',max(r[6] for r in dis))<1.e-10)
R.check("refined_grids",R.metric("max_refinement_log_error",max(max(r[7:]) for r in dis))<1.e-10)
# Tensor angular average on S^2: 14 point degree-5 rule (axis+cube).
unitv=np.array([sg*e for e in np.eye(3) for sg in [-1,1]]+[np.array(v)/sqrt(3) for v in product([-1,1],repeat=3)])
wg=np.r_[np.full(6,1/15),np.full(8,3/40)]
rows=[]
for diag in (0,1):
    V=np.eye(4)
    if diag:V[:2,:2]=np.array([[1,1],[-1,1]])/sqrt(2)
    n=np.r_[V[:,0],0.]
    for s,K,j in product([.002,.05,.3,1.4],[1.,3.,14.],[-.5,.3,1.3,2.1]):
        k,w=nodes(10,K,K+width)
        f=w*k*k/(2*pi*pi)*np.exp(-2*s*(k*k-K*K))
        B=band(np.array([s]),K,10)
        d0=np.array([v.item() for v,c in amplitudes(np.array([s]),B,np.array([[j]]),diag) for i in range(c)])
        val=np.zeros((5,5))
        for a,kg in zip(unitv,wg):
            z=np.r_[1j*sqrt(s)*(V[:,1:]@a),0.]
            v=k[:,None]*z[None,:]-j*n[None,:]/2
            v[:,-1]+=sqrt(s)*mass
            val+=kg*np.sum(abs(v[:,:,None]*v[:,None,:]-np.outer(n,n)/2)**2*f[:,None,None],axis=0)
        rows.append([diag,s,K,j,sum(d0),val.sum(),max(abs(np.sort(d0)-np.sort(val.ravel())))/max(val.max(),1.e-30)])
R.save("sphere","normal s K x formula direct max_scaled",rows)
R.check('sphere_25',R.metric("sphere_scaled",max(r[-1] for r in rows))<2e-13)


# Independent covariance representations. lambda=4+x: x^{-z} sin(pi z)/pi.
kl=[]
for z,k,t in product([.6,.75,.94],[0.,.4,3.,9.,40.],[.1,2.,5.]):
    a=sqrt(k*k+mass**2)
    v=float(cov(k,t,z,0.))
    # x from 0 to xmax; algebraic weight at 0, finite tail cut in sqrt(x+a^2).
    def fun(x):
        E=sqrt(x+a*a)
        return exp((k-E)*t)/(2*E)
    K0=sin(pi*z)/pi
    def sub2(mx):
        return quad(fun,0,mx,weight='alg',wvar=(-z,0),epsabs=5e-16,epsrel=2e-12,limit=300)[0]*K0
    w=sub2((a+80/t)**2-a*a)
    w2=sub2((a+105/t)**2-a*a)
    kl.append([z,k,t,v,w,w2,abs(v/w-1),abs(w/w2-1)])
R.save('kl','zeta k t rescaled_K spectral refined rel_error rel_cut',kl)
R.check('KL_cov',R.metric("KL_relative",max(m[-2] for m in kl))<1.e-9)
rows=[]
for z,k in product([.6,.75,.94],[0.,1.,3.,12.,1200.]):
    true=(k*k+mass**2)**(-z)
    def integrand(u):return u**(z+1)*exp(-u)
    y=quad(integrand,0,np.inf,epsabs=5.e-14,epsrel=3.e-13)[0]
    got=weight(z)*(k*k+mass**2)**2*y/(2*(k*k+mass**2))**(z+2)
    rows.append([z,k,true,got,abs(got/true-1)])
R.save("two","zeta p exact scales relative",rows)
R.check("heat_mixture",max(row[-1] for row in rows)<1.e-12)
# Mark laws share S_2 and S_4. Record exact logarithms for higher cumulants.
marks=[]
for kap,sigma,j in product([.02,1.e-12],[0.,.5,1.],[1,2,3,4,8,32,256]):
    logq=log(kap)-4*sigma**2
    ln_r=(j-1)*logq+2*sigma**2*j*(j-1)
    alt=(j-1)*log(kap)+2*(j-1)*(j-2)*sigma**2
    marks.append([kap,sigma,j,logq,ln_r,alt,ln_r/(2*j)])
R.save('marks','kappa sigma j log_q log_amplitude check log_moment_root',marks)
R.check('same_low_moments',all(abs(t[4]-t[5])<1.e-9 and (t[2]>2 or abs(t[4]-(t[2]-1)*log(t[0]))<1.e-12) for t in marks))
ang=[]
for p in (.4,1.,2.,10.):
    x=np.arange(128)*2*pi/128
    arr=(mass**4+p**4*(np.cos(x)**4+np.sin(x)**4))**2
    y=np.fft.rfft(arr)/128
    ang.append([p,y[4].real,y[8].real,p**8/64,abs(y[8]-p**8/64)/arr.max(),max(abs(y[9:]))/arr.max()])
R.save('modes','p mode4 mode8 target scaled_error rest',ang)
R.check('mode8',all(min(r[1:3])>0 and max(r[-2:])<1.e-13 for r in ang))

def records(z,Z,diag,layout,N):
    t,u=[(1,2),(1,1),(2,1)][layout]
    W=[wick(K,v,z,Z) for K,v in [(N,t),(2*N,u)]]
    C=[connected(K,v,H,y,z,diag) for K,v,H,y in [(N,t,N,t),(2*N,u,2*N,u),(N,t,2*N,u)]]
    return [z,Z,diag,layout,N,t,u]+W+C
data=[];tests=[];first=[];witness=[];sc=[]
freq=list(range(1,81))+[90,100,120,150,180,200,240,280,300,360,420,500,600,700,800,900,1000]
for z in [.6,.75,.94]:
  for Z in [0,1]:
   for diag in [0,1]:
    for layout in ([0,1,2] if z==.75 else [0]):
        rr=[records(z,Z,diag,layout,N) for N in freq]
        data.extend(rr)
        for kappa in [.02,1.e-6,1.e-12]:
            neg=[]
            for row in rr:
                N=row[4]
                a,b,c,d,e=row[-5:]
                l1=np.logaddexp(a,log(kappa)+c)
                l2=np.logaddexp(b,log(kappa)+d)
                l3=log(kappa)+e
                ell=l3-(l1+l2)/2
                # log ratios used when the equivalent eigenvalue is extreme.
                omega=-np.expm1(ell)
                tests.append(row[:5]+[kappa,l1,l2,l3,ell,omega,int(ell>0)])
                if ell>0: neg.append([N,ell,omega])
                if z==.75 and N in (1,2,5,8,10,20,25,30,32,40,45,50,60,64,80,100,300):
                    witness.append([z,Z,diag,layout,N,kappa,ell,omega])
            first.append([z,Z,diag,layout,kappa,len(neg)]+(neg[0] if neg else [0,0.,0.]))
        t,u=rr[0][5:7]
        large=np.array([r for r in rr if r[4]>=200])
        xx=large[:,4]; A=np.array([xx,np.log(xx),xx**0,1/xx,1/xx**2,1/xx**3]).T
        # Remove the large predicted linear term first to avoid cancellation.
        pred=np.array([-4*t,-8*u,-sqrt(10)*(t+u)])
        scale=np.linalg.norm(A,axis=0)
        slope=(np.linalg.lstsq(A/scale,large[:,-3:]-xx[:,None]*pred,rcond=None)[0]/scale[:,None])
        ratio=np.array([-.5,-.5,1.])
        sc.append([z,Z,diag,layout,*(slope[0]+pred),*slope[1],9-z,pred@ratio,(slope[0]+pred)@ratio,max(abs(slope[1]+z-9)),max(abs(slope[0]))])
R.save("integrals","zeta pole normal layout N t u wick1 wick2 conn1 conn2 conn12",data)
R.save("gram","zeta pole normal layout N kappa log_q11 log_q22 log_q12 log_corr normalized_min negative",tests)
R.save("first","zeta pole normal layout kappa negatives first_N log_corr normalized_min",first)
R.save("witness","zeta pole normal layout N kappa log_corr normalized_min",witness)
R.save("scaling","zeta pole normal layout rate1 rate2 rate12 power1 power2 power12 predicted_power delta prediction_fit power_error rate_error",sc)
R.check('all_matched',all(0<r[6]<=100 for r in first if r[3]==0))
R.check('large_opposite',all(t[-1]==0 for t in tests if t[3]!=0 and t[4]>=200))
R.check('linear_rate',R.metric("max_slope_error",max(r[-1] for r in sc))<1.e-5)
R.check('common_power',R.metric("max_power_error",max(r[-2] for r in sc))<.01)
# A deliberately coarse analytic inequality certifies finite N even for tiny kappa.
cert=[]
for N in (150,200,240,300,350,400,500,600):
    for kap in [Fraction(1,50),Fraction(1,10**6),Fraction(1,10**12)]:
        lb=Fraction(8,3)**(N//2)*kap/(10**16*N**10)
        cert.append([N,str(kap),int(lb>1),log(lb.numerator)-log(lb.denominator)])
R.save('certified','N kappa rigorous_negative log_bound',cert)
R.check("integer_certificate",all(r[2] for r in cert if r[0]>=300))



# Fixed relative momenta with variable distance. Keep each threshold exponential separate.
def wick_T(K,T,z,Z,num=72):
    mu=1 if Z else mass
    o0=np.hypot(K,mu)
    v,w=nodes(num,0.,min(125.,2*T*(np.hypot(K+width,mu)-o0)))
    o=o0+v/(2*T)
    k=np.sqrt(o*o-mu*mu)
    E=np.hypot(k,mass)
    c=(T/(2*E))**(z-.5)*kve(z-.5,T*E)/(sqrt(pi)*gamma(z))
    if Z:c=c*np.exp(-T*(E-o))+Z/(2*o)
    return -2*T*o0+log(np.sum(w*k*o*np.exp(-v)*c*c)/(2*T*pi*pi))
@lru_cache(None)
def ct(i,j,T,diag,n=116,bins=68):
    return connected(i,T*.5,j,T*.5,.75,diag,n,-bins,6,135.)
def diag_T(K,T,kap,Z,D):
    return np.logaddexp(wick_T(K,T,.75,Z),log(kap)+ct(K,K,T,D))
auds=[]
for i,j in [(1,1),(1,2),(2,2)]:
    for T in (2,3,7,23,50,120,500,1500,3200):
        for D in (0,1):
            a=ct(i,j,T,D);b=ct(i,j,T,D,154,100)
            c=connected(i,T*.5,j,T*.5,.75,D,160,240,9,180.)
            for Z in (0,1):
                d=wick_T(i,T,.75,Z);e=wick_T(i,T,.75,Z,110)
                auds.append([i,j,T,D,Z,a,abs(a-b),abs(a-c),d,abs(d-e)])
R.save('late_check','i j T normal pole log_c ref_c direct_k log_w ref_w',auds)
R.check('late_quadrature',R.metric('late_error',max(max(r[6:8]+[r[-1]]) for r in auds))<5.e-8)
late=[];edge=[];at=[]
for D in (0,1):
    for i,j in [(1,1),(1,2),(2,2)]:
        w0=sqrt(2*(i*i+j*j+mass**2))
        tset=np.array([100,125,150,200,250,300,400,450,500,650,750,900,1200,1500,2000,2600,3200],float)
        y=np.array([ct(i,j,t,D) for t in tset])
        X=np.array([tset,np.log(tset),tset*0+1,1/tset,tset**-2,tset**-3,tset**-4]).T
        nm=np.linalg.norm(X,axis=0)
        fit=np.linalg.lstsq(X/nm,y+w0*tset,rcond=None)[0]/nm
        edge.append([D,i,j,w0,fit[0]-w0,fit[1],abs(fit[0]),abs(fit[1]-.75)])
    for Z in (0,1):
        d2=min(sqrt(24),2*sqrt(4+(1 if Z else 4)))
        for kap in (.02,1.e-6,1.e-12):
            v1=diag_T(1,2,kap,Z,D)
            sel=[]
            for L in list(range(1,91))+[100,115,130,150,175,200,240,300,380,500,640]:
                v2=diag_T(2,2*L,kap,Z,D)
                off=log(kap)+ct(1,2,1+L,D)
                ell=off-(v1+v2)/2
                if ell>0:sel.append((L,ell))
                late.append([D,Z,kap,L,v1,v2,off,ell,-np.expm1(ell),ell/L,d2-sqrt(18)])
            at.append([D,Z,kap,*sel[0],ell/L,d2-sqrt(18)])
R.save("edge","normal i j E predicted_slope_fit log_power abs_E_error power_error",edge)
R.save("delayed","normal pole kappa L log_q11 log_q22 log_q12 log_corr normalized_min per_L limit",late)
R.save("delayed_first","normal pole kappa L log_corr per_L limit",at)
R.check('edge',R.metric("edge_rate_error",max(r[-2] for r in edge))<1.e-7 and R.metric('edge_power_error',max(r[-1] for r in edge))<1.e-4)
R.check('all_delayed',all(r[3]<=200 and r[-2]>0 for r in at))
hankel=[]
for D,Z,kap in product([0,1],[0,1],[.02,1.e-12]):
    for u in (1,2,4,8,16,32,64,128,256,512,1024):
        logs=[diag_T(1,i*u,kap,Z,D) for i in (2,3,4)]
        ell=logs[1]-(logs[0]+logs[2])*.5
        hankel.append([D,Z,kap,u,*logs,ell,-np.expm1(ell),(.75 if not Z else -1.)*log(3/sqrt(8))])
R.save("hankel","normal pole kappa L log_q11 log_q12 log_q22 log_corr normalized_min limit_log_corr",hankel)
R.check("fixed_band_threshold",all((r[-2]>0 if r[1] else r[-2]<0) and abs(r[-3]-r[-1])<.005 for r in hankel if r[3]>=512))
R.done()

