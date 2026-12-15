"""Law VI. Shrinking plane probes, the positive highest harmonic, and the
two-shell Gram test. Normalizations use real Gaussians of height one.
"""
from bands import *
from scipy.special import beta as beta_function
kappa=1/50
z=.5
R=Run('N4-critical',614425)
c4=1-4/4+6*3/16-4*15/64+105/256
c22=(3/16)**2
def moments(e,a,ref=0):
    # y=log(s/e^2). The fourth cumulant is divided by e^(3-2a).
    def val(y,fourth):
        v=exp(y);s=v*e*e
        if s>800:return 0.
        A=e*e+2*s;B=1+2*s
        if not fourth:
            return pi**2*e**4*s*(exp(-s)+exp(-4*s)/sqrt(pi*s))/((e*e+s)*(1+s))
        S2=2*(A**(-2)+B**(-2))
        S4=2*(A**(-4)+B**(-4))
        H=c4*S4+c22*(S2**2-S4)+6*S2+256
        return (kappa*weight(z)*v**(z-a)*exp(-8*s)*pi**2/4*(e*e/(A*B))**3*s**4*H)
    if ref==1:
        x,w=nodes(280,-55.,-2*log(e)+8.)
        kc=w@np.array([val(y,True) for y in x])
        x,w=nodes(600,-55.,-2*log(e)+8.)
        vv=w@np.array([val(y,False) for y in x])
    else:
        def integral(b):
            lo=-50 if b else -93
            return quad(val,lo,-2*log(e)+8.,args=(b,),points=[0.,-2*log(e)],epsabs=1.e-52,epsrel=3e-12,limit=200)[0]
        kc=integral(True)
        vv=integral(False)
    return vv,kc
def limit(a):
    # Exact Gaussian profile limit, beta integral, after scaling.
    return (kappa*weight(z)*pi**2/4*2*(c4+c22)
            *beta_function(z-a+4,3-z+a)/2**(z-a+4))
rows=[]; errs=[]
alphas=[0.,1.,1.5,2.]
for a in alphas:
    for j in range(2,21):
        e=2.**(-j)
        v,k=moments(e,a)
        w,p=moments(e,a,1)
        c=k*e**(3-2*a)
        r=3*v**2+c
        rows.append([a,j,e,v,c,r,k,limit(a),abs(k/limit(a)-1),abs(v/w-1),abs(k/p-1)])
    errs.append([a,log(rows[-2][3]/v,2),log(rows[-2][4]/c,2),log(rows[-2][5]/r,2),3-2*a])
R.save("shrink","alpha j epsilon variance cumulant4 fourth scaled limit relative refine2 refine4",rows)
R.save("slopes","alpha variance cumulant4 fourth asymptotic_power",errs)
R.check("Gaussian_beta_limit",R.metric("limit_error",max(r[-3] for r in rows if r[1]==20))<5e-8)
R.check("variance",max(abs(v[1]-3) for v in errs)<5.e-5)
R.check("fourth_rate",max(abs(v[3]-v[-1]) for v in errs)<5.e-5)
R.check("second_grid",R.metric("refinement",max(max(r[-2:]) for r in rows))<1.e-5)
# Real-space top harmonic at a square and at a transverse rectangle.
# For a check independent of the highest harmonic formula, integrate the
# four in-plane heat channels using real Gaussian moments and extract Fourier mode 8.
def log8(X,a):
    Y=X-X.mean(axis=0)
    B=np.sum(Y*Y)/4
    prod=np.prod(Y[:,0]+1j*Y[:,1])**2
    D=kappa*weight(z)*pi**2/(4*pi)**8/4**4/64
    u=z-a-10
    x=2*sqrt(8*B)
    return log(D)+log(abs(prod))+log(2.)+u/2*log(B/8)+log(kve(u,x))-x,prod/abs(prod)
def by_fourier(X,a,n=124):
    Y=X-X.mean(axis=0)
    B=np.sum(Y*Y)/4
    th=np.arange(32)*2*pi/32
    r,q=np.cos(th),np.sin(th)
    p=Y[:,0]+1j*Y[:,1]
    d=p[None,:]*(r+1j*q)[:,None]
    C=np.stack([d.real,d.imag],axis=1)
    # Highest harmonic comes only from indices in the rotating plane.
    # Calculate the full plane contribution (including all lower modes).
    v,w=nodes(n,-12.,8.)
    s=np.exp(v)*B
    L,g=roots_hermite(5)
    g=g/sqrt(pi)
    A=C[:,:,:,None,None]-np.sqrt(s)[None,None,None,:,None]*L
    d=A/(2*np.sqrt(s)[None,None,None,:,None])
    P=np.sum(np.einsum('...i,i->...',np.prod(d*d-.5,axis=2),g),axis=1)
    U=np.einsum('...i,i->...',np.prod(d,axis=2),g)
    V=P+2*U[:,0]*U[:,1]
    fac=pi*pi/(4*pi)**8*kappa*weight(z)
    H=np.einsum('ij,j->i',V,w*s**(z-a-6)*np.exp(-8*s-B/s))
    return (np.fft.fft(H)/len(th))[8]*fac
def X(r,mode):
    if mode==0:return r*np.array([[i,j,0.,0.] for i,j in product([-1,1],repeat=2)])
    return np.array([[r*i/2,0.,j/2,0.] for i,j in product([-1,1],repeat=2)])
ang=[];cv=[]
for a,mode in product(alphas,[0,1]):
    for j in range(1,16):
        d=2.**-j
        A,P=log8(X(d,mode),a)
        assert P.real>.99999
        ang.append([a,mode,j,d,A,exp(A),log8(X(d*2,mode),a)[0]/log(2)-A/log(2),(-12+2*z-2*a) if mode==0 else 8.])
    for d in (.5,.75,1.,1.25):
        A,P=log8(X(d,mode),a)
        v=by_fourier(X(d,mode),a,242)
        w=by_fourier(X(d,mode),a,336)
        cv.append([a,mode,d,P.real*exp(A),v.real,w.real,abs(w/P/exp(A)-1),abs(v/w-1)])
R.save('top','alpha geometry j radius log_mode8 mode8 slope predicted',ang)
R.save('independent','alpha geometry radius bessel real_quad refined scaled_error refine',cv)
R.check("pair_and_square_slope",max(abs(r[-1]-r[-2]) for r in ang if r[2]==15)<2e-6)
R.check("independent_harmonic",R.metric("angular_relative",max(max(r[-2:]) for r in cv))<2e-7)
# z_eff is the exponent of the fourth cumulant. The covariance stays at z.
rows=[]; audits=[]; first=[]
for a,diag in product(alphas,[0,1]):
    h=z-a
    g=log(kappa*weight(z)/weight(h))
    for N in (1,10,60,150,250,500):
        for i,j in ((1,1),(2,2),(1,2)):
            arg=i*N,i,j*N,j,h
            b=connected(*arg,diag)
            c=connected(*arg,diag,160,48,9,170.)
            audits.append([a,diag,N,i,j,b,abs(b-c),abs(b-exact_s(*arg)) if not diag else 0.])
    for Z in [0,1]:
        found=[]
        for N in list(range(1,61))+[80,100,150,200,300,500]:
            w=[wick(i*N,i,z,Z) for i in (1,2)]
            f1,f2,f12=[g+connected(i*N,i,j*N,j,h,diag) for i,j in [(1,1),(2,2),(1,2)]]
            a1=np.logaddexp(w[0],f1)
            a2=np.logaddexp(w[1],f2)
            ell=f12-(a1+a2)/2
            rows.append([a,diag,Z,N,*w,f1,f2,f12,a1,a2,ell,-np.expm1(ell)])
            if ell>0:found.append([N,ell,-np.expm1(ell)])
        first.append([a,diag,Z,*found[0],ell/N,10-3*sqrt(10)])
R.save("gram","alpha diag pole N W1 W2 conn1 conn2 conn12 log_q11 log_q22 log_corr normalized_min",rows)
R.save("quadrature","alpha diag N i j log_base refine_axis_or_diag bessel_axis",audits)
R.save("first","alpha diag pole first_N log_corr normalized_min per_500 predicted",first)
R.check("shell_refinement",R.metric('shell_log_error',max(max(r[-2:]) for r in audits))<1.e-10)
R.check("all_negative",max(r[3] for r in first)<=60)
R.check("asymptotic",max(abs(r[-1]-r[-2]) for r in first)<.02)
R.done()
