"""Gauge invariance, finite endpoint subtraction, near-isotropy, large-time and precision checks."""
from model import *
from moments import moments,witness
from scipy.special import exp1
run=Run('check',71603)
ward=[];long=[];rez=[];null=[];tails=[];sweep=[];high=[]
# Ward/Bianchi and xi cancellation at generic non-coplanar momenta
for e in (0.,.1):
    for r0 in (1.4,.75,1.):
        o=Flow(e,r0)
        for s in np.linspace(0,3.2,65):
            p=o.point(s);r=p['r'];a=2*p['y']/(3*r)
            for radius in (1.e-3,1.,1.e3):
                k=radius*unit(run.rng.normal(size=4))
                D=exterior(k);L=closed(k);Pi=-a*np.log(Q(k,r))*maxwell(k,r)
                w=norm(np.einsum('ij,j->i',Pi,k))/(radius*max(1.e-30,norm(Pi)))
                F=fforms(k,r,p['y'])
                def rel(v,X):return norm(v)/(radius*norm(X))
                wl=max(rel(np.einsum('ij,jk->ik',L,X),X) for X in F)
                wr=max(rel(np.einsum('ij,kj->ik',X,L),X) for X in F)
                discrepancy=max(err(u,v) for xi in (0.,3.) for u,v in zip(F,fforms(k,r,p['y'],xi)))
                so=photon(k,1/r,1.)
                GF=maxwell(k,1/r)+r*np.outer(k*np.array([1,1/r,1/r,1/r]),k*np.array([1,1/r,1/r,1/r]))
                inv=norm(np.einsum('ij,jk->ik',GF,so)-I)
                ward.append([e,r0,s,r,radius,*k,w,wl,wr,discrepancy,inv])
run.save('identities','eps r0 s r radius p0 p1 p2 p3 Ward BianchiL BianchiR gauge inverse',ward)
run.check('ward_bianchi_gauge',run.metric('worst_tensor_residual',max(max(x[-5:]) for x in ward))<1e-12)
# Independent finite-part difference integral, endpoint-subtracted, componentwise
for r in (.75,1.,1.4):
    for q in (-1.3,.12,2.7):
        k=q*n+tangent(.36);sp=np.dot(k[1:],k[1:]);p=k.copy();p[1:]*=np.sqrt(r)
        v=p/Q(k,r)
        def integrand(x,j):
            D=x+(1-x)*r*r
            return x*D**(-1.5)*(p[j]/(k[0]**2+r*sp/D)/(1 if j==0 else D)-v[j])/(1-x)
        ref=np.array([quad(integrand,0,1,args=(j,),epsabs=5.e-13)[0] for j in range(4)])+v*np.log(Q(k,r))
        R=selfenergy(k[None,:],r,.04,36)
        chi=(R[3][1]-R[0][1])[0]/.06
        long.append([r,q,*ref,*chi,norm(ref-chi)])
run.save('longitudinal','r q T X Y Z opT opX opY opZ error',long)
run.check('xi_dependence',max(x[-1] for x in long)<1.e-11)
# Direct differentiation of Laguerre mode 0 on both sides of r=1
for y in (.001,.02,.075):
    for key in (1,2):
        for xi in (-1,0,1,3):
            def calc(r):
                q,V,_=lag(160,1)
                p=q[:,None]*n+tangent(float(xi==-1))
                if xi==-1:
                    A=fforms(p,r,y)[key]
                    w=np.einsum('ij,j->i',exterior(tau),I[3])
                    X=np.einsum('ijk,j,k->i',A,w,w)
                else:X=np.einsum('ij,j->i',selfenergy(p,r,y,32)[xi][key],tau)
                return -np.sum(V[0]*X).imag
            def f(q):
                Q0=1+q*q;L=np.log(Q0)
                if xi==-1:return -2*q*q*(1+2*y*(1+3*L)/3)/(np.pi*Q0**4)
                b=xi*y/2
                A=1+b*L if key==1 else Q0**b
                return 2*q*q*(-A/4+y/2*(-4*L/3+(xi-1)/2))/(np.pi*Q0**3)
            h=1.e-4
            der=(calc(1-2*h)-8*calc(1-h)+8*calc(1+h)-calc(1+2*h))/(12*h)
            ref=2*quad(f,0,np.inf,epsabs=2e-13,epsrel=2.e-13)[0]
            rez.append([y,SC[key],xi,der,ref,abs(der-ref)])
run.save('response','y scheme xi numerical integrated error',rez)
run.check('responses',run.metric('derivative_error',max(x[-1] for x in rez))<2.e-9)
# Landau null space, z=0, spin eigenvalue -1. Basis rephased by (-1)^j.
q,V,ind=lag(160,2);p=q[:,None]*n+I[2]
def nullmatrix(r):
    Y=selfenergy(p,r,.075,36)[0]
    Z=(Y[1]-Y[0])/(.075/2)
    w=-1j*np.einsum('ij,j->i',Z,n)-Z[:,2]
    return np.einsum('ij,j->i',V.conj(),w).real
ref=np.array([5/144,-1/36,1/60])
for h in [1e-3,2e-4,1.e-4]:
    c=(nullmatrix(1-2*h)-8*nullmatrix(1-h)+8*nullmatrix(1+h)-nullmatrix(1+2*h))/(12*h)
    null.append([h,*c,*np.linalg.eigvalsh(c[ind]),max(abs(c-ref))])
run.save('null','step m1 m2 m3 ev_min ev_max error',null)
run.check('landau_null',max(x[-1] for x in null)<1e-8)
for y in (.02,.075):
    for tag,a in [('F',2*y/3),('psi0',0.),('psi1',y/2),('psi3',3*y/2)]:
        # For a>0 witness U=2 exp(1+1/a). Divide out the positive e^-U factor.
        for U in (1.,10.,50.,None):
            if U is None and a==0:continue
            lu=np.log(U) if U else np.log(2)+1+1/a
            E=np.exp(2*U)*exp1(2*U) if U else 0.
            ratio=1-a*(lu-np.log(2)+np.euler_gamma+(E if tag=='F' else -E))
            bound=0. if U else a*np.exp(-lu)/2
            tails.append([y,tag,a,lu/np.log(10),int(U is None),ratio,bound])
run.save('tails','y tag a log10_U witness strict_ratio E_uncertainty',tails)
run.check('strict_late_time',all(x[-2]+x[-1]<0 for x in tails if x[4]))
# Independent near-isotropic power-law sweep. Hold y fixed or let it scale like gap^(1/3).
for side in (1,-1):
    for mode in ('fixed','running'):
        for j in range(3,18):
            gap=side*.4/2**j
            y=.075 if mode=='fixed' else .075*abs(gap)**(1/3)
            A=peak(1+gap,y,N=10,m=144)[2]
            sweep.append([side,mode,gap,y,*A,A[2]/(y*abs(gap))])
run.save('sweep','side mode gap y '+' '.join(KEYS)+' landau_ratio',sweep)
run.check('landau_sweep',min(a[-1] for a in sweep)>0)
# Exact Fourier series for the transverse field, compare two arbitrary precisions
for j in range(8):
    r=1+.4/2**j
    vals=[]
    for prec in (104,148):
        X,m=moments(r,.075,44,prec)
        i,b=witness(X,44)
        small=mp.matrix(12)
        for h in range(12):
            for k in range(12):small[h,k]=X[1+h+k]
        ev=mp.eigsy(small,eigvals_only=True)[0]
        vals.append((m,i,b,ev))
    q,V,_=lag(184,12)
    A=fforms(q[:,None]*n+tau,r,.075)[2]
    w=np.einsum('ij,j->i',exterior(tau),I[3])
    vec=np.einsum('mij,i,j->m',A,w,w)
    e=max(abs(np.einsum('ij,j->i',V,vec).real-np.array([float(x) for x in X[1:24]])))
    rel=max(abs(vals[0][i]/vals[1][i]-1) for i in (2,3))
    run.say('r',r,'Schur witness',vals[1][1],mp.nstr(vals[1][2],8),'ev12',mp.nstr(ev,8))
    high.append([r,r-1,vals[0][0],vals[1][0],vals[1][1],mp.nstr(vals[0][2],36),mp.nstr(vals[1][2],36),mp.nstr(vals[0][3],36),mp.nstr(ev,36),float(rel),e])
run.save('precision','r gap series104 series148 order rho104 rho148 eig104 eig148 relative_change angular_check',high)
run.check('precision',run.metric('max_rel_change',max(p[-2] for p in high))<1e-15 and max(p[-1] for p in high)<1e-11)
run.check('negative_witnesses',all(float(p[6])<0 for p in high[:7]))
fits=[]
for side in (1,-1):
    for name in ('fixed','running'):
        subset=[x for x in sweep if x[0]==side and x[1]==name][-6:]
        X=np.log([abs(x[2]) for x in subset]);Z=np.log([x[6] for x in subset])
        fits.append([side,name,abs(subset[0][2]),abs(subset[-1][2]),np.polyfit(X,Z,1)[0],1. if name=='fixed' else 4/3])
run.save('landau_fit','sign y_rule largest_gap smallest_gap measured expected',fits)
run.check('landau_fit',max(abs(a[-2]-a[-1]) for a in fits)<.02)
# scaled integral of the derivative of the two gamma densities. All u are finite.
gm=[]
for u in (.2,1.,5.,50.,1.e4):
    A=quad(lambda x:2*np.exp(-2*x)*(np.log(x)+np.log(x+u)+2*np.euler_gamma),0,np.inf,epsabs=2.e-12,epsrel=1.e-11)[0]
    B=quad(lambda x:2*np.exp(-2*x)/(u+x),0,np.inf,epsabs=1.e-13)[0]
    a=np.log(u/2)+np.euler_gamma;E=quad(lambda x:np.exp(-x)/(2*u+x),0,np.inf,epsabs=1.e-13)[0]
    gm.append([u,A,a+E,A-B,a-E,max(abs(A-a-E),abs(A-B-a+E))])
run.save('gamma','U directF closedF directPsi closedPsi error',gm)
run.check('gamma_integral',max(x[-1] for x in gm)<2.e-10)
# All three schemes must coincide at zero coupling.
run.check('zero_coupling',max(np.ptp(kernels(.53,r,0),axis=0).max() for r in [.75,1,1.4])<1.e-13)
run.done()
