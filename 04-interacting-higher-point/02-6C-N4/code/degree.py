"""Degree versus reflection distance. Positive KL band [4,5], radial f and G_1 external lines.
A scaled prolate-coordinate Q33, a positive phase-space Q13, and a weighted Jacobi recurrence.
The 1/3 ratio only optimizes P(-Delta) Df with fixed smearing, not the entire polynomial algebra.
"""
from radial import *
from math import sqrt,exp,log,ceil
from scipy.special import kve,ive,roots_jacobi,logsumexp,gammaln,factorial2
R=Run('N4-degree',614431)
F=Field(nm=12,nr=8192)
f1=F.g[0]
phi0=np.arccosh(9.); zz=exp(-phi0)
def d(mu):return np.sqrt(pi*mu/2)/(4*pi**2)
H=f1*d(1.)
def ff(m):
    r,w=mesh([0,.47,.635,b0],54)
    return form(r,w,bump(r,b0)[0],m)
def baseline(l):
    m=np.sqrt(l)
    return w0*(l-1)**2*ff(m)**2*d(m)
def cyl(n,y,second=False):
    v=np.empty_like(y)
    a=y<1.e6
    v[a]=(kve if second else ive)(n,y[a])
    t=1/(8*y[~a])*(1 if second else -1)
    out=term=np.ones_like(t)
    for j in (1,2,3,4):
        term=term*t*(4*n*n-(2*j-1)**2)/j
        out=out+term
    v[~a]=out*(pi if second else 1)/np.sqrt(2*pi*y[~a])
    return v
def hp(r):
    # h'(r) exp(r), pole external, band independent.
    val=np.empty_like(r); a=r<b0
    if np.any(a):val[a]=F.P(r[a])[1]
    b=r[~a]
    val[~a]=-f1*cyl(2,b,True)/(4*pi**2*b)
    return val
def tjcoef(n):
    # angular derivatives of I_1(u)/u. Integrate the tail in 1/sqrt(r).
    y,z=mesh([0,.06,.17,.32,.64,1.],n)
    r,w=mesh([0,.24,.5,.61,b0,1.,2.4,4.],n)
    r=np.r_[r,4/(y*y)];w=np.r_[w,z*8/y**3]
    v=hp(r)
    a=2*r; b=3*r
    return np.array([8*pi*pi*H**j*sum(w*r**3*v**j*I) for j,I in
                  [(2,cyl(3,a)/a+cyl(2,a)/a**2),(3,cyl(4,b)/b+3*cyl(3,b)/b**2)]])
def diagonal(L,n):
    # L is R (full reflected distance). Return T_jj exp(j R) R^(3j/2).
    inner=lambda top: [0,.125,.25,.43,.54,.62,.68,b0,1.,1.4,2.,4.,8.]+[2**i for i in range(4,16) if 2**i<top]
    stops=sorted(set(v for v in inner(L/2)+[L/2] if v<=L/2))
    a,w=mesh(np.sqrt(stops),n)
    b,z=mesh(np.sqrt([0,.12,.36,.75,1.,1.25,1.4,2.,4.,7.,12.,20.,31.,45.,60.,84.]),n)
    u=a[:,None]**2; h=b*b
    r=u+h/2; s=(L-u)+h/2
    t=u+(u/L-.5)*h; v2=(2+h/L)*h*u*(1-u/L)
    vol=8*pi*(2*a*w)[:,None]*(2*b*z)*np.sqrt(v2)*r*s/L
    left=hp(r)/r
    right=hp(s)/s*L**1.5
    Y=np.exp(-h)*left*right
    return np.array([np.sum(vol*Y**j*((t*(t-L))**j+3*v2**j/(2*j+1))) for j in [2,3]])
def cq(B,t):
    return np.array([6*B**3,9*k0*B*t[0],k0*k0/bnoise*t[1]])
def constants(n):
    t,w=mesh([0,pi/2,pi],n)
    p=np.cos(t)
    v=(9+p)/2
    x=1+zz**2-2*zz*p
    K=(1-zz**2)/x
    J=-2*zz/x+(1-zz**2)*(2*p-2*zz)/x**2
    ht=sum(w*K*np.sqrt(v))/pi
    dh=sum(w*J*np.sqrt(v))/pi
    D=(1-zz**2)*exp(sum(w*K*np.log(pi/4*baseline(v)))/pi)
    return np.array([ht,dh,D])
hr,hd,D2=constants(64)
uP=.5/phi0; uO=(3-hr)*uP
B0=f1**2*d(1.); t0=tjcoef(70);q0=sum(cq(B0,t0))
w4=baseline(np.array([4.]))[0]
c13=3*k0*H**3*ff(np.array([3.]))[0]
def const(kind,u):
    c=c13**2/q0/(1-zz*zz)
    a=1-6*u/sqrt(20.)
    if kind==0:return c*a**(-6)/sqrt(pi)/w4
    return c*(a+3*zz*hd/sqrt(20.))**(-6)/2/D2
R.save('constants','b z H Hprime D2 w4 f1 c13 B t2 t3 c33 uP uO CP CO',
       [[phi0,zz,hr,hd,D2,w4,f1,c13,B0,*t0,q0,uP,uO,const(0,uP),const(1,uO)]])
R.check('positive_costs',min(q0,-t0[1],t0[0],D2)>0 and .14<uO<uP<.19)
R.check('outer_factor',max(abs(constants(42)/constants(64)-1))<5.e-13)
R.check('six_moment_limit',max(abs(tjcoef(52)/t0-1))<2.e-10)
R.say('thresholds',uP,uO,'costs',const(0,uP),const(1,uO),'six-point leading coefficient',q0)
def band(L,nd,ng):
    # x=2lambda-9=cos(theta). Dense angular nodes for the oscillatory norm.
    cuts=np.linspace(0.,pi,1+max(12,int(ceil((nd+1)/8))))
    t,w=mesh(cuts,ng)
    x=np.cos(t); l=4.5+.5*x; m=np.sqrt(l)
    g=m*kve(1,m*L)*sqrt(L)/(4*pi*pi)
    z=w*.5*np.sin(t)*g*ff(m)**2
    B=B0*kve(1,L)*sqrt(2*L/pi)+sum(z*w0*np.exp(-(m-1)*L))
    weights=np.sqrt(z*w0)*(l-1)*np.exp(-.5*(m-2)*L)
    return x,weights,B
def cross(L,ng):
    # invariant 3-particle phase space. Keep exp(3R), no oscillatory subtraction.
    y,w=mesh([0.,.32,.75,2.,5.,9.,15.,22.,32.,45.,60.,86.,120.,158.,210.,280.],ng)
    m=3+y/L
    s=m*m
    t,z=roots_jacobi(ng+9,.5,.5)
    q=(m+1)*y/L
    u=4+q[:,None]*(1+t)/2
    v=m[:,None]
    d23=z*q[:,None]**2/4*np.sqrt(((v+1)**2-u)/u)/v**2/(8*pi)**2/(2*pi)**2
    E=(v*v+1-u)/(2*v)
    A=(v-E)**2/4-(E*E-1)*(1-4/u)/12
    M=np.sum(d23*v*E*A,axis=1)
    A0=np.sum(d23*E*(2*A-(u-2)/2)/v**3,axis=1)
    I=[factorial2(2*j+1,exact=True)*(m/L)**(j+1)*kve(j+1,m*L)/(4*pi*pi) for j in range(3)]
    mass=ff(m)*k0*f1**3*(M*I[0]+A0*(2*s*I[1]+1.6*I[2]))
    return 2*s-9, np.log(2*m/L*w*mass)-y
def predict(k,L):
    u,p=[(uP,2.5),(uO,3.)][k]
    return u*L+(p*log(L)-log(const(k,u)))/(2*phi0)
def compute(L,nt,ng):
    nd=max(7,int(ceil(predict(0,L)))+3)
    x,w,B=band(L,nd,ng)
    J=diagonal(L,nt)
    q=cq(B,J)
    cost=sum(q)
    lqq=log(cost)-3*L-4.5*log(L)
    X,c=cross(L,ng)
    d=np.arccosh(X); e=np.exp(-d)
    # Weighted Stieltjes procedure times square roots of the discrete measure.
    Q=np.empty((nd+1,len(x)))
    v=w/np.linalg.norm(w);m1=0.; beta=0.
    logop=np.full(len(X),-log(np.linalg.norm(w)))
    recip=np.zeros_like(X)
    # unnormalized Legendre and externally scaled Legendre
    Pm,Pl=0.,np.ones_like(x)
    Um,Ul=0.,np.ones_like(X)
    total=-np.inf; obs=[]
    for j in range(nd+1):
        Q[j]=v
        v1=x*v-beta*m1; alpha=np.sum(v*v1)
        v1-=alpha*v
        nb=np.linalg.norm(v1)
        crossopt=logsumexp(c+logop)
        costopt=2*crossopt-L+1.5*log(L)+4.5*log(L)-log(cost)
        total=np.logaddexp(total,costopt)
        q11=np.dot(w*Pl,w*Pl)
        raw=logsumexp(c+np.log(Ul)+j*(d-phi0))
        lp=2*raw+2*j*phi0-L+6*log(L)-log(cost)-log(q11)
        lj=gammaln(2*j+1)-2*gammaln(j+1)
        obs.append([L,j,lp,total,log(q11)-2*L-1.5*log(L)-2*lj,raw-3*L+j*phi0-lj,
                    lqq,alpha,nb,costopt,
                    q11*(2*j+1)/sqrt(4/(pi*L))/w4,
                    exp(raw+4.5*log(L)-log(c13)) *sqrt(max(1.,pi*j)*(1-zz**2))])
        # iteration; each outside polynomial has a fixed sign
        v,m1=v1/nb,v
        ratio=(X-alpha-beta*recip)/nb
        assert np.min(ratio)>0
        logop=logop+np.log(ratio);recip=1/ratio
        beta=nb
        Pl,Pm=((2*j+1)*x*Pl-j*Pm)/(j+1),Pl
        Ul,Um=((2*j+1)*.5*(1+e*e)*Ul-j*e*e*Um)/(j+1),Ul
    from scipy.linalg.blas import dsyrk
    residual=np.max(np.abs(dsyrk(1.,Q)-np.eye(nd+1)))
    assert np.isfinite(residual)
    return np.array(obs),np.array([L,B,*J,*q,cost,cost/q0,residual])


def first(k,L,A):
    p=[2.5,3.][k];u=[uP,uO][k];a=A[:,k+2]
    i=np.flatnonzero(a>0)[0]
    assert i>0
    i0=i-1-a[i-1]/(a[i]-a[i-1])
    m=predict(k,L)
    slope=-2*phi0*(m-i)
    px=a[i]-slope
    adj=px-log(abs(const(k,i/L))/const(k,u)) if i/L<.7 else px
    return [k,L,i,a[i-1],a[i],i0,m,i0-m,px,adj,i0/L,i0-u*L]
rows=[];D=[];th=[];compare=[]
for L in [4,10,20,40,64,100,160,256,400,640,1000,1600,2560,3200,4000,4608]:
    A,a=compute(L,25,52)
    B,b=compute(L,18,43)
    rows.extend(A)
    D.append(a)
    p,o=[first(k,L,A) for k in range(2)]
    th.extend([p,o])
    compare.append([L,np.max(abs(A[:,2]-B[:,2])),np.max(abs(A[:,3]-B[:,3])),*abs(a[1:-1]/b[1:-1]-1)])
    R.say(L,'P O',p[2],o[2],'diff',p[7],o[7],'adj',p[9],o[9],'orth',a[-1],
          'refine',max(compare[-1][1:]),'Q33 ratio',a[-2])
R.save('all','distance N logR_P logR_O logQ11_P logabsQ13_P logQ33 shift subdiagonal increment_log Q11trend Q13trend',rows)
R.save('six','distance B T22 T33 Wick fourth sixth total ratio_to_limit orth',D)
R.save('critical','kind distance first prev_log next_log interpolated asymptotic difference logerr corrected slope intercept',th)
R.save('refine','distance logR_P logR_O B T22 T33 Wick fourth sixth total ratio_to_limit',compare)

R.check('split_mesh',R.metric('refinement',max(max(z[1:]) for z in compare))<2.e-10)
R.check('orthonormal_stieltjes',R.metric('orth',max(x[-1] for x in D))<2.e-10)
R.check('positive_six',all(x[-3]>0 and x[4]>0 and x[5]>0 and x[6]<0 for x in D))
R.check('optimization_dominates',all(x[3]+1.e-9>=x[2] for x in rows))
R.check('normalized_boundary',min(min(y[4],-y[3]) for y in th)>.08)
R.check('threshold_limit',max(abs(r[7]) for r in th if r[1]>=256)<.05)
R.check('constant_prefactor',max(abs(r[7]) for r in th if r[1]==4608)<.004)
R.check('kinematic_limit',abs(D[-1][-2]-1)<.0003)
fit=[];modes=[];pairs=[]
for k in [0,1]:
    d=np.array([s for s in th if s[0]==k and s[1]>=256])
    a=d[:,1];b=np.stack([a,np.log(a),np.ones_like(a),np.log(a)/a,1/a],1)
    y=np.linalg.lstsq(b,d[:,5],rcond=None)[0]
    u=(uP,uO)[k]
    f=(2.5,3.)[k]/(2*phi0)
    g=-log(const(k,u))/(2*phi0)
    fit.append([k,u,f,g,*y,max(abs(b.dot(y)-d[:,5]))])
    for r in [t for t in th if t[0]==k]:
        a=np.array([u for u in rows if u[0]==r[1]])
        m=int(r[2])
        for j in [m-1,m]:
            c=a[j,k+2]
            corr=exp(c/2)
            pairs.append([k,r[1],j,c,corr,1-corr,1+corr,1-corr**2])
            if k: # normalized basis of weighted orthogonal polynomials
                for z in range(j+1):
                    lw=.5*(a[z,9]-c)
                    modes.append([r[1],j,z,lw,exp(lw)])
R.save('fit','kind u c c0 fit_u fit_c fit_c0 logoverR inverseR resid',fit)
R.save('modes','distance N j logcoef coef',modes)
R.save('gram','kind distance N logR abs_corr min_ev max_ev det',pairs)
R.check('slope',max(abs(r[1]-r[4]) for r in fit)<3e-7)
R.check('log_correction',max(abs(r[2]-r[5]) for r in fit)<5e-4)
R.check('coefficients_normalized',max(abs(sum(z[-1]**2 for z in modes if z[0]==s[1] and z[1]==s[2])-1)
                                   for s in pairs if s[0]==1)<2.e-13)
R.done()

