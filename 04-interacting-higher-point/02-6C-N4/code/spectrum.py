"""Exact one-leg projection cost for a free-pole four-derivative vertex on a continuous KL field.
Independent three-body phase-space integration, no angular Monte Carlo. All masses squared unless mu.
"""
from radial import *
from scipy.special import roots_jacobi,kve,ive
from math import factorial
from scipy.special import factorial2
R=Run('N4-spectrum',614407)
F=Field(nm=36)
m0=F.g[0]
def band(mu):
    return .4*(mu<=np.sqrt(5.))
def algebraic(mu,z=0):
    x=abs(mu*mu-9)
    return .4/(mu*mu-3)**2*(x/(x+1))**z
def fast(mu):
    return .4*np.exp(4.-mu*mu)
def density(mu,name):
    if name=='fast':return fast(mu)
    if name=='band':return band(mu)
    return algebraic(mu,float(name[1:]))
def ff_scaled(mu,b=b0,nu=0):
    r,t=mesh([0,.46*b,.78*b,.93*b,b],58)
    s=mu[:,None]
    return 4*pi**2/mu*np.einsum('i,ji->j',r**2*t*bump(r,b,nu)[0],
           ive(1,s*r)*np.exp(s*(r-b)))
def kernels(mu,d):
    # I_j(d)=int dPi_mu(k) |k|^(2j) exp(-E d), here multiplied by exp(mu d).
    return np.stack([factorial2(2*j+1,exact=True)*(mu/d)**(j+1)*kve(j+1,mu*d)/(4*pi*pi)
            for j in range(5)])
def phases(mu,n):
    # invariant measure ds_{23}/(2 pi)^2 times the two integrated 2-body measures
    # Jacobi exponent (+1/2,+1/2) takes out both square-root endpoints.
    t,w=roots_jacobi(n,.5,.5)
    m=mu[:,None];s=m*m
    q=(m-1)**2-4
    u=4+q*(1+t)/2
    W=w*q*q/4*np.sqrt(((m+1)**2-u)/u)/s/(8*pi)**2/(2*pi)**2
    E1=(s+1-u)/(2*m)
    EE=(m-E1)**2/4-(E1*E1-1)*(1-4/u)/12
    M=m*E1*EE
    A=E1*(2*EE-(u-2)/2)/m**3
    return np.stack([np.sum(v*W,axis=1) for v in [M,A,np.ones_like(M)]])
def B1(mu,d,P):
    M,A=P[:2];J=kernels(mu,d)
    return M*J[0]+A*(2*mu**2*J[1]+8/5*J[2])
def B2(mu,d,P):
    M,A=P[:2];J=kernels(mu,d);c=2*A*mu**2
    return M**2*J[0]+2*M*c*J[1]+(c*c+16/5*M*A)*J[2]+16/5*c*A*J[3]+(272/105)*A*A*J[4]
def grid(three,N):
    lead=[] if three else [2.,2.08,np.sqrt(5.),2.5,2.92]
    mu,w=mesh(lead+[3.,3.01,3.04,3.15,3.5,4.,5.,7.,11.,17.,26.,40.,66.,110.,190.,310.,540.,900.],N)
    return mu,w*2*mu
def base(mu,w,amp,d,name,Z=1.):
    v=density(mu,name)*w*amp**2*kernels(mu,d)[0]*np.exp(-(d-2*b0)*mu)
    h=1-mu*mu
    return np.array([[np.sum(v*h*h),np.sum(h*v)],[np.sum(h*v),Z*m0*m0*G(1,d)+sum(v)]])
def ck(C,T,bt):
    u=C[1,1]
    return (6*u**3+9*k0*u*T[0,2,0,2]+k0*k0/bt*T[0,3,0,3])
def score(mu,w,s,P,d):
    i=w*np.exp(-mu*d)/(s*(mu*mu-1)**2)*(k0*m0**3)**2
    v=B1(mu,d,P)
    return np.dot(i,B2(mu,d,P)),np.dot(i,v**2/kernels(mu,d)[0])
def logprod(mu,nodes):
    v=nodes[:,None]-mu**2
    return np.prod(np.sign(v),axis=0),np.sum(np.log(np.maximum(abs(v),1.e-220)),axis=0)
# One-particle coefficient c(k) = cA + cB * (E^4 + sum k_i^4).
def shell_coeff(N):
    r,w=mesh([0,.32,.52,.65,b0,.9,1.2,2.,4.,9.,19.,31.],N)
    x,z=roots_chebyu(N+16)
    common=k0*4*pi*w*r**3*F.pot(r)[1]**3
    def mean(j):return np.einsum("i,ij,j->",common,np.exp(r[:,None]*x),x**j*z)
    a=mean(1);b=mean(3)
    return a-b,2*b-a
A0,A4=shell_coeff(70)
c=A0+A4
a,b=shell_coeff(46)
R.check("one_particle_coefficients",max(abs(a/A0-1),abs(b/A4-1))<1.e-8 and c<0.)
R.metric("pole_value",c);R.metric("pole_angular",A4)
def pole_terms(d,c=A0+A4):
    I=kernels(np.array([1.]),d)[:,0]*np.exp(-d)
    p=c*I[0]+A4*(2*I[1]+8/5*I[2])
    u=c*c*I[0]+4*c*A4*I[1]+(4*A4**2+16/5*c*A4)*I[2]+32/5*A4**2*I[3]+272/105*A4**2*I[4]
    return p,u
pole=[];lin=[]
mu,w=grid(True,52);U,q=grid(False,52)
P=phases(mu,112);A=ff_scaled(mu);H=ff_scaled(U)
R.check('three_body_positive',np.min(P)>0)
cost=[];ctrl=[];raw=[];det=[];fastlimit=[];exterior=[];case=[]
M2,V=grid(True,31);P2=phases(M2,78)
for d in [1.5,2.,2.5,3.,4.,5.,6.,7.,8.,10.,12.,16.,20.,24.,30.,40.,50.,60.,80.,100.]:
    T=integral(F,d,N=23,classes=(0,))[0,0]
    K=base(U,q,H,d,'band')
    ctrl.append([d,np.max(abs(K/F.cross(d)-1.))])
    kernel=B1(mu,d,P)*A*np.exp(-mu*(d-b0))
    bare=-k0*m0**3*np.sum(w*kernel)
    exterior.append([d,bare,k0*pole_parts(F,d,0)[0],abs(bare/(k0*pole_parts(F,d,0)[0])-1)])
    z0,z1=pole_terms(d)
    brute=k0*T[0,1,0,3]
    continuum=k0*m0**3*np.sum(w*kernel/(mu**2-1))
    calc=m0*z0+continuum
    pole.append([d,m0*z0,continuum,calc,brute,abs(brute/calc-1),z1])
    for label in ('p0','p2','p3','p4'):
        m=density(mu,label)
        u,v=score(mu,w,m,P,d)
        uc,vc=score(M2,V,density(M2,label),P2,d)
        B=base(U,q,H,d,label)
        q33=ck(B,T,bnoise)
        cost.append([label,d,d/2,u,v,q33,u/q33,v/q33,abs(uc/u-1),abs(vc/v-1)])
        lin.append([label,d,z1,u,q33,(u+z1)/q33,brute**2/(B[1,1]*q33),u/q33])
    if d in [1.5,2.,4.,10.]:
        for name in ('band','fast','p0'):
            B=base(U,q,H,d,name)
            q33=ck(B,T,bnoise)
            for n in range(41 if name=="fast" and d==10. else 13):
                nodes=4.5+roots_legendre(n)[0]/2 if n else np.array([])
                _,logp=logprod(U,nodes)
                sign,lp=logprod(mu,nodes)
                tail=-U*U+4 if name=="fast" else np.zeros_like(U)
                dd=.4 if name=="fast" else density(U,name)
                xi=np.sum(q*dd*H*H*kernels(U,d)[0]*(U*U-1)**2*np.exp(2*logp-U*(d-2*b0)+tail))
                cross=-k0*m0**3*np.sum(w*sign*B1(mu,d,P)*A*np.exp(lp-mu*(d-b0)))
                raw.append([name,d,n,xi,cross,q33,cross**2/(q33*xi),xi*q33-cross**2])
    # Isotropic KL plus non-Gaussian derivative external G. With and without isolated pole.
    for name in ('p0','fast'):
        for Z in (0.,1.):
            B=base(U,q,H,d,name,Z)
            a=2*B[0,0]**2
            b=2*B[0,1]**2+k0*T[2,0,0,2]
            c=2*B[1,1]**2+k0*T[0,2,0,2]
            det.append([name,d,Z,a,b,c,a*c-b*b,b*b/(a*c),ck(B,T,.1)])
    if d==2.:
        for ymax in (4.,5.,7.,9.,11.,13.,16.,18.,21.,24.):
            m,u=mesh([3.,3.3,4.]+([ymax] if ymax>4 else []),280)
            P3=phases(m,128)
            v=score(m,2*m*u,fast(m),P3,d)
            fastlimit.append([d,ymax,*v])
R.save("pole","distance isolated continuum sum direct rel_error isolated_cost",pole)
R.save("optimal","sigma distance pole_cost filtered_cost Q33 unrestricted raw_g filtered",lin)
R.check("pole_plus_continuum",R.metric("unfiltered_recheck",max(r[5] for r in pole))<1.e-6)
R.check("Cauchy_upper",all(r[5]>=max(r[6],r[7]) for r in lin))
R.check("ordinary_one_three_failure",min(a[6] for a in lin if a[1]>=20)>1)
R.save('projection','sigma R L filtered radial Q33 ratio_filtered ratio_radial filtered_spread radial_spread',cost)
R.save('compact_check','distance max_relative',ctrl)
R.save('phase_space','distance phase_integral position_integral rel_error',exterior)
R.save('polynomial','sigma distance N Q11 Q13 Q33 ratio det',raw)
R.save('noncompact_quadratic','sigma distance pole QXX QXY QYY det ratio Q33',det)
R.save('fast_cut','distance upper_mu full radial',fastlimit)
R.check('compact_limit',R.metric('C_recheck',max(c[1] for c in ctrl))<1.e-10)
R.check('position_vs_Lorentz_phase',R.metric('Q13_recheck',max(c[-1] for c in exterior))<5.e-10)
R.check('all_vs_radial',min(c[3]/c[4] for c in cost)>=1-1.e-10)
R.check('refine',R.metric('refine_error',max(max(c[-2:]) for c in cost))<2.e-5)
R.check('noncompact_failure',min(a[7] for a in det if a[1]>=4)>1.)
R.check('no_pole_law',.1<.4*.5*(16/25))
R.check('tail_contrast',all(a[6]<=next(c[7] for c in cost if c[1]==a[1] and c[0]=='p0')*(1+1e-10)
       for a in raw if a[0]=='p0'))
R.check('exponential_tail',fastlimit[-1][2]>1.e100)
R.check('polynomial_failure',all(max(a[6] for a in raw if a[1]==d and a[0]=='fast')>1. for d in [1.5,2.,4.,10.]))
R.check('continuum_budget_small',any(a[6]<1. for a in cost))
# fit power for the large-R norm comparison; no exponential term in this ratio
for r in ['p0','p2','p3','p4']:
    f=np.array([t[1:8] for t in cost if t[0]==r and t[1]>=20])
    t=f[:,0]
    X=np.stack([np.log(t),np.ones_like(t),1/t,1/t**2,1/t**3],axis=1)
    a=np.linalg.lstsq(X,np.log(f[:,5]),rcond=None)[0]
    case.append([r,a[0],int(r[1])-2,f[0,5],f[-1,5]])
R.save('threshold_fit','sigma fitted predicted ratio_R20 ratio_R100',case)
R.check('threshold_fit',R.metric('power_spread',max(abs(r[1]-r[2]) for r in case))<.15)
for x in cost:
    if x[0]=='p0' and x[1] in (1.5,2.,4.,10.,40.,100.):R.say("R, L, cost, radial, cubic, ratio",*x[1:7])
R.done()
