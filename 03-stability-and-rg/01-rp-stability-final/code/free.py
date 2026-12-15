"""Analytic rank two defects and independent Galerkin checks for massive scalars."""
from bench import *
from scipy.optimize import minimize_scalar
R=Run("quadratic",614241)
def defects(t,u):
    x=t*np.sqrt(u);y=x*x
    return ((1-u)*y/(8*(np.sqrt(1+y+y*y)+1)),
            (1-u)*x*(1+np.sqrt(2+y))/(8*(1+y)))
def maxdef(t,i):
    r=minimize_scalar(lambda u:-defects(t,u)[i],bounds=(0,1),method='bounded',options={'xatol':1e-14})
    return r.x,-r.fun
rows=[];fits=[]
for sign in [1,-1]:
    sub=[]
    for eps in np.geomspace(.5,1e-8,36):
        c=1+sign*eps
        t=abs((sign*eps)*(2+sign*eps)/(2*c))
        u,d=maxdef(t,0); v,h=maxdef(t,1)
        metric=abs(1/c**2-1)/2 # distance to scalar in op norm
        supdiff=abs(1-c)/(1+c)
        row=[sign,eps,c,t,u,d,v,h,metric,supdiff,d/eps**2,h/eps]
        sub.append(row);rows.append(row)
    for cutoff in [.01,1e-4]:
        a=np.array([r for r in sub if r[1]<=cutoff])
        for j,name in [(5,'negative'),(7,'skew'),(8,'metric'),(9,'anisotropy')]:
            slope,intercept=np.polyfit(np.log(a[:,1]),np.log(a[:,j]),1)
            fits.append([sign,cutoff,name,len(a),slope,np.exp(intercept)])
R.save('free','sign eps c tau u_d d u_h h metric anisotropy d_over_eps2 h_over_eps',rows)
R.save('fits','sign cutoff target samples slope prefactor',fits)
R.check('small_e_limits',all(abs(r[-2]-1/64)<1e-8 and abs(r[-1]-(1+np.sqrt(2))/(12*np.sqrt(3)))<1e-8 for r in rows if r[1]<1e-7))
R.check('exponents',all(abs(x[4]-(2 if x[2]=='negative' else 1))<1e-4 for x in fits if x[1]<1e-3))
# Laguerre projection from rational symbol on real q, no pole formula.
tab=[]
for eps in [.3,.05,.005,-.01]:
    c=1+eps;a=(1+c*c)/2;b=(1-c*c)/2;S=a-b*b/a
    tau=abs(b)/c
    for mass in [.1,1.,4.]:
        for idx in [0,1]:
            u,ex=maxdef(tau,idx)
            k=mass*np.sqrt((u/(1-u))/S)
            scale=mass/np.sqrt((1-u)*a)
            th=np.arange(4096)*2*np.pi/4096;q=scale*np.tan(th/2)
            C=mass**2/(a*q*q+2*b*k*q+a*k*k+mass**2)
            coef=np.fft.fft(C)/len(C)
            for N in [2,4,8,16,32]:
                Z=coef[1+np.add.outer(np.arange(N),np.arange(N))]
                raw=max(0.,-np.linalg.eigvalsh(Z.real)[0]) if idx==0 else np.max(abs(np.linalg.eigvalsh(Z.imag)))
                tab.append([eps,mass,idx,k,N,ex,raw,abs(ex-raw)])
R.save('laguerre','eps mass part tangent N exact projected error',tab)
R.check('real_axis_laguerre',R.metric('max_error_N32',max(x[-1] for x in tab if x[4]==32))<5e-14)
R.check('galerkin_lower_bound',all(x[-2]<=x[-3]+2e-14 for x in tab))
# Matrix, group and level-set tests
tab=[];e=np.eye(4);fin=directions()['fin']
def calc(A,n):
    y=n@np.einsum('ij,j->i',A,n)
    k=np.einsum('ij,j->i',A,n)-y*n
    tau=np.sqrt(max(0.,k@np.linalg.solve(A,k)/y))
    return tau,maxdef(tau,0)[1],maxdef(tau,1)[1]
for j in range(120):
    q,_=np.linalg.qr(R.rng.normal(size=(4,4)))
    h=10**R.rng.uniform(-4,.3)
    eig=np.exp(h*R.rng.uniform(-1,1,4))
    A=np.einsum('ij,j,kj->ik',q,eig,q)
    dev=norm(A-np.trace(A)*e/4)/max(eig)
    vals=np.array([calc(A,n) for n in fin])
    y,d,k=vals.max(axis=0);miny=min(y,1.)
    tab.append([j,h,dev,y,d,k,32*y,miny**2/80,miny/(12*np.sqrt(2))])
R.save('metric','id scale frobenius tau d h bound lower_d lower_h',tab)
R.check('group_and_tau',all(x[2]<x[6] and x[4]>=x[7] and x[5]>=x[8] for x in tab))
# Level-set moments for normalized C=1/(1+p^T A p) and reflection swapping axes 0,1.
tab=[]
for eps,c0 in [(s,c) for s in [.0001,.01,.1,.2] for c in [.25,.5,.75]]:
    c=1+eps;eta=(c-1)/(c+1)
    A=np.diag([1,c*c,c*c,c*c]);T=e[[1,0,2,3]]
    def M(t):return np.pi**2*(1/t-1)**3/(12*c**3)*np.linalg.inv(A)
    D=np.einsum('ji,jk,kl->il',T,M(c0),T)-M(c0)
    bound=np.trace(M(c0-eta)-M(c0+eta))
    tab.append([eps,c0,eta,np.linalg.norm(D,2),bound])
R.save("levels","eps level eta residual shell_bound",tab)
R.check('level_shell',all(x[-2]<=x[-1] for x in tab))
R.done()
