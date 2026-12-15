"""Independent comparisons against original formulas, analytic moment tests and re-fitting."""
from residual import *
from scipy.optimize import minimize_scalar
run=Run('checks',90102)
deltas=(-.25,-.08,.02,.4)
rows=[];res=[];mom=[];fit=[];trans=[];ward=[]
def analytic_template(code,p,d,y):
    # Implement the positive template independently for speed squared 1+d with exponent fixed at r=1.
    x=1+d;K=np.sum(p[:,1:]**2,1);T=p[:,0]**2
    A=T+x*K;_,a,*_=moment_params(code,y)
    if code=='Yphi':return A**(a-1)
    if code=='QF':
        P=Q.exterior(p)
        return np.einsum('aij,j,akj->aik',P,[x,1,1,1],P)*A[:,None,None]**(a-1)
    return (p[:,:3]*np.array([1,np.sqrt(x),np.sqrt(x)]))*A[:,None]**(a-1)
for model in 'YQ':
    for d in deltas:
        y=.041
        for z in (0.,.37,.91,1.):
            p,V,idx=node(z,9,138);ori=raw(model,d,y,z,9,138,41)
            if model=='Q':
                # Test Ward and both Bianchi slots after rescaling p to the unit sphere.
                t=p[::10];t=t/np.linalg.norm(t,axis=1)[:,None]
                J=np.stack([Q.closed(u) for u in t]);Mx=Q.maxwell(t,1+d)
                values=[Q.fforms(t,1+d,y,x)[2] for x in (0,1,3)]
                W=values[1]
                ward.append([d,z,norm(np.einsum('aij,aj->ai',Mx,t)),norm(np.einsum('aij,ajk->aik',J,W)),
                             norm(np.einsum('aij,akj->aik',W,J)),max(norm(A-W) for A in values)])
            for k,L in form(model,p,d,y,41).items():
                diff=(ori[k]-L[0])/(y*d)-L[1]
                m=max(h(X) for X in matrix(diff,V,idx))
                rows.append([k,d,y,z,np.max(abs(diff)),m])
    for d in (.4,-.25,1.e-4,0.):
        y=.075 if model=='Q' else .02
        grid=(0.,.5,.85,1.)
        a=sample(model,d,y,only=True);b=sample(model,d,y,N=8,m=194,nx=50,only=True)
        c=sample(model,d,y,N=18,m=194,nx=50,only=True)
        g=sample(model,d,y,N=18,m=194,nx=50,grid=sorted(set(grid)|set(np.linspace(0,1,17))),only=True)
        for k in labels[model]:
            res.append([k,d,y,a[k],b[k],c[k],g[k],abs(a[k]-b[k]),c[k]-b[k],g[k]-c[k]])
    for k in labels[model]:
        for y in ((0.,.02,.05,.2) if model=='Y' else (0.,.02,.05,.075)):
            w,A,det=witnesses(k,y);raw0=actual_moments(k,y)
            z=1. if k in ('Yphi','QF') else 0.
            p,V,ind=node(z,2,200)
            def probe(u):
                t=analytic_template(k,p,u,y)
                if k=='QF':
                    e=Q.exterior(Q.tau)@Q.I[3]
                    t=np.einsum('i,aij,j->a',e,t,e)
                elif k!='Yphi':t=mv(t,Q.tau[:3])
                a,b=-(mv(V,t)).imag[:2]
                return np.array([a,(b+2*a)/4])
            g0=1e-5
            deriv=(probe(g0)-probe(-g0))/(2*g0)
            rho=A[1]/A[0]
            tangent=(1-moment_params(k,y)[1]) if k in ('Yphi','QF') else -.25
            mom.append([k,y,*w,*raw0,rho,det,max(abs(w-raw0)),max(abs(deriv-tangent*A))])
        # Optimize the first two skew moments using the exact same spectral exponent throughout.
        y=.02 if model=='Y' else .075
        z=1. if k in ('Yphi','QF') else 0.
        p,V,ind=node(z,2,200)
        for j in (4,6,8,10,12,14):
            d=2.**(-j)
            a=y*Y.wt(1+d)/2 if k=='Ypsi' else 2*y/(3*(1+d)) if k=='QF' else moment_params(k,y)[1]
            # projection on tau/e3 transverse, or Dirac tau component
            def tmp(s):
                T=p[:,0]**2;K=np.sum(p[:,1:]**2,axis=1)
                v=(T+(1+s)*K)**(a-1)
                if k not in ('Yphi','QF'):
                    v=v*(p[:,0]+np.sqrt(1+s)*p[:,1])/np.sqrt(2)
                A,B=-(mv(V,v)).imag[:2]
                return np.array([A,(B+2*A)/4])
            speed=d if k=='Yphi' or k.startswith('Qpsi') else -d/(1+d)
            target=tmp(speed)+d*y*actual_moments(k,y,d)
            cost=lambda u:norm((target-tmp(speed+d*y*u))/(d*y))
            opt=minimize_scalar(cost,bounds=(-12.,12.),method='bounded',options={'xatol':1e-10})
            assert opt.success
            u0,A,det=witnesses(k,y)
            fit.append([k,j,d,y,cost(0.),opt.fun,opt.x,abs(det)/np.hypot(1,A[1]/A[0])])
    # Refine the early-time rise with nested grid and basis sizes.
    initial=1.4 if model=='Y' else .75
    Obj=(Y if model=='Y' else Q).Flow(.1,initial)
    key=labels[model][0]
    for s in np.linspace(0,.12,13):
        x=Obj.point(s);d=x['gap'];y=x['y'];v=[]
        for N in (8,16,24):
            # Use the full sampled angular set and both endpoints.
            Z=sorted(set(np.linspace(0,1,17))|{.85})
            H=[compute(model,d,y,z,N=N,m=160,nx=32,only=True)[key] for z in Z]
            v.extend([y*abs(d)*max(H),Z[np.argmax(H)]])
        trans.append([key,s,x['t'],d,y,*v])
run.save('legacy','channel gap y z max_symbol_diff skew_matrix_diff',rows)
run.save('identities','gap z Ward left_Bianchi right_Bianchi gauge',ward)
run.save('resolution','channel gap y coarse quad fine dense mass_change mode_growth angle_growth',res)
run.save('moments','channel y u0 u1 measured0 measured1 rho determinant moment_error template_error',mom)
run.save('refit','channel j gap y unfit scaled_min shift_scaled limit',fit)
run.save('transient','channel s t gap y eps8 z8 eps16 z16 eps24 z24',trans)
run.check('legacy_direct',run.metric('legacy_error',max(v[-1] for v in rows))<2e-10)
run.check('ward_gauge',run.metric('gauge_error',max(max(v[2:]) for v in ward))<1e-12)
run.check('hankel_integrals',run.metric('mom_error',max(v[-2] for v in mom))<2e-11)
run.check('metric_derivative',run.metric('tangent_error',max(v[-1] for v in mom))<1e-8)
run.check('no_metric_fit',min(abs(v[-3]) for v in mom)>.002)
run.check('quadrature',run.metric('quad',max(v[-3] for v in res))<2e-8)
run.check('nested',min(min(v[-2:]) for v in res)>-2e-10)
run.metric('mode_change',max(v[-2] for v in res));run.metric('angle_change',max(v[-1] for v in res))
run.check('optimized_asymptotics',run.metric('refit_rel',max(abs(v[5]/v[-1]-1) for v in fit if v[1]==14))<.005)
run.check('transient',all(max(v[-2] for v in trans if v[0]==k)>1.005*next(v[-2] for v in trans if v[0]==k) for k in ('Yphi','QF')))
run.done()
