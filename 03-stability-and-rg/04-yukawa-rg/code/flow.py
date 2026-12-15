"""Direct 1-loop equations, independent variable test, common metrics and cutoff stop."""
from model import *
from scipy.integrate import cumulative_simpson
from scipy.optimize import minimize_scalar
run=Run("flow",61551)
# Evaluate unsimplified Feynman parameter integrals
ints=[]
for r in [.5,.75,.95,1.,1.00001,1.25,1.4,2.]:
    D=lambda x:1+x*(r*r-1)
    vals=[quad(fun,0,1,epsabs=1e-13,epsrel=3.e-13)[0] for fun in (
        lambda x:x/D(x)**1.5,lambda x:x*r*r/D(x)**2.5,lambda x:D(x)**(-1.5))]
    ints.append([r,*vals,wt(r),ws(r),vertex(r),norm(np.array(vals)-np.array([wt(r),ws(r),vertex(r)]))])
run.save("feynman","r temporal spatial vertex wt ws vtx error",ints)
run.check("parameter_integrals",max(x[-1] for x in ints)<2.e-14)
# integrate directly in x=ln(1+t), variables f, b, log(g^2/8pi^2), logZf, logZb, quartic/fixed units
def direct(e,r0,ts):
    def fun(x,Y):
        f,b,H,zf,zb,l=Y;h=np.exp(H)
        q=h/f**3
        a=(3*b*f*f+2*b*b*f+b**3+4*f**3)/(b*f**3*(f+b)**2)
        return np.exp(x)*np.array([4*h*(b-f)/(3*b*(b+f)**2), h*(f*f-b*b)/(b*f**3),
            e-2*h*a, -2*h/(b*(b+f)**2), -2*q,e*l-36*l*l/b**3-4*l*q+h*q])
    x=np.log1p(ts)
    out=solve_ivp(fun,[0,x[-1]],[1,r0,np.log(Y0),0.,0.,Y0*W0],method='DOP853',t_eval=x,rtol=5e-13,atol=1.e-15)
    assert out.success
    return out.y.T
def to_list(v):return np.array([v['vf'],v['vb'],np.log(v['y']*v['vf']**3),v['logZf'],v['logZb'],v['u']*v['vf']**3])
flow=[];aud=[];fit=[];cross=[];frames=[];cum=[]
for eps in [0.,.1,1.]:
    for r0 in [1.4,.75,1.]:
        o=Flow(eps,r0)
        run.say('flow',prefix(eps,r0),'rhs calls',o.sol.nfev)
        grid=np.linspace(0,o.stop,177)
        pts=[o.point(s) for s in grid]
        A=direct(eps,r0,np.array([z["t"] for z in pts]))
        for p,X in zip(pts,A):
            s=p['s'];k=stats(p)
            flow.append(dict(**p,**k))
            res=abs(X-to_list(p))
            aud.append([eps,r0,s,*res])
        if r0==1:continue
        sel=[u for u in flow if u['eps']==eps and u['r0']==r0 and u['s']>=3.]
        X=np.array([p['t'] for p in sel]);X=np.log(X) if eps==0 else X
        gt=7/15*(eps or 1)
        for key in ['gap','db','hb','df','hf','Lshell','h_gap_test']:
            vals=np.abs([p[key] for p in sel]);expected=gt*(2 if key in ['db','df'] else 2/3 if key=='Lshell' else 1)
            fit.append([eps,r0,key,len(sel),expected,-np.polyfit(X,np.log(vals),1)[0]])
        # End the massless flow at a finite IR cutoff without adding mass to the critical beta functions.
        for tl in [1,5,10,20,40,100,200]:
            if tl>pts[-1]['t']:continue
            p=o.at(tl);k=stats(p)
            cross.append([eps,r0,tl,np.exp(-tl),p['s'],p['r'],p['y'],k['hb'],k['hf'],k['max_defect'],k['metric']])
        if r0==1.4:
            for p in pts[::4]:
                a=stats(p)
                frames.append([eps,p['t'],p['s'],p['cref'],p['cinf'],a['sigma2'],a['hf'],a['hfixed_f'],a['hlim_f'],a['hb'],a['hfixed_b'],a['hlim_b']])
        # Extend in s for tail test, no explicit exp(-t)
        long=Flow(eps,r0,stop=9.)
        step=10 if eps==1. else 1
        S=np.linspace(0,9,1800*step+1)
        q=[long.point(s) for s in S]
        ys=np.array([p['y'] for p in q])
        vals=np.array([kinetic(1/np.sqrt(p['r']),1.,True)[1] for p in q])
        H=np.array([loss(h) for h in vals])
        gp=np.array([abs(p['gap']) for p in q])
        Is=[cumulative_simpson(u,x=S,initial=0.) for u in (H/ys,H,vals/ys,gp/ys,H*ys)]
        for j in range(0,len(S),50*step):
            cum.append([eps,r0,S[j],q[j]['t'],vals[j],H[j],gp[j]/H[j],*[I[j] for I in Is]])
run.save("independent","eps r0 s vf vb logg2 logZf logZb quartic",aud)
dump_rows(run,"trajectory",flow)
run.save("fit","eps r0 observable n asymptotic measured",fit)
run.save("cutoff","eps r0 t_stop mu_min s_stop r_stop y_stop hb hf delta metric",cross)
run.save("frames","eps t s c cinf sigma2 hf hf_lab hf_infty hb hb_lab hb_infty",frames)
run.save("integrals","eps r0 s t h_tangent loss gap_over_loss I_dt I_y_dt h_dt gap_dt I_y2_dt",cum)
run.check("direct_ivp",run.metric('max_ivp_diff',max(max(x[3:]) for x in aud))<5e-9)
run.check('convergence',max(abs(x[4]-x[5])/(x[4]) for x in fit if x[2] not in ('Lshell',))<.02)
run.check('zero_anisotropy',all(x['max_defect']==0 and x['r']==1 for x in flow if x['r0']==1))
def exact_y(e,t):
    if not e:return Y0/(1+5*Y0*t)
    return e/(5+(e/Y0-5)*np.exp(-e*t))
run.check('isotropic_solution',max(abs(x['y']-exact_y(x['eps'],x['t'])) for x in flow if x['r0']==1)<1e-11)
run.check('positive_quartic',min(x['u'] for x in flow)>0)
run.check("affine_and_gap",min(x['sigma2'] for x in flow)>0.5 and max(x['sigma1'] for x in flow)<1e-13)
run.check('secular',all(x['ratio_gap']<10 and x['ratio_shell']<10 for x in flow))
run.check('monotone_ratio',all(abs(x['gap'])<=abs(x['r0']-1)+1e-12 for x in flow))
# Compare the accumulated loss on a coarser integration mesh
rows=[]
for eps in [0.,.1,1.]:
    m=Flow(eps,1.4,stop=9)
    def get(S):
        Y=[m.point(s) for s in S]
        h=np.array([loss(kinetic(1/np.sqrt(u['r']),1,True)[1]) for u in Y])
        y=np.array([u['y'] for u in Y])
        return np.array([cumulative_simpson(h/j,x=S)[-1] for j in (y,1.)])
    a,b=[get(np.linspace(0.,9,n)) for n in ((9001,18001) if eps==1. else (901,1801))]
    rows.append([eps,*a,*b,*abs(a/b-1)])
run.save('cumulative_check','eps I_coarse J_coarse I_fine J_fine rel_I rel_J',rows)
run.check('quadrature',max(max(x[-2:]) for x in rows)<1.e-6)
run.done()
