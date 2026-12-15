"""QED kinetic flow with two independently parametrized equations."""
from model import *
run=Run('flow',71601)
coefs=[]
for r in [.5,.75,.9,1.,1.1,1.4,2.]:
    D=lambda x:x+(1-x)*r*r
    I0,I1,Ib=[quad(fn,0,1,epsabs=1e-13,epsrel=1e-13)[0] for fn in
       [lambda x:(3*r*r-1)*x/D(x)**1.5,lambda x:(1+r*r)*x/D(x)**2.5,lambda x:8*x*(1-x)/r]]
    ref=[wt(r),ws(r),4/(3*r)]
    coefs.append([r,I0,I1,Ib,*ref,max(abs(np.array([I0,I1,Ib])-ref))])
run.save('coefficients','r Wt Ws ZA Wt_closed Ws_closed ZA_closed error',coefs)
run.check('feynman_coefficients',max(p[-1] for p in coefs)<1.e-13)
def lab(e,r0,T):
    def rhs(x,Z):
        c,v,h,za,zf=Z
        g=np.exp(h)
        return np.exp(x)*np.array([2*g*(v*v-c*c)/(3*v*c),
            4*g*(c-v)*(4*v*v+3*v*c+c*c)/(3*c*(v+c)**2),
            e-4*g/(3*v),-4*g/(3*v),-2*g*(3*v*v-c*c)/(c*(v+c)**2)])
    X=np.log1p(T)
    R=solve_ivp(rhs,[0,X[-1]],[1,r0,np.log(Y0),0,0],t_eval=X,method="DOP853",rtol=3.e-13,atol=5.e-16)
    assert R.success
    return R.y.T
traj=[];audit=[];fits=[];long=[];cut=[]
def exact(e,t):
    if not e:return Y0/(1+4*Y0*t/3)
    return e/(4/3+(e/Y0-4/3)*np.exp(-e*t))
for e in [0.,.1]:
    for r0 in [1.4,.75,1.]:
        o=Flow(e,r0,10.)
        run.say('eps r0',e,r0,'calls',o.sol.nfev)
        grid=[o.point(s) for s in np.linspace(0,3.2,129)]
        traj+=grid
        labsol=lab(e,r0,[p['t'] for p in grid])
        for x,p in zip(labsol,grid):
            err=abs(x-[p['cA'],p['v'],np.log(p['y']*p['cA']),np.log(p['Z_A']),np.log(p['Z_psi1'])])
            audit.append([e,r0,p['s'],*err])
        for t in [1,5,10,20,40,50,100,200,500,1000,2000]:
            if t>grid[-1]['t']:continue
            cut.append(o.at(t))
        if r0==1:continue
        raw=[o.point(s) for s in np.linspace(0,10,201)]
        long.extend(raw)
        for start,stop in [(2.,3.2),(7.,10.)]:
            R=[p for p in raw if start<=p['s']<=stop]
            X=np.array([p['t'] for p in R])
            gap=abs(np.array([p['gap'] for p in R]))
            slope=-np.polyfit(X if e else np.log(X),np.log(gap),1)[0]
            fits.append([e,r0,start,stop,len(R),slope,3*(e or 1),7/15*(e or 1),abs(slope/(3*(e or 1))-1)])
rows(run,'trajectory',traj);rows(run,'asymptotic',long);rows(run,'cutoff',cut)
run.save('audit','eps r0 s c v logcoupling logZA logZpsi1',audit)
run.save('fit','eps r0 start stop count measured theory Yukawa rel_error',fits)
run.check('laboratory_ivp',run.metric('max_ivp',max(max(x[3:]) for x in audit))<2.e-9)
run.check('asymptotics',run.metric('late_relative_error',max(x[-1] for x in fits if x[2]==7))<.001)
run.check('isotropic_flow',max(abs(p['y']-exact(p['eps'],p['t'])) for p in traj if p['r0']==1.)<1.e-12)
run.check('limit_speed',max(abs(p['cA']-p['cinf']) for p in long if p['s']==10)<1e-10)
run.check('positivity_and_domain',all(0<p['y']<=.07500001 and .75-1e-13<=p['r']<=1.4+1e-13 for p in long+traj))
run.check('ward_running',max(abs(np.log(p['y']*p['cA']/Y0)-p['t']*p['eps']-np.log(p['Z_A'])) for p in traj)<2.e-10)
run.done()
