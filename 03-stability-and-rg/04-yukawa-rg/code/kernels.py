"""One-loop momentum dependence, two prescriptions, independent integration and truncation tests."""
from model import *
run=Run('kernels',61552)
scans=[];audit=[];maxima=[];cut=[];slopes=[];integ=[]
zt=[0.,.5,.85,1.]
def fields(a):
    return dict(zip(['db','hb','dfp','hfp','dfm','hfm'],a))
def sample(row,N=10,P=128,nx=24,cos=zt):
    y=row['y'];r=row['r']
    return [evaluate(z,r,y,N,P,nx) for z in cos]
def peak(D,key):
    return np.array([a[key] for a in D]).max(axis=0)
for eps in [0.,.1,1.]:
    for r0 in [1.4,.75,1.]:
        o=Flow(eps,r0)
        run.say('nonlocal scan',eps,r0)
        grid=np.linspace(0,4.4,89)
        shell=[]
        for j,s in enumerate(grid):
            p=o.point(s)
            D=sample(p)
            for z,U in zip(zt,D):
                for key,a in U.items():
                    scans.append([eps,r0,s,p['t'],z,key,*a])
            for key in ['kin','strict','power']:
                a=peak(D,key);hp=max(a[3],a[5]);L=loss(hp)
                qs=[float(abs(p['gap'])/L) if r0!=1 and L>0 else 0.]
                maxima.append(dict(eps=eps,r0=r0,s=s,t=p['t'],r=p['r'],y=p['y'],scheme=key,**fields(a),delta=max(a),loss=L,ratio=qs[0]))
            if r0!=1:
                shell.append([s,p['y'],maxima[-1]['loss'],maxima[-2]['loss']])
            if j in (0,8,20,40,64,88):
                hi=sample(p,10,208,48);more=sample(p,18,240,48)
                for key in ['kin','strict','power']:
                    a=peak(D,key);b=peak(hi,key);c=peak(more,key)
                    audit.append([eps,r0,s,key,max(abs(a-b)),max(abs(b-c)),min(c-b),*b,*c])
        if r0!=1:
            from scipy.integrate import simpson
            H=np.array(shell)
            for j,name in [(2,'power'),(3,'strict')]:
                for last in [20,40,60,80,88]:
                    S,Y,L=H[:last+1,[0,1,j]].T
                    integ.append([eps,r0,name,S[-1],o.point(S[-1])['t'],simpson(L/Y,x=S),simpson(L,x=S)])
            for key in ['strict','power']:
                rows=[p for p in maxima if p['eps']==eps and p['r0']==r0 and p['scheme']==key and p['s']>=3.]
                X=np.array([p['t'] for p in rows]);X=np.log(X) if eps==0 else X
                for a in ['hb','hfp','delta']:
                    slope=-np.polyfit(X,np.log([p[a] for p in rows]),1)[0]
                    slopes.append([eps,r0,key,a,slope,7/15*(eps or 1)])
            for t0 in [5.,10.,20.,40.,100.,200.]:
                if t0>o.point(4.4)['t']:continue
                q=o.at(t0);D=sample(q)
                for key in ['kin','strict','power']:
                    a=peak(D,key)
                    cut.append([eps,r0,t0,q['r'],key,*a,max(a)])
run.save("slices","eps r0 s t z scheme db hb dfp hfp dfm hfm",scans)
dump_rows(run,"defects",maxima)
run.save("audit","eps r0 s scheme quadrature Nchange min_growth db10 hb10 dfp10 hfp10 dfm10 hfm10 db18 hb18 dfp18 hfp18 dfm18 hfm18",audit)
run.save("slopes","eps r0 scheme part measured asymptote",slopes)
run.save("integrals","eps r0 scheme s t I_dt I_y_dt",integ)
run.save("cutoff","eps r0 t_stop r_stop scheme db hb dfp hfp dfm hfm delta",cut)
run.check("quad",run.metric("max_quad_10",max(x[4] for x in audit))<1e-10)
run.check("nested",min(x[6] for x in audit)>-1e-11)
run.metric("max_abs_change_N10_to_18",max(x[5] for x in audit))
run.check('positive_control',max(u['delta'] for u in maxima if u['r0']==1 and u['scheme']!='strict')<1e-11)
run.check('slopes',max(abs(x[-2]/x[-1]-1) for x in slopes)<.01)
run.check('relative_bound',max(u['ratio'] for u in maxima)<10.)
# Real analytically integrated rank vs Galerkin, including tangents outside the plane
rows=[]
for r in [.75,.98,1.,1.02,1.4]:
    for z in [0.,.1,.5,.88,1.,-.7,-1.]:
        a=evaluate(z,r,.02,16,208)['kin']
        b=np.r_[kinetic(np.sqrt(r),z,False),kinetic(1/np.sqrt(r),z,True),kinetic(1/np.sqrt(r),z,True)]
        rows.append([r,z,*a,*b,max(abs(a-b))])
run.save("free_check","r z db hb dfp hfp dfm hfm db_exact hb_exact dp_exact hp_exact dm_exact hm_exact err",rows)
run.check('analytic_free',run.metric('rank_error',max(x[-1] for x in rows))<1e-11)
# Near-equality response of the first Laguerre mode from differentiation and direct tests.
rows=[]
for y in [.001,.02,.2]:
    for key in ['strict','power']:
        for tag in ['b','f']:
            def ref(q):
                Q=1+q*q
                if tag=='b':
                    R=1+y*(1+3*np.log(Q)) if key=='strict' else (1-y)*Q**y+2*y*(1+np.log(Q))
                    return 2*q*q*R/(np.pi*Q**4)
                R=.25+7*y*np.log(Q)/48 if key=='strict' else .25*Q**(y/4)+y*np.log(Q)/12
                return 2*q*q*R/(np.pi*Q**3)
            a0=2*quad(ref,0,np.inf,epsabs=2e-13,epsrel=2e-13)[0]
            def elem(r):
                q,V=angular(176,1)
                C,F0=form(q,float(tag=='b'),r,y,32)[key]
                if tag=='b':return -np.imag(np.sum(V[0]*C))
                return -np.imag(np.sum(V[0]*(F0[:,0]+F0[:,1])/np.sqrt(2)))
            h=2.e-5;obs=(elem(1+h)-elem(1-h))/(2*h)
            rows.append([y,key,tag,a0,obs,abs(a0-obs)])
run.save('response','y scheme field integrated difference error',rows)
run.check('skew_response',run.metric('max_response_error',max(x[-1] for x in rows))<1e-8)
run.done()
