"""Tangential scans, residue vs real-axis check, exchange trials and polarization tests."""
from model import *
from scipy.optimize import minimize_scalar
run=Run('scaling',61540)
cases=['D','W','Shear','Hel','A','F','Max','LA','LF']
eps=[0.,.05,.02,.01,.005,.002,.001,.0005,.0002,.0001,.00005,.00002]
tans=[t*x for x in [.125,.4,.75,1.,1.6,3.,12.]]+[I[2],I[3],t+I[2],t-I[3],2*I[3],t+I[2]+I[3]]
def split(v):
    d,h=v[:2]
    return [d,h,*(v[2:] if len(v)>2 else (0.,0.))]
peaks=[];audit=[];fits=[];witness=[]
for tag in cases:
    sub=[]
    for v in eps:
        ks=tans+([t*0] if mass(tag) else [])
        tab=np.array([scores(fftH(tag,v,k,6,128)) for k in ks])
        peak=tab.max(axis=0);jj=tab.argmax(axis=0)
        row=[tag,v,*split(peak),*split(jj)]
        peaks.append(row)
        if v and v<=.001:sub.append([v,*peak])
        if v in [0,.05,.01,.001,.0001]:
            for j in sorted({3,*jj}):
                k=ks[j];X=fftH(tag,v,k,8,512)
                Zc=contourH(tag,v,k,8,96)
                x=scores(X);z=scores(Zc)
                x2=scores(fftH(tag,v,k,12,512))
                audit.append([tag,v,j,max(norm(a-b) for a,b in zip(X,Zc)),norm(x-z),norm(x-x2),*split(x),*split(z)])
        for sign,H in enumerate(fftH(tag,v,t,4)):
            D=len(H)//4
            coeff=(2 if sign else 0) if tag=='Hel' else 0
            witness.append([tag,v,sign,*dh(H),H[D+coeff,D+coeff].real,np.linalg.eigvalsh(herm(H))[-1]])
    data=np.array(sub)
    for j,name in enumerate(['dplus','hplus','dminus','hminus'] if ferm(tag) else ['d','h']):
        slope,inter=np.polyfit(np.log(data[:,0]),np.log(data[:,j+1]),1)
        fits.append([tag,name,len(data),slope,np.exp(inter)])
    run.say(tag,'eps=1e-3',data[0],'slopes',[round(f[3],6) for f in fits if f[0]==tag])
run.save('tangents','id tau y z',[[j,k@t,k[2],k[3]] for j,k in enumerate(tans+[t*0])])
run.save('peaks','model eps d1 h1 d2 h2 id_d1 id_h1 id_d2 id_h2',peaks)
run.save('fits','model part count slope prefactor',fits)
run.save('audit','model eps id matrix_diff eigen_diff N8_to_N12 d1 h1 d2 h2 pole_d1 pole_h1 pole_d2 pole_h2',audit)
run.save('compression','model eps charge d h null_diagonal top',witness)
run.check('real_axis_contour',run.metric('max_matrix_error',max(a[3] for a in audit))<1e-11)
run.check('convergence',run.metric('max_8_12',max(a[5] for a in audit))<1e-8)
run.check('slope',all(abs(a[3]-(2 if a[1][0]=='d' else 1))<.008 for a in fits))
run.check('free_limit',max(max(p[2:6]) for p in peaks if p[1]==0.)<5e-13)
run.check('null_test',all(x[-2]<0 for x in witness if x[0] in ['LA','LF','Hel'] and 0<x[1]<.01))
# Unitary exchange search restricted to the n,t plane, always using the SAME exchange for both charges and all k.
rows=[]; fit=[]
for tag in ['D','W','Hel']:
    data=[]
    for v in [.02,.005,.001,.0003,.0001,.00003]:
        grids=[t,-t,I[2],-I[2],t*.3,t*2]+([t*0] if tag!='W' else [])
        N=4;u=gam(tag,n)
        Ts=[a for k in grids for a in fftH(tag,v,k,N,128)]
        def obj(theta):
            U=gam(tag,np.cos(theta)*n+np.sin(theta)*t)
            A=np.kron(np.eye(N),mm(U,adj(u)))
            return np.max([dh(mm(A,X)) for X in Ts],axis=0)
        def opt(part):
            def target(x):
                q=obj(v*x)
                return (max(q) if part==2 else q[part])/(v*v if part==0 else v)
            # convexity is not presumed; refine the best grid cell
            y=np.linspace(-1.5,1.5,13);j=np.argmin([target(x) for x in y])
            r=minimize_scalar(target,bounds=(y[max(0,j-1)],y[min(12,j+1)]),method='bounded',
                              options={'xatol':2e-6})
            theta=v*r.x
            return theta,obj(theta)
        th1,a=opt(0);th2,b=opt(2)
        polar=np.arctan2(dot(t,mv(Lmat(tag,v),n)),dot(n,mv(Lmat(tag,v),n))) if tag!='Hel' else 0.
        f=obj(0.);pol=obj(polar)
        rows.append([tag,v,*f,polar,*pol,th1,*a,th2,*b])
        if v<=.005:data.append([v,a[0],max(b)])
    data=np.array(data)
    for j in range(2):fit.append([tag,['d','delta'][j],np.polyfit(np.log(data[:,0]),np.log(data[:,1+j]),1)[0]])
run.save('angles','model eps fixed_d fixed_h polar_angle polar_d polar_h theta_d opt_d h_at_opt_d theta_delta d_at_opt_delta h_at_opt_delta',rows)
run.save('optfits','model target slope',fit)
run.check('trial_slopes',all(abs(f[-1]-(2 if f[1]=='d' else 1))<.02 for f in fit))
# Krein and helicity eigenvalues at fixed k and the local resolvent formula
rows=[]
for j in range(24):
    k=run.rng.normal(size=3);w=np.sqrt(1+k@k);q=run.rng.normal();p=np.r_[q,k]
    v=run.rng.uniform(.001,.2)
    e=(1-v*np.arange(3))*w-v*np.arange(3)*k[2]
    neg=-(1-v*np.arange(3))*w-v*np.arange(3)*k[2]
    A=norm(np.sort(np.linalg.eigvals(dyn(k,v)).real)-np.sort(np.r_[e,neg]))
    h=mm(G[0],helD(np.r_[0,k],v))
    b=(1-v/2)*w;c=v*norm(k)/2
    B=norm(np.linalg.eigvalsh(h)-np.array([-b-c,-b+c,b-c,b+c]))
    C=norm(lam(p,v)-lam(p,v,True))
    ref=blocks(sym('A',p,0),-1j*wedge(p).T/(1+p@p),1j*wedge(p)/(1+p@p),sym('F',p,0))
    rows.append([j,v,A,B,C,norm(lam(p,0)-ref)])
run.save('original','id eps proca_spectrum hel_spectrum resolvent undeformed',rows)
run.check('canonical_models',max(max(x[2:]) for x in rows)<1e-11)
run.done()
