"""Shape-free envelopes, escape of mass, variable-scale and two-metric controls."""
from model import *
run=Run('bounds',72802)
T=[];escape=[];escape2=[];spread=[];cross=[];uv=[]
def envelopes(name):
    l,w=measure(name,160);E=np.sqrt(l+1);Z=np.sum(w/E**2)
    # Integrable weighted sums and positive exponential probes. min over all directions
    # in the theorem is taken only after choosing k along or perpendicular to b.
    data=[]
    for j in range(34):
        R=2.**j
        m=spectral_mass(name,R**2-1,4*R**2-1)
        data.append([m/R**3,m/R,m/R])
    B=np.max(data,axis=0)/Z
    ss=2.**np.arange(-5.,10.,.125)
    probes=np.array([[np.sum(w*t/(2*E*(t+E)**3)),np.sum(w*t/(4*np.sqrt(2)*(t+2*E)**2)),
                      np.sum(w*t*t/(4*(t+E)**3))] for t in ss])/Z
    sums=np.array([np.sum(w/E**3),np.sum(w/E),np.sum(w/E)])/Z
    lo=B/np.array([108.,100*np.sqrt(2),108])
    hi=np.minimum(20*np.pi*np.array([4,6,144])*B,[16,18,464]*sums)
    for i,k in enumerate('SDF'):
        T.append([name,k,Z,B[i],lo[i],probes[:,i].max(),ss[probes[:,i].argmax()],hi[i],sums[i]])
    for v in [.75,.995,1.005,1.25]:
        tau0=abs(v*v-1)/2
        R=peak(name,v,N=12,m=112)[[1,3,7]]/tau0
        cross.append([name,v,*R,*probes.max(0),*hi])
for name in MSET:envelopes(name)
run.save('envelopes','name spin Z shell_sup dyadic_lower probe_lower probe_scale upper moment',T)
run.save('comparison','name v hS_tau hD_tau hF_tau loS loD loF hiS hiD hiF',cross)
run.check('bounds_samples',all(all(row[5+i]<row[2+i]<row[8+i] for i in range(3)) for row in cross))
# v=1.02, tangent |k|=1. Evaluate exponentials at automatically matched rates as well.
v=1.02;tauv=(v*v-1)/2
def probe(l,w):
    scale=np.sum(w/(1+l))
    norm0=np.array([np.sum(w/l),np.sum(w/np.sqrt(l)),sum(w)])
    rates=np.unique([1.,np.sqrt(1+l.min()),np.sqrt(1+l.max())])
    A=np.max([both(poles(l,w,v,z,N=5,tau0=t))[[1,3,7]] for t in rates for z in (0.,1.)],axis=0)/tauv
    E=np.sqrt(1+l)
    shell=np.array([sum(w/E**3),sum(w/E),sum(w/E)])/scale
    return [scale,*A,*(A*scale/norm0),*shell]
q,w=gauss(36)
for j in range(11):
    t=2.**(-j)
    l=np.r_[t*t*(1+q),t**4*(1+q)]
    escape.append(['light',t,*probe(l,np.tile(w/2,2))])
    L=1/t
    escape.append(['heavy',L,*probe((1+q)*L*L,w)])
    # actual normalized mixture C=(1-s)/(1+p^2)+s^2/(s+p^T A p)
    s=t;M=1-s+s
    at1=both(poles(np.array([s]),np.array([s*s]),v,1,N=12,normalize=M))[1]
    opt=both(poles(np.array([1.]),np.array([s]),v,1,N=12,normalize=M))[1]
    escape2.append([s,at1,opt,opt/s,1/(2-s),(v*v-1)/(2-s)])
run.save('escape','kind mass Z localS localD localF totalS totalD totalF momentS momentD momentF',escape)
run.save('two_metrics','s hS_unit hS_matched hS_matched_over_s light_share_jet jet_split',escape2)
run.check('escape',escape[-1][3]<.001 and escape[-2][3]>.2 and escape[-1][4]>30.)
run.check('two_metrics',np.ptp([t[3] for t in escape2])<1e-14 and escape2[-1][-2]>=.5)
# N nonoverlapping log bands, every band carries 1/N of the global comparison norm.
# At k=1 the compression below is a lower bound on the global supremum.
for count in (1,2,4,8,16,32):
    band=4.**np.arange(count);m2=(band**2)[:,None]*(1+q)
    for spin,idx,power in [('S',1,1.),('D',3,.5),('F',7,0.)]:
        ww=m2**power*w[None,:]/count
        L=m2.ravel();W=ww.ravel()
        a=max(both(poles(L,W,v,z,N=9,normalize=1))[idx] for z in (0.,1.))/tauv
        # High section mu = 4**count. Unit-section pole code with the original M_i fixed.
        mu=4.**count
        wnew=W/mu**(2*power)
        matched=max(both(poles(L/mu**2,wnew,v,z,N=9,normalize=1))[idx] for z in (0.,1.))/tauv
        spread.append([count,spin,1/count,a,count*a,matched])
run.save('spread','bands spin max_global_share h_over_tau_at_unit bands_times_ratio h_over_tau_high',spread)
run.check('bands',all(.005<x[4]<2 and (x[5]>.2 if x[1]=='F' else x[5]*x[0]<1.) for x in spread))
# Critical truncated KL density: high shell asymptotic index 2a-1.
for a in [.25,.5,.75]:
    for j in range(1,17):
        R=2.**j
        m=np.sin(np.pi*a)/np.pi*((4*R*R-1)**a-(R*R-1)**a)/a
        uv.append([a,j,R,m/R**3,m/R,m/R/(100*np.sqrt(2)),m/R/108])
run.save('critical_shell','a j R shellS shellDF lowerD lowerF',uv)
run.check('critical_boundary',all(abs(np.polyfit(np.log2([x[2] for x in uv if x[0]==a][-5:]),np.log2([x[4] for x in uv if x[0]==a][-5:]),1)[0]-(2*a-1))<1.e-6 for a in [.25,.5,.75]))
run.done()
