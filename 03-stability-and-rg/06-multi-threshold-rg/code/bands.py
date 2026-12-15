"""Positive multi-metric mixtures, threshold geometry and identifiability."""
from residual import *
import kl
from scipy.optimize import brentq
run=Run('bands',90103)
x,w=kl.gauss(68);w=w*30*x**2*(1-x)**2
def mix(diff,offset,sign):
    l1=1+x;l2=l1+offset;Z=.5*sum(w/(1+l1)+w/(1+l2))
    ans=[]
    for z in (0.,.5,.85,1.):
        a=kl.poles(l1,w/2,np.sqrt(1+diff),z,N=10,normalize=Z)
        b=kl.poles(l2,w/2,np.sqrt(1+sign*diff),z,N=10,normalize=Z)
        ans.append([[h(skew(u+v)),h(skew(u))+h(skew(v))] for u,v in zip(a,b)])
    return np.max(ans,0)[[0,1,3]]
B=[];F=[];A=[];T=[];R=[]
for ex,sgn,shape in [('aligned',1,3.),('separated',-1,3.),('merging',-1,None),('equal',-1,0.)]:
    for j in range(3,17):
        d=2.**(-j);o=d if shape is None else shape
        for spin,(a,b) in zip('SDF',mix(d,o,sgn)):
            B.append([ex,spin,j,d,o,d/2,a,b,a/b])
    for spin in 'SDF':
        M=[row for row in B if row[0]==ex and row[1]==spin][-6:]
        slope=np.polyfit(np.log([t[3] for t in M]),np.log([t[6] for t in M]),1)[0]
        early=[a for a in B if a[0]==ex and a[1]==spin and 8<=a[2]<=13]
        F.append([ex,spin,slope,M[-1][-1],np.polyfit(np.log([t[3] for t in early]),np.log([t[6] for t in early]),1)[0]])
# Analytic two-moment compression of the derivative for two shifted spectra. q^2 term for S, q^4 for F.
t,wt=Q.gauss(190);theta=t*np.pi;q=np.tan(theta/2);U=1+q*q
for j in range(-2,15):
    gap=2.**-j
    for code in 'SDF':
        G=[]
        for off in (0.,gap):
            f=1/(U[:,None]+1+x+off)
            V=mv(f if code=='D' else f*f,w)
            if code=='F':V=q*q*V
            if code=='D':V=V/4
            d=wt*2*q*q/U*V
            G.append([sum(d),sum(d/U)])
        e=np.linalg.svd(np.array(G),compute_uv=False)
        A.append([code,gap,e[0],e[1],e[0]/e[1]])
# Exact cancellation: one preferred axis per component, uniform B4 average.
rng=run.rng
for d in (.01,.1,.4):
    p=rng.normal(size=(120,4));basis=np.eye(4)
    def value(p):
        return np.mean(1/(1+np.sum(p*p,axis=1)[:,None]+d*p*p),axis=1)
    err0=max(max(abs(value(p)-value(np.einsum('ab,ib->ia',refl(n),p)))) for n in directions()['fin'])
    R.append([d,err0,value(basis[:1])[0]-value(np.ones((1,4))/2)[0]])
# Free multiparticle threshold for unequal constituent masses and speeds. Stationarity with common group velocity.
for m,v in [([1.,2.],[1.,1.]),([1.,2.],[1.,1.4]),([.5,1.,3.],[1.2,.9,1.1])]:
    m=np.array(m);v=np.array(v)
    M=sum(m);c2=M/sum(m/v**2)
    for P in [.01,.025,.1,.5,1,3,10,100]:
        def k(u):return m*u/(v*np.sqrt(v*v-u*u))
        u=brentq(lambda u:sum(k(u))-P,0.,min(v)*(1.-1e-13),xtol=1e-15,rtol=1e-15)
        X=k(u);E=sum(np.sqrt(m*m+v*v*X*X))
        T.append([len(v),min(v),max(v),P,M,u,E,c2,(E*E-M*M)/P**2,abs(sum(X)-P)])
run.save('mixture','case spin j delta threshold_sep tau h sum_h fraction',B)
run.save('slope','case spin exponent last_fraction exponent_j8to13',F)
run.save('singular','spin threshold_sep sigma_max sigma_min condition',A)
run.save('orbit','delta B4_error O4_difference',R)
run.save('threshold','n min_v max_v k M group_velocity energy predicted_v2 measured_v2 momentum_error',T)
run.check('mixture',run.metric('band_fit_error',max(abs(a[2]-(1 if a[0] in ('aligned','separated') else 2)) for a in F))<.002)
run.check('opposite',all(a[6]<=a[7]+1e-12 for a in B))
run.check('identifiability',min(a[3] for a in A)>0 and min(a[4] for a in A if a[1]<.0001)>1e4)
run.check('orbit',max(a[1] for a in R)<1e-14 and min(a[2] for a in R)>1e-7)
run.check('energy',max(t[-1] for t in T)<1e-8 and max(abs(t[7]-t[8]) for t in T if t[3]==.01)<1.e-5)
run.done()
