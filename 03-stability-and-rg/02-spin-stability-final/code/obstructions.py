"""Dyadic Gaussian ridges and the tangent ambiguity in a first derivative."""
from model import *
from numpy.polynomial.legendre import leggauss
run=Run('obstructions',61542)
V=np.array([2*I[i]+s*I[j] for i in range(4) for j in range(4) if i!=j for s in (-1,1)])
Ns=[4,8,16,32,64,128]
def ridge(y,N):
    # y in units of 1/sqrt(5)
    d=sum((y[i]*V[:,j]-y[j]*V[:,i])**2 for i,j in combinations(range(4),2))/25
    return np.exp(-y@y/5-d[:,None]*(4.**np.arange(1,N+1)-1)).mean()
def boxes(order):
    v,w=leggauss(order);b=2.**np.arange(-6,6)
    x=b[:,None]*(1.5+v/2);weight=np.sqrt(b[:,None])*w/2
    u=x.ravel()[:,None]+x.ravel()
    def integrate(K):
        return np.einsum('ij,ijab,ab->ia',weight,K.reshape(weight.shape*2),weight)
    return u,integrate
rows=[];spectra=[]
for N in Ns:
    g=ridge(V[1],N)-ridge(I[0]*np.sqrt(5.),N)
    for j,nn in enumerate([I[0],n]):
        a=np.round(np.sum(V*nn,axis=1)**2/5,12)
        w=1/np.sqrt(a[:,None]+(1-a[:,None])*4.**np.arange(1,N+1))
        val=[]
        for order in (12,18):
            u,integ=boxes(order)
            A=np.zeros_like(u);D=A.copy();F=A.copy()
            for group in np.unique(a):
                for sig in w[list(a).index(group)]:
                    G=(a==group).sum()*sig*np.exp(-.25*(u*sig)**2)/(48*N*np.sqrt(np.pi))
                    A+=G
                    D-=.5*sig**2*u*G
                    F+=(.25*sig**4*u*u-.5*sig**2)*G
            aff=integ(np.exp(-u)/2)
            # At k=0: A has an odd index, F only the electric projection.
            # The two charge spectra agree up to interchange of gamma_0 signs.
            A=integ(A);D=integ(D);F=integ(F)
            parts={'D':(2*aff+D,D),'W':(aff+D,), 'A':(-A,aff+A),'F':(aff+F,F*0)}
            vals=[]
            for tag,Hs in parts.items():
                ev=np.sort(np.hstack([np.linalg.eigvalsh(H) for H in Hs]))
                ev[ev==0.]=0.  # canonicalize only signed zeros in the exactly zero magnetic block
                vals.append([ev.min(),ev.max()])
                if order==18:
                    for m,a0 in enumerate(ev):spectra.append([tag,N,j,m,a0])
            val.append(np.array(vals))
        for i,tag in enumerate(parts):
            rows.append([tag,N,j,g,w.max(),abs(val[1][i,0]-val[0][i,0]),*val[1][i]])
run.save('ridge','model N normal gap widest quadrature_change min max',rows)
run.save('spectrum','model N normal index eigenvalue',spectra)
run.check('gap',abs(rows[-1][3]-np.exp(-1)/24)<.0004)
run.check('box_quadrature',run.metric('quadrature',max(x[5] for x in rows))<1e-12)
run.check('negative_witness',all(x[-2]<0 for x in rows))
# Orbit graph. Impose equivariance on transported edges only.
rr=[np.diag([-1,1,1,1])]+[I[[*range(j),j+1,j,*range(j+2,4)]].astype(int) for j in range(3)]
B={(1,1,1,1):np.array([1,-1,-1,1])}
for _ in range(16):
    for key,v in list(B.items()):
        for T in rr:
            w=tuple(T.dot(key))
            if w!=key:
                if w in B:assert np.all(B[w]==T.dot(v))
                B[w]=T.dot(v)
assert len(B)==16
U=np.array(list(B.keys()))/2;V=np.array(list(B.values()))/2
run.save('orbit','u0 u1 u2 u3 v0 v1 v2 v3',np.c_[U,V])
run.check('odd',all(np.array_equal(B[tuple(-np.array(k))],-v) for k,v in B.items()))
L=mm(V.T,U)/16
run.say('orbit derivative',L)
run.check('jet',np.array_equal(8*L,np.array([[-1,0,0,0],[0,-1,-1,-1],[0,0,0,-2],[0,0,0,2]])))
# Test h on one unit exponential on a fixed edge using the exact Gaussian integral.
def defect(x):return np.linalg.norm(x,2)
rows=[]
for N in [2,4,8,12,16,20,24,30]:
    for beta in [0.,1.,2.]:
        rho=1 if not beta else 2.**(-N)
        amp=rho**(1+beta)
        widths=rho*2.**np.arange(N)
        j0=2;nn=directions()['fin'][j0];T=rr[j0]
        k=rho*np.array([1.,.5,.5,-.7])
        # This tangent obeys k[1]=k[2]. Only the fixed vertices contribute to K.
        assert abs(k@nn)<1e-14
        y=U.dot(k)/rho
        vec=np.sum((V-V.dot(T.T))*(y*np.exp(-y*y)*(abs(U.dot(nn))<1e-10))[:,None],axis=0)/16
        # rank-one Rayleigh quotient for f=sqrt(2*rho) exp(-rho*t)
        b=sum(np.exp(-(k@k)/s**2)*s/rho/np.sqrt(np.pi)*
              quad(lambda a:a*np.exp(-a-.25*(s/rho)**2*a*a),0,min(60.,20*rho/s),epsabs=1e-24)[0] for s in widths)
        H=.5*norm(vec)*amp*b/N
        # Separate difference check of the reflection symbol at q=0.
        def J(p):
            f=U.dot(p)/rho
            return V.T.dot(f*np.exp(-f*f))/16
        ref=norm(J(k)-T.dot(J(k)))
        J0=I+(amp/rho)*L
        met=(amp/rho)*(L.T+L+(amp/rho)*mm(L.T,L))
        ir=defect(met-np.trace(met)*I/4)
        rows.append([N,beta,rho,amp,amp/N,H,H*N/amp,ir,ir*rho/amp,abs(ref-norm(vec))])
run.save('uv','N beta rho amp h_scale h_test test_ratio metric metric_ratio orbit_error',rows)
run.check('edge_response',min(row[6] for row in rows)>1e-5 and max(r[-1] for r in rows)<1e-12)
run.check('ir_counterexample',min(row[7] for row in rows if row[1]==0)>.1)
run.done()
