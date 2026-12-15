"""Counterexample stability for smooth positive-time tests in 3+1 dimensions.
Momentum wave functions are compact C-infinity. Time integrals are L1 normalized,
the square of each tangent amplitude has unit mass with respect to d^3k/(2 pi)^3."""
from bench import *
from scipy.special import roots_legendre
from scipy.linalg import eigh
from fermion import control_models,pencil,residue
e=np.eye(4)
def nodes(order):
    z,a=roots_legendre(order)
    bump=np.exp(-1/(1-z*z))
    w=a*bump; v=w*bump
    return z,w/w.sum(),v/v.sum()
def grid(order,half):
    z,a,b=nodes(order)
    X,Y,Z=np.meshgrid(half*z,half*z,half*z,indexing='ij')
    w=np.einsum('i,j,k->ijk',b,b,b)
    return X.ravel(),Y.ravel(),Z.ravel(),w.ravel()
def laplace(s,t,h,order):
    z,w,_=nodes(order)
    return sum(y*np.exp(-s*(t+h*x)) for x,y in zip(z,w))
def scalar(run):
    a=np.sqrt(2.);ts=np.array([.23,.89])
    rows=[]
    def f(u,x):
        return np.exp(-a*u)*(np.cos(x*u)+a*u*np.sinc(x*u/np.pi))/(a*(x**2+a*a))
    t=ts[:,None]+ts[None,:]
    v=eigh(f(t,0))[1][:,0]
    for h in [.08,.02,.005]:
        for order in [12,24,48]:
            z,w,b=nodes(order)
            X=h*z
            transverse=(b@(1/(1+X*X)))**2
            U=t[:,:,None,None]+X[None,None,:,None]+X[None,None,None,:]
            M=transverse*sum(c*np.einsum('ijab,a,b->ij',f(U,x),w,w) for x,c in zip(X,b))
            rows.append((h,order,*ts,*v,v@M@v))
    run.save('M_permutation','width order t1 t2 v1 v2 Q',rows)
    run.check('permutation_bumps',max(x[-1] for x in rows)<-.001)
def cubic(run):
    m,L=1.,3.
    A=L**2/(L**2-m**2)
    ts=np.array([.1,.9]); t=ts[:,None]+ts[None,:]
    H=A*(np.exp(-t*m)-(1+m/L)*np.exp(-t*L)/2)
    v=eigh(H)[1][:,0]; rows=[]
    for h in [.08,.02,.005]:
        for order in [10,16,24,36]:
            x,y,z,w=grid(order,h)
            val=0
            for mass,sgn in [(m,1),(L,-1)]:
                E=np.sqrt(mass*mass+x*x+y*y+z*z)
                F=sum(r*laplace(E,a,h,order) for a,r in zip(ts,v))
                val+=sgn*A*np.sum(w*F**2*(1+m/E)/2)
            rows.append((h,order,*ts,*v,val))
    run.save('F_cubic','width order t1 t2 v1 v2 Q',rows)
    run.check('cubic_bumps',max(x[-1] for x in rows)<-.06)
def aniso(run):
    n=unit(e[0]-e[1]); t=unit(e[0]+e[1])
    rows=[]
    for mass in [0.,.3]:
        for h in [.1,.03,.01]:
            for order in [10,16,24,36]:
                x,y,z,w=grid(order,h); x+=1
                H=np.zeros(x.shape,complex)
                # b=t wedge e2. The tangent test eliminates q from the numerator.
                for i in range(4):
                    kval=t[i]*x+e[2,i]*y+e[3,i]*z
                    a=1+2*n[i]**2; shift=2*n[i]*kval/a
                    E=np.sqrt((mass**2+x*x+y*y+z*z+2*kval*kval)/a-shift**2)
                    num=x*x+y*y-(2./3)*(e[2,i]*x-t[i]*y)**2
                    H+=num*laplace(E-1j*shift,np.pi,h,order)**2/(2*a*E)
                val=np.sum(w*H)
                rows.append((mass,h,order,val.real,val.imag,np.max(H.real)))
    run.save('V_closed','mass width order Q_real Q_imag largest_node',rows)
    run.check('tilted_closed_smooth',max(x[3] for x in rows)<-.0008 and max(abs(x[4]) for x in rows)<2e-15)
def fourier(B,T,U,v,sigma):
    # No reality or hermiticity shortcuts. Both q signs and both complex parts.
    f=lambda q: np.vdot(v,U@np.linalg.solve(T+1j*q*B,v))
    def osc(fun,kind):
        return sum(unit*quad(lambda q:part(fun(q)),0,np.inf,weight=kind,wvar=.41,
                    limlst=400,epsabs=1e-11)[0] for unit,part in [(1.,np.real),(1j,np.imag)])
    return (sigma*osc(lambda q:f(q)+f(-q),'cos')+1j*osc(lambda q:f(q)-f(-q),'sin'))/(2*np.pi)
def tilted(run):
    n=unit(e[0]-e[1]);t=unit(e[0]+e[1]); rows=[]; direct=[]
    for name,C,M in control_models():
        B,T,U=pencil(C,M,n,t)
        A,D,_=residue(B,T,U,.41)
        def choose(G):
            v,V=eigh(herm((G-adj(G))/(2j)))
            j=np.argmax(abs(v))
            return abs(v[j]),V[:,j]
        (a,vp),(b,vn)=choose(A),choose(D)
        v,sigma,G=(vp,1,A) if a>b else (vn,-1,D)
        val=np.vdot(v,G@v)
        numeric=fourier(B,T,U,v,sigma)
        direct.append((name,sigma,val.real,val.imag,numeric.real,numeric.imag,abs(numeric-val)))
        for h in [.07,.025,.005]:
            for order in [8,12,20,28]:
                x,y,z,w=grid(order,h)
                k=(1+x[:,None])*t+y[:,None]*e[2]+z[:,None]*e[3]
                p=M+1j*np.einsum('bi,ijk->bjk',k,np.stack(C))
                b0=np.linalg.inv(B)
                J=np.einsum('ij,bjk->bik',b0,p)
                E,P=np.linalg.eig(J)
                lev=np.linalg.cond(P)
                proj=np.einsum('i,ij,bjk->bk',np.conj(v),U,P)
                coeff=np.einsum('bji,ik,k->bj',np.linalg.inv(P),b0,v)
                exp=np.where(sigma*E.real>0,laplace(sigma*E,.205,h,order)**2,0.)
                amp=np.sum(proj*exp*coeff,axis=1)
                zval=np.sum(w*amp)
                rows.append((name,sigma,h,order,zval.real,zval.imag,np.min(abs(E.real)),max(lev)))
    run.save('F_tilt_integral','field branch residue_real residue_imag integral_real integral_imag difference',direct)
    run.save('F_tilt','field branch width order real imaginary gap max_cond',rows)
    run.check('no_reality_shortcut',run.metric('tilted_complex_error',max(x[-1] for x in direct))<3e-11)
    run.check('smooth_nonreal_fermion_norm',min(abs(x[5]) for x in rows)>.015 and
              min(x[6] for x in rows)>.1 and max(x[-1] for x in rows)<1e6)
    run.check('refined_tilt',run.metric('tilted_delta20_28',
              max(abs(x[5]-y[5]) for x,y in zip(rows,rows[1:]) if x[3]==20))<1e-7)
def single_charge(run):
    # S_add(x)=i product_j b((x_j+c_j)/h) I. Its support is strictly in
    # every negative half-space. The additive norm at n=e0, k=0 is -i.
    # Normalize b(c)=exp(1-1/(1-c*c)), integral in space scaled to one.
    h=.2; c=np.array([4.,3.,2.,1.]);rows=[]
    for name,ns in directions().items():
        for j,n in enumerate(ns):
            rows.append((name,j,c@n-h*np.linalg.norm(n,1)))
    run.save('halfspace_support','group index negative_distance',rows)
    run.check('extra_propagator_invisible_in_one_charge',min(x[2] for x in rows)>.3)
    # One normal: Hermitian covariance and a strictly positive jump do not
    # force both charge forms. A rational counterexample is tested directly.
    f=lambda q:1/(1+1j*q)-.4/(-2+1j*q)
    rows=[]
    for u in [.1,.5,1.1,2.]:
        x=quad(lambda q:f(q).real,0,np.inf,weight='cos',wvar=u,epsabs=5e-12)[0]/np.pi
        y=quad(lambda q:f(q).imag,0,np.inf,weight='sin',wvar=u,epsabs=5e-12)[0]/np.pi
        rows.append((u,x-y,-x-y,np.exp(-u),-.4*np.exp(-2*u)))
    run.save('one_charge','u positive_time minus_negative_time exact_plus exact_minus',rows)
    run.check('jump_and_one_charge_insufficient',all(x[2]<0<x[1] and max(abs(x[1]-x[3]),abs(x[2]-x[4]))<1e-11 for x in rows))


if __name__=='__main__':
    run=Run('6C-packets',614005)
    for task in [scalar,cubic,aniso,tilted,single_charge]:task(run)
    run.done()

