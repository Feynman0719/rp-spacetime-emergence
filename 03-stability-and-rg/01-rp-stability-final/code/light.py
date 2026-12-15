"""A small-residue light pole: compare norm, rotation error and infrared Hessian."""
from bench import *
from scipy.optimize import minimize_scalar
R=Run('light',614244)
# A=diag(1,4,4,4), speed 2 at 45 degrees
a=2.5;S=4/a;b=1.5
def d(u):
    y=(.75**2)*u
    return (1-u)*y/(8*(1+np.sqrt(1+y+y*y)))
def h(u):
    y=(.75**2)*u
    return (1-u)*np.sqrt(y)*(1+np.sqrt(2+y))/(8*(1+y))
def opt(f):
    u=minimize_scalar(lambda t:-f(t),bounds=(0,1),method='bounded',options={'xatol':1.e-14}).x
    return u,f(u)
ud,D=opt(d);uh,H=opt(h)
R.say('anisotropic pole',ud,D,uh,H)
def compression(lam,u):
    # 3 normalized functions: light cosine and sine, heavy exponential.
    k=np.sqrt(lam*u/(1-u)/S)
    w=np.sqrt((lam+S*k*k)/a);W=np.sqrt(1+k*k)
    alpha=b*k/a;x=alpha/w
    G=np.eye(3)
    G[:2,:2]=np.array([[2+x*x,x],[x,x*x]])/(2*(1+x*x))
    G[2,:2]=G[:2,2]=2*np.sqrt(w*W)*np.array([w+W,alpha])/((w+W)**2+alpha**2)
    # Project away the heavy pole. This yields a lower bound at fixed u.
    Gp=G[:2,:2]-np.outer(G[2,:2],G[2,:2])
    z=(1-u)/4
    disc=(Gp[0,0]-Gp[1,1])**2+4*np.linalg.det(Gp)
    lower=2*z*np.linalg.det(Gp)/(np.sqrt(disc)+Gp[0,0]-Gp[1,1])
    # The exact three-function compression, order light first and heavy last
    # in the representation. Scale H by 1/lam before computing eigenvalues.
    T=np.linalg.cholesky(G[::-1,::-1])[::-1,:]
    M=np.einsum("ij,i,ik->jk",T,[z,-z,(1-lam)/(4*W**2*lam)],T)
    est=-np.linalg.eigvalsh(M)[0]
    return lower,est,abs(1-Gp[0,0]-Gp[1,1])
rows=[]
for lam in np.geomspace(.2,1e-10,25):
    v,w,lost=compression(lam,ud)
    gap=.5*(1/(2-lam)-1/(5-lam))
    # Euclidean inverse covariance curvature from high precision finite differences
    with mp.workdps(60):
        l=mp.mpf(lam);t=mp.mpf('1e-17')
        def A(q):
            c=(1-l)/(1+t*t)+l*l/(l+q*t*t)
            return float((1/c-1)/t**2)
        g=.5*(1/A(1)-1/A(4))
    rows.append([lam,lam*H,lam*D,v,w,D,lost,lam/3,gap,g,abs(gap-g)])
R.save('light','lambda h d_upper scaled_d_lower scaled_d_fixed scaled_d_upper projection_loss rotation_gap ir_gap finite_diff error',rows)
R.check('bracket',all(0<r[3]<=r[4]+1.e-13<=D+2.e-13 for r in rows))
R.check('small_mass', abs(rows[-1][3]/D-1)<1.e-4 and rows[-1][8]>.149)
R.check('infrared_hessian',R.metric('max_fd_error',max(x[-1] for x in rows))<1.e-13)
R.done()
