"""Light pole stress tests and isotropic quadratic traces."""
from model import *
from scipy.integrate import quad
run=Run('infrared',61543)
# Light term at its own scale, with reference unperturbed scales factored out.
A=np.diag([1.,4,4,4])
def probe(kind):
    pts=1024
    th=(np.arange(pts)+.5)*2*np.pi/pts
    q=np.tan(th/2)
    if kind=='D':
        p=q[:,None]*n
        y=mv(np.diag([1,2.,2,2]),p)
        C=-1j*lin(y,G)/lift(1+dot(y,y))
    else:
        p=q[:,None]*n+t
        C=sym(kind,p,1.)
    X=mm(exch(kind,n),C)
    ids=(1 if kind!='D' else -1)*np.arange(16)
    a=np.fft.fft(X,axis=0)[ids]*lift(np.exp(-1j*np.pi*ids/pts))/pts
    return dh(hankel(a,8))
def finite(kind,r,beta):
    # Extract coefficients at 85 decimals using the actual full symbols
    with mp.workdps(85):
        r=mp.mpf(r);b=mp.mpf(beta);z=mp.mpf('1e-20')
        def coeff(j):
            l=mp.mpf(1 if j==0 else 2)
            if kind=='D':
                return (1/(1+z*z)+8/(4+z*z))/3+r**b*l/(1+l*l*z*z/r**2)
            y=z*z/r**2
            if kind=='A':
                # choose any polarization e orthogonal to p in a fixed spatial direction
                return (1/(1+z*z)-1+r**(2+b)*(1/(4*(1+l*l*y))-mp.mpf(1)/4))/z**2
            # F_j2 j2 along e_j (j=0,1)
            return 1/(1+z*z)+r**b/(4*(1+l*l*y))
        if kind=='F':
            # Difference of F_{01,01} along e1 (D00) and e0 (D11)
            one=1/(1+z*z)+r**b/(1+4*(z/r)**2)
            return one-coeff(0)
        return abs(coeff(1)-coeff(0))
rows=[];fits=[]
for tag in ('D','A','F'):
    d0,h0=probe(tag)
    run.say(tag,'light-only compression at unit scale',d0,h0)
    order=1 if tag=='D' else 2
    for beta in [.5,1.,1.5,2.]:
        sub=[]
        for j in range(2,15):
            r=2.**(-j)
            amp=r**(order+beta)
            ex=r**beta*(1 if tag=='D' else .75)
            with mp.workdps(85):
                f0=finite(tag,r,beta)
                er=float(abs(f0-mp.mpf(r)**beta*(1 if tag=='D' else mp.mpf(3)/4)))
                fd=float(f0)
            sub.append([amp*h0,fd])
            rows.append([tag,beta,r,amp,amp*h0,fd,ex,er])
        gamma=np.polyfit(*np.log(np.array(sub)).T,1)[0]
        fits.append([tag,beta,beta/(beta+order),gamma,abs(gamma-beta/(beta+order))])
run.save("light","tag beta rho weight h_probe gap expected error",rows)
run.save("fits","tag beta gamma slope error",fits)
run.check('powers',max(x[-1] for x in fits)<1e-12)
run.check('jet',max(x[-1] for x in rows)<1e-25 and min(x[4] for x in rows)>0)
# Compare h of the full sum on the signal's rescaled Laguerre basis
rows=[]
for tag in ['D','A','F']:
    H=probe(tag)[1]
    for r in [.25,.125,.0625,.03125]:
        q=np.arange(1024);p=np.pi*(q+.5)/1024
        P=np.tan(p)[:,None]*n+(0 if tag=='D' else t)
        a=r**(3 if tag=='D' else 4)
        if tag=='D':
            baseline=(sym('D',P*r,0)-8*da(sym('D',P*r/2,0))/2)/3
            # negative mass term with numerator -2 - i gamma(p)
            Y=mv(np.diag([1,2.,2,2]),P)
            full=baseline-a*1j*lin(Y,G)/lift(1+dot(Y,Y))
        else:full=sym(tag,P*r,0)+a*sym(tag,P,1)
        m=mm(exch(tag,n),full)
        ids=(-1 if tag=='D' else 1)*np.arange(16)
        ff=np.fft.fft(m,axis=0)[ids]*lift(np.exp(-1j*np.pi*ids/1024))/1024
        h=dh(hankel(ff,8))[1]
        rows.append([tag,r,h,a*H,abs(h-a*H)])
run.save('full','tag rho full_h scaled_h error',rows)
run.check('sum_fft',run.metric("full_h_error",max(x[-1] for x in rows))<1e-13)
# 3 radii of an exponential probe, independent real-axis integrals at k=0.
def psi(y):return 2*y/np.pi*(1/(1+y*y)**2-1.6/(4+y*y)**2+.6/(9+y*y)**2)
rows=[]
for a in [.1,.05,.02,.01,.005,.002,.001]:
    y=2*quad(lambda q:psi(q)*q/(1+2.5*a*a*q*q),0,np.inf,epsabs=1.e-12,epsrel=1e-12)[0]
    # A scalar odd term appears after tracing J times the bosonic skew.
    z=2*quad(lambda q:psi(q)*q/(1+2*a*a*(1+q*q)),0,np.inf,epsabs=1.e-12,epsrel=1e-12)[0]
    rows.append([a,y,z,abs(.4-y),abs(.4-z)])
run.save("probe","rho linear quadratic err1 err2",rows)
run.check('first_moment',max(rows[-1][-2:])<1e-5)
# Pure B4 covariant, non-O4 quadratic terms, even after removing trace
def diagjet(kind,p):
    return np.diag(p**2 if kind=='A' else [p[i]**2+p[j]**2 for i,j in pairs])/(1+p@p)**2
def res(kind,T,p):
    J=T if kind=='A' else exterior(T)
    return norm(diagjet(kind,T.dot(p))-mm(J,diagjet(kind,p),J.T))
rows=[]
for tag in ['A','F']:
    Q=I.copy()
    Q[:2,:2]=np.array([[1,-1],[1,1]])/np.sqrt(2.)
    for j in range(24):
        p=run.rng.normal(size=4)
        a=max(res(tag,refl(w),p) for w in directions()['fin'])
        b=res(tag,Q,p)
        rows.append([tag,j,a,b])
run.save('finite_group','tag id simple rotation',rows)
run.check('finite_symmetry',max(x[2] for x in rows)<1e-13 and min(x[-1] for x in rows)>1e-6)
# Random positive forms: test four simple normals and recover the metric and Clifford form
rows=[]
for j in range(90):
    X=run.rng.normal(size=(4,4)); A=I+.12*mm(X,X.T)
    a=np.linalg.eigvalsh(A)
    e=A-np.trace(A)*I/4
    bs=[];tau=[];resid=[]
    for w in directions()['fin']:
        t=mv(A,w);b=t-w*(w@t)
        bs.append(norm(b));tau.append(np.sqrt(max(0.,b@np.linalg.solve(A,b)/(w@t))))
        resid.append(norm(mm(refl(w),A,refl(w))-A))
    L=np.linalg.cholesky(A).T
    C=lin(L.T,G)
    err0=max(norm(mm(C[x],C[y])+mm(C[y],C[x])-2*A[x,y]*I) for x in range(4) for y in range(4))
    rows.append([j,np.linalg.norm(e,2),32*max(bs),32*max(tau)*a[-1],err0,max(resid)])
run.save('metric','id anisotropy bound_b bound_tau clif_error residual',rows)
run.check('metric',all(x[1]<=min(x[2:4]) and x[4]<1e-12 for x in rows))
run.done()
