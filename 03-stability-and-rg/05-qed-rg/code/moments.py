"""Analytic transverse Laguerre moments at z=1, with high precision in the scalar compression."""
import mpmath as mp
def moments(r0,y0,N,prec):
    mp.mp.dps=prec
    r=mp.mpf(str(r0));y=mp.mpf(str(y0))
    A=(1+1/r)/2;B=(1+r)/2;b=(r-1)/(r+1);a=2*y/(3*r)
    M=2*N-1
    nmax=0 if not b else int(mp.ceil((prec+8)/(-2*mp.log10(abs(b)))))
    f=lambda m: (-1)**m/mp.mpf(abs(m)) if m else 2*mp.log(2)
    R=[mp.mpf('0.5'),mp.mpf('0.25')]+[mp.mpf(0)]*(M+2*nmax-1)
    L=[(2*f(m)+f(m-1)+f(m+1))/4 for m in range(len(R))]
    g=mp.gamma(3-2*a)/(2**(2-2*a)*mp.gamma(2-a)**2)
    P=[g]
    for i in range(1,M+1):P.append(P[-1]*(2-a-i)/(1-a+i))
    X=[P[m]-R[m]-a*L[m] for m in range(M+1)]
    def update(x):return [(2*x[m]-x[abs(m-2)]-x[m+2])/4 for m in range(len(x)-2)]
    coef=lambda j:(-1)**j*(2*j+1)
    for h in range(nmax+1):
        j=2*h
        c=coef(j)
        d=-mp.fsum(mp.mpf(coef(j-k))/k for k in range(1,j+1))
        a1=b**j*(1/A+a*B/A**2*(c*mp.log(B)+d))
        a2=b**j*c*a*B/A**2
        for m in range(1,M+1):X[m]+=a1*R[m]+a2*L[m]
        R,L=update(R),update(L)
    return X,nmax
def witness(X,N):
    # normalized Rayleigh quotients of successive Schur complement vectors
    V=[];D=[];best=mp.inf;idx=0
    for i in range(N):
        v=[mp.mpf(0)]*i+[mp.mpf(1)]
        for j,w in enumerate(V):
            t=mp.fdot(w,X[i+1:i+j+2])/D[j]
            for k in range(j+1):v[k]-=t*w[k]
        d=mp.fdot(v,X[i+1:2*i+2])
        rho=d/mp.fdot(v,v)
        if d==0:break
        if rho<best:best=rho;idx=i+1
        D.append(d);V.append(v)
    return idx,best

