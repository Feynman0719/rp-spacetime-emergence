"""B4-covariant nonlinear sources. A formal all-degree RP example is NOT a probability.
The T=0 rows drop the sixth cumulant but include all products of lower ones.
All tests are smooth radial balls, compactly supported in the open half-spaces.
"""
from radial import *
from scipy.special import jv,factorial2
from math import factorial
R=Run('N4-source',614427)
def units(n):
    z,e=roots_legendre(6)
    q=2*pi*np.arange(12)/12
    # Gram-Schmidt for tangent coordinates, Fourier x Legendre on S2
    T=np.linalg.svd(n[None,:])[2][1:]
    arr=[(T.T@[a,np.sqrt(1-a*a)*np.cos(v),np.sqrt(1-a*a)*np.sin(v)],w/24)
         for a,w in zip(z,e) for v in q]
    u,h=zip(*arr)
    return np.array(u),np.array(h)
def avg(n):
    # B4 reflection makes H(k+iE n) real. k=|k|u, E^2=k^2+lambda.
    u,w=units(n);c0=np.sum(n**4)
    z=np.sum(n**2*u**2,axis=1)
    coeff=np.array([np.zeros(len(z))+c0-.5,2*c0-6*z,c0-6*z+np.sum(u**4,axis=1)])
    sq=sum((q*np.convolve(v,v) for q,v in zip(w,coeff.T)))
    return coeff@w,sq
def II(m,r,j):
    return factorial2(2*j+1,exact=True)*(m/r)**(j+1)*kv(j+1,m*r)/(4*pi*pi)
def envelope(b,N):
    t,u=mesh([0,.60,.87,.95,1],N)
    t*=b;u*=b;f=bump(t,b)[0]
    def env(m,j,k):
        return (4*pi*pi/m**(j+1))*np.einsum('i,ji->j',t*t*(t/2)**j*u*f**k,iv(j+1,m[:,None]*t))
    return env
def transforms(scale,N=40,ratio=2.):
    r=ratio*scale; ff=envelope(.7*scale,N)
    x,W=mesh([0,1],N)
    m=np.sqrt(np.r_[1.,4+x]);w=np.r_[1.,W*w0]
    h=np.r_[0.,6*x*x-6*x+1]
    V=ff(m,0,1);U=ff(m,0,3)
    B=(w*V**2)@II(m,r,0)
    # d^2/dlambda^2, Rodrigues weight, avoid subtracting nearly equal leading terms
    def H(j):
        return ((-r/2)**j)*m**(5-j)*kv(5-j,r*m)/(4*pi**2*r)
    Y2=sum((2/(factorial(i)*factorial(j)*factorial(2-i-j)))*
            ff(m,i,1)*ff(m,j,3)*H(2-i-j) for i in range(3) for j in range(3-i))
    P=(w[1:]*.5*(x*(1-x))**2)@Y2[1:]
    P0=(w*h*V*U)@H(0)
    RR=(w*h*h*U**2)@np.array([m**(8-2*j)*II(m,r,j) for j in range(5)]).T
    return B,P,P0,RR
def variance(scale,N=70,qmax=800):
    # Fourier-Bessel integral, q dimensionless. Separate the powers of scale at q~0.
    a=scale
    q,w=mesh([0,a,3*a]+list(np.arange(4,qmax+1,4)),20)
    r,u=mesh([0,.45,.65,.7],N)
    weights=r*r*u*bump(r,.7)[0]
    F=np.concatenate([(4*pi*pi/z)*(np.einsum('ji,i->j',jv(1,z[:,None]*r),weights))
                            for z in np.array_split(q,20)])
    C=1/(q*q+a*a)+.4*np.log1p(a*a/(q*q+4*a*a))/a**2
    return a**6*np.sum(w*q**3*F**2*C)/(8*pi**2)
def G4(B,P,U,kap):
    A=np.zeros((4,4))
    A[0,0]=B
    A[1,1]=2*B**2
    A[0,2]=A[2,0]=6*kap*P
    A[1,3]=A[3,1]=48*B*kap*P
    A[2,2]=6*B**3+36*kap**2*U
    A[3,3]=24*B**4+576*kap**2*(B*U+P**2)
    return A
def gen(B,P,U,kap):
    # Use the finite generating series directly, without the closed formulas.
    from collections import defaultdict
    P0={(0,0):1.}
    for x,y,v in [(1,1,B),(1,3,kap*P),(3,1,kap*P),(3,3,kap**2*U)]:
        q=defaultdict(float)
        for (i,j),c in P0.items():
            for k in range(5):
                if max(i+x*k,j+y*k)>4:break
                q[i+x*k,j+y*k]+=c*v**k/factorial(k)
        P0=q
    return np.array([[P0[i,j]*factorial(i)*factorial(j) for i in range(1,5)] for j in range(1,5)])
def par(n):
    a,u=avg(n)
    return np.sum(n**4)-.5 if n[0]==1 else 0.,u
def corr(A):
    d=np.sqrt(np.diag(A))
    return A/np.outer(d,d)
def checkangles():
    rows=[]
    for j,n in enumerate(directions()['fin']):
        V,w=units(n)
        l,s=avg(n)
        for q,m in [(1.,1.),(0.,1.),(.3,4.5),(2.,2.),(4.,.6)]:
            p=q*V+1j*np.hypot(m,q)*n
            H=np.sum(p**4,axis=1)-.5*np.sum(p*p,axis=1)**2
            a=sum(x*q**(2*i)*m**(4-2*i) for i,x in enumerate(l))
            b=sum(x*q**(2*i)*m**(8-2*i) for i,x in enumerate(s))
            rows.append([j,q,m,a,b,float(abs(w@H-a)/(1+abs(a))),
                         float(abs(w@(H*H)-b)/(1+abs(b))),np.max(abs(H.imag))])
    R.save('sphere','normal q mass H H2 relerr1 relerr2 imag',rows)
    R.check('real_H4_and_square',np.max(np.array(rows)[:,5:])<2e-12)
    R.check('axis_leading_coefficient',abs(avg(directions()['fin'][0])[1][4]-(1+6/5+41/105))<1.e-12)
checkangles()
kernels=[];full=[];usual=[];errs=[]; threshold=[]
for l in [0,1,2,3,4,5,6,8,10,12,16]:
    a=2.**(-l)
    var=variance(a,110,800)
    low=variance(a,80,480)
    B,F,P0,W=transforms(a)
    b,f,_,w=transforms(a,64)
    errs.append([l,abs(var/low-1),abs(B/b-1),abs(F/f-1),max(abs(W/w-1)),abs(F/P0-1) if l<=4 else -1.])
    for j,n in enumerate(directions()['fin']):
        d,u=par(n)
        P=d*F;U=u@W
        kernels.append([l,j,a,var,B,P,U,P*P/(B*U)])
        if j==0:
            threshold.append([l,a,B*B/(np.sqrt(6)*P),(var-B)**2/(4*P),-(P/B**2)*48])
        for k in (0.,1e-24,1e-12,1e-6,.02,1.,100.,-1.,-1e-12):
            for h in [-1.,1.]:
                v2=2*(var+h*B)
                m4=3*v2*v2+48*h*k*P
                usual.append([l,j,k,h,v2,m4,m4/v2**2])
            for complete in (0,1):
                A=G4(B,P,complete*U,k)
                E=gen(B,P,complete*U,k)
                s=np.sqrt(np.diag(A))
                diff=np.max(abs((A-E)/np.maximum(np.outer(s,s),abs(E))))
                M=corr(A)
                for m in [2,3,4]:
                    ev=np.linalg.eigvalsh(M[:m,:m])
                    full.append([l,j,k,complete,m,ev[0],ev[-1],M[0,2],M[1,3],diff])
R.save('kernel','level normal scale a B P U corr2',kernels)
R.save('ordinary','level normal k sign variance moment4 ratio',usual)
R.save('gram','level normal k complete degree min max corr13 corr24 err',full)
R.save('bounds','level scale rp_critical prob_critical_neg signed_coefficient',threshold)
R.save('converge','level var B P U direct',errs)
R.check('variance_refined',R.metric('variance_change',max(x[1] for x in errs))<2e-8)
R.check('independent_kernel_mesh',R.metric('kernel_refine',np.max(np.asarray(errs)[:,2:5]))<2e-10)
R.check('balanced_weight_by_parts',R.metric('direct',max(x[5] for x in errs))<5.e-7)
R.check('kernel_psd',all(v[3]>v[4]>0 and v[6]>0 and 0<=v[7]<1 for v in kernels))
R.check('eigen_formula',R.metric('eigen_error',max(abs((1-row[5])-max([0]+([abs(row[7])] if row[4]>2 else [])+([abs(row[8])] if row[4]==4 else [])))/(1+abs(row[5])) for row in full))<2.e-14)
R.check('gram_formula',R.metric('coefficient_error',max(row[-1] for row in full))<3.e-14)
R.check('complete_rp',R.metric('min_full',min(row[5] for row in full if row[3]))>0)
R.check('incomplete_rp_fails',min(row[5] for row in full if not row[3])<-1)
R.check('ordinary_order4_fails',all(min(row[5] for row in usual if row[2]==k)<0 for k in set(row[2] for row in usual)-{0.}))
R.check('gaussian_control',all(abs(row[6]-3.)<1.e-13 for row in usual if row[2]==0.))
R.check('quartic_ratio_limit',abs(threshold[-1][3]/threshold[-2][3]*2**24-1)<2.e-5)
R.done()
