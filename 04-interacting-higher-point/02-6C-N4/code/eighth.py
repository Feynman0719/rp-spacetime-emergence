"""Eight-derivative candidate with a genuine probability law and a long KL tail.
Second cumulant is exactly isotropic. Three angles extract the exact highest harmonic.
"""
from radial import *
R=Run('N4-eighth',614412)
F=Field(nm=10,nr=6144)
b=.25
m0=F.g[0]
# Field: independent symmetric signed shot noise in four channels with filters
# partial_i^2 (-Delta+1)^(-2) plus Gaussian remainder. x^2/(1+x)^3 <=4/27.
R.check('valid_covariance',b*4/27<1)
def tests(u,n):
    # Algebraic lambda density .4/(lambda-3)^2; use scaled Bessel functions.
    from scipy.special import ive,kve
    r,t=mesh([0,.36,.57,.67,.7],64)
    m,q=mesh([2.,2.1,2.3,2.7,4.,7.,12.,20.,35.,58.,95.,160.,300.,550.,1100.,1800.],n)
    x=m[:,None]*r
    a=4*pi*pi/m*np.einsum('ij,j->i',ive(1,x)*np.exp(x-.7*m[:,None]),t*r*r*bump(r,.7)[0])
    v=.4*2*m*q/(m*m-3)**2*a*a*m*kve(1,m*u)/(4*pi*pi*u)*np.exp(-m*(u-1.4))
    return np.array([np.sum(v*(1-m*m)**d) for d in (4,3,2)])
def parts(fld,r,raw):
    f=bump(r,b0)[0]
    if raw:
        # f''-f'/r = f*(4r^2/b^4)*(a^4-2a^3), a=(1-u)^(-1).
        h=np.zeros_like(r)
        ok=r<b0
        h[ok]=1/(1-(r[ok]/b0)**2)
        return -2*f*h**2/b0**2,4*f*(h**4-2*h**3)/b0**4
    v=fld.pot(r,False)[1];p=fld.pot(r)[1]/r
    return p,(v-f-4*p)/(r*r)
# angular average of [a+b*(t n_i+v s_i)^2]^2 [c+d*((t-R)n_i+v s_i)^2]^2.
# For fixed n, s_i=sqrt(1-n_i^2)*z, z uniform on [-1,1] in the three tangential coordinates.
def angles(t,v,W,U,p,q):
    A,B=p;C,D=q
    X=(A**2,2*A*B,B**2)
    Y=(C**2,2*C*D,D**2)
    coeff=np.zeros(5)
    for i,j in product([0,1,2],repeat=2):
        xv=W*X[i]*Y[j]
        for k,l in product(range(2*i+1),range(2*j+1)):
            if (k+l)%2:continue
            a=(k+l)//2
            w=np.sum(xv*(t**(2*i-k))*((t-U)**(2*j-l))*(v**(2*a)))
            for g in range(a+1):
                coeff[i+j-a+g]+=w*comb(2*i,k)*comb(2*j,l)*comb(a,g)*(-1)**g/(2*a+1)
    return coeff
def value(coeff,V):
    return sum(np.polynomial.polynomial.polyval(t,coeff) for t in (np.cos(V)**2,np.sin(V)**2,0.,0.))
def calc(U,n):
    t,v,w=geometry(U,.7,n)
    x,y=np.hypot(t,v),np.hypot(t-U,v)
    p=parts(F,x,True);q=parts(F,x,False);h=parts(F,y,False)
    cross=angles(t,v,w,U,p,h)
    diag=2*angles(t,v,w,U,q,h)
    return cross,diag
def explicit(U,n):
    # independent spherical polar integration of the compact support side with 5-node z rule
    r,q=mesh([0,.3,.49,.61,.661,.7],n)
    s,g=roots_chebyu(96)
    z,w=roots_legendre(5)
    t=r[:,None]*s;v=r[:,None]*np.sqrt(1-s**2)
    p=np.hypot(t,v);l=np.hypot(t-U,v)
    c,d=parts(F,p,True)
    a=m0*Gp(1,l)/l;b=(m0*G(1,l)-4*a)/l**2
    V=np.array([0.,pi/8,pi/4])
    H=np.zeros(3)
    for j,angle in enumerate(V):
        for h in [np.cos(angle),np.sin(angle),0.,0.]:
            for l0,wt in zip(z,w):
                y=v*l0*np.sqrt(max(0.,1-h*h))
                C=c+d*(h*t+y)**2;D=a+b*(h*(t-U)+y)**2
                H[j]+=2*pi*wt*np.sum((q*r**3)[:,None]*g*(C*D)**2)
    return H
# Leading eighth harmonic at large distance from a strictly positive radial coefficient.
r,q=mesh([0,.46,.57,.64,.68,.7],84)
A,B=parts(F,r,True)
# For a function L(p^2)=int exp(p.x) B(x)^2 dx, 4 derivatives have coefficient
# 16 p_i^4 L''''(p^2); p=2n. d^4/ds^4 (I_1(r sqrt(s))/(r sqrt(s)))=(r^2/2)^4 I5(z)/z^5.
lead=256*4*pi*pi*np.sum(q*r**3*B**2*(r*r/2)**4*iv(5,2*r)/(2*r)**5)
R.check("leader_sign",R.metric("asymptotic_tensor",lead)>0)
T=[];points=[];sign=[];fit=[];angles0=np.array([0.,pi/8,pi/4])
for dist in [1.5,2.,3.,4.,6.,8.,12.,20.,30.,50.,80.]:
    h,j=calc(dist,34);l,o=calc(dist,24)
    K=tests(dist,48);J=tests(dist,28)
    y=value(h,angles0);w=value(j,angles0);z=explicit(dist,72)
    c8=(y[0]+y[2]-2*y[1])/8;d8=(w[0]+w[2]-2*w[1])/8
    # n0^8+n1^8 has cos(8 theta) coefficient 1/64, complex coefficient 1/128.
    test=lead*(m0*G(1,dist))**2
    T.append([dist,h[4],c8,d8,-c8*c8,h[4]/test,128*c8/h[4],np.max(abs(z/y-1)),
              np.max(abs(value(l,angles0)/y-1)),np.max(abs(value(o,angles0)/w-1)),np.max(abs(K/J-1))])
    for p in (0,2):
        for k in [.02,.0002,1e-6,1e-12,0.]:
            u=2*K[0]**2;v=2*K[1]**2+k*y[p];a=2*K[2]**2+k*w[p]
            v0=np.linalg.eigvalsh([[u,v],[v,a]])[0]
            sign.append([dist,p//2,k,u,v,a,v0,(2*np.log(abs(v))-np.log(u)-np.log(a))/np.log(10)])
        points.append([dist,p//2,K[0],K[1],K[2],y[p],w[p]])
    if dist in [1.5,2.,4.,20.]:
        for angle in np.arange(32)*pi/16:
            fit.append([dist,angle,value(h,angle),value(j,angle)])
R.save('harmonic','distance eighth_tensor QXY8 QYY8 det8 scaled complex_factor polar_err cross_err self_err mass_err',T)
R.save('gram','distance normal k QXX QXY QYY min log10ratio',sign)
R.save('components','distance normal linearXX linearXY linearYY transfer self',points)
R.save('angle_scan','distance theta XY YY',fit)
R.check('high_harmonic_negative',all(t[4]<0 and t[1]>0 for t in T))
R.check('phase_factor',R.metric('factor_err',max(abs(t[6]-1) for t in T))<1e-6)
R.check('angular_cross',R.metric('independent_polar',max(t[7] for t in T))<5e-7)
R.check('quadrature_refine',R.metric('refinement',max(max(t[8:]) for t in T))<1e-4)
R.check('asymptote',abs(T[-1][5]-1)<.5)
R.check('free_control',max(t[-1] for t in sign if not t[2])<0)
R.check('eventual_violation',all(t[-1]>0 for t in sign if t[0]>=30 and t[2]))
R.done()

