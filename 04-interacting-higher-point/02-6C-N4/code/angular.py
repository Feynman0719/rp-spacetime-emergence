"""Cayley/Laguerre time Hankel compression and hidden angular modes.
This suite concerns exterior two-cluster data only. It is not a four-point completion.
"""
from radial import *
from scipy.special import eval_genlaguerre,eval_laguerre
R=Run('N4-angular',614405)
eta=.2
def sep(x):
    return np.maximum(x,0)
def tent(x,kind):
    if kind==0:return sep(1-abs(x))
    t=np.sqrt(2)*abs(x)
    return np.sqrt(2)*(sep(2-t)**3-4*sep(1-t)**3)/6
def knots(kind,S):
    return [0.]+[d-S for d in ([1.] if kind==0 else [1/np.sqrt(2),np.sqrt(2)]) if d>S]
def single_L(s,N,j):
    # Laplace transform of h_j, the signed Laguerre convention
    return np.sqrt(2)*((1-s)/(1+s))**j/(1+s)
def base(S,n,N=80):
    l,w=mesh([4.,5.],N)
    E=np.sqrt(np.r_[1,l]);U=np.r_[1,w*.4]
    v=np.stack([single_L(E,n,j) for j in range(n)])
    return np.einsum('ij,kj,j->ik',v,v,U*np.exp(-S*E)/(2*E))
def hankel(S,n,kind,N=60):
    b=knots(kind,S)
    if len(b)==1:return np.zeros((n,n))
    t,w=mesh(b,N)
    z=2*w*t*np.exp(-t)*tent(t+S,kind)
    row=np.array([(-1)**i*np.sum(z*eval_genlaguerre(i,1,2*t))/(i+1) for i in range(2*n-1)])
    return row[np.add.outer(np.arange(n),np.arange(n))]
def checkH(S,n,kind,N=33):
    b=knots(kind,S)
    if len(b)==1:return np.zeros((n,n))
    x,wx=mesh([0,1],N);t,w=mesh(b,N)
    A=t[:,None]*x;B=t[:,None]*(1-x)
    z=2*w*t*np.exp(-t)*tent(t+S,kind)
    def basis(t):return np.stack([(-1)**j*eval_laguerre(j,2*t) for j in range(n)])
    return np.einsum('ijk,ljk,k,j->il',basis(A),basis(B),wx,z)
def spectral_check(n,N):
    # Unshifted KL Cayley Fourier coefficients. Independent analytic log and trapezoid.
    x=(np.arange(N)+.5)*2*pi/N
    q=np.tan(x/2);ff=1/(q*q+1)+w0*np.log1p(1/(4+q*q))
    z=np.array([np.mean(ff*np.cos((i+1)*x)) for i in range(2*n-1)])
    return z[np.add.outer(np.arange(n),np.arange(n))]
r=[];v=[];mat=[];ctrl=[];res=[]
for j in (0,1):
    for S in (0.,.25,.5,.7,.9,1.,1.2,1.4,1.5,2.,3.):
        n=16;G=base(S,n);T=hankel(S,n,j)
        ctrl.append([j,S,n,np.max(abs(T-checkH(S,n,j))),np.max(abs(G-spectral_check(n,2048))) if not S else 'NA'])
        for i in [2,3,4,6,8,12,16]:
            E=G[:i,:i];X=T[:i,:i]
            A=E+eta*X
            s,V=np.linalg.eigh(A)
            r.append([j,S,i,s[0],np.linalg.eigvalsh(E)[0],np.linalg.norm(eta*X),s[-1]])
            if i==8 and S in (0.,2.):
                for p in range(i):
                    v.append([j,S,p,V[p,0]])
                    for q in range(p+1):mat.append([j,S,p,q,E[p,q],X[p,q],A[p,q]])
R.save('laguerre','normal shift size candidate_min base_min correction_norm candidate_max',r)
R.save('min_vector','normal shift j component',v)
R.save('hankel','normal shift i j free bump sum',mat)
R.save('independent','normal shift size convolution_err cayley_err',ctrl)
R.check('Laguerre_convolution',R.metric('convolution_error',max(t[3] for t in ctrl))<1.e-11)
R.check('Cayley_coefficients',R.metric('KL_error',max(t[4] for t in ctrl if not t[1]))<2.e-14)
R.check('exterior_identity',all((t[5]==0 and t[3]>-1e-14) for t in r if t[1]>=2.))
R.check('inner_failure',max(t[3] for t in r if t[1]==0 and t[2]>=4)<-1.e-10)
# Fourier-space rotation in (p_0,p_1), p2=p3=0. 
x=np.arange(4096)*2*pi/4096
def angvals(u):
    b=1/(u*u+1)+w0*np.log1p(1/(4+u*u))
    return b+eta*(np.sinc(u*np.cos(x)/(2*pi))*np.sinc(u*np.sin(x)/(2*pi)))**2
ah=[];a0=[]
for u in np.linspace(0,24,121):
    y=angvals(u)
    for j in [0,1,2,3,4,6,8,12,16]:
        v=np.mean(y*np.exp(-1j*j*x))
        ah.append([u,j,v.real,v.imag,abs(v)])
    a0.append([u,y[0],y[len(x)//8],max(y)-min(y),np.mean(y*np.cos(4*x))])
R.save('modes','radius mode re im abs',ah)
R.save('angles','radius axis diagonal span fourth',a0)
R.check('angular_selection',max(t[-1] for t in ah if t[1]%4)<2e-15)
R.check('angular_four_survives',R.metric('max_abs_four',max(abs(t[-1]) for t in a0))>.001)
# Compare exterior tail with naive extension of the shifted spectral measure.
aa=[]
for lam in (0.,.25,.5,1.,2.,4.,8.,12.,20.):
    aa.append([lam,np.exp(-2*lam),np.exp(2*lam),np.exp(2*lam)*1.e-10])
R.save('shift','energy damping inverse gain_for_1e_10',aa)
for row in r:
    if row[2]==8 and row[1] in (0.,2.):R.say('class shift n min base diff max',*row)
R.done()
