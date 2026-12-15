"""Large-distance and gap competition, with and without a genuine sixth cumulant."""
from radial import *
from scipy.optimize import brentq
R=Run('N4-distance',614401)
F=Field(nm=44,nr=6144)
R.check('Bessel_normalization',R.metric('form_error',F.res)<2.e-12)
R.metric('unit_form',F.g[0])
R.metric('variance_Y',F.u0[1,1])
R.metric('variance_X',F.u0[0,0])
def sector(C,T,law=1,k=k0):
    B=C[1,1]
    return np.array([6*B**3,9*k*B*T[0,2,0,2],law*k*k/bnoise*T[0,3,0,3]])
def qs2(C,T,k=k0):
    return np.array([2*C[0,0]**2+k*T[2,0,2,0],2*C[0,1]**2+k*T[2,0,0,2],
                     2*C[1,1]**2+k*T[0,2,0,2]])
@lru_cache(None)
def data(d):
    return F.cross(d),integral(F,d,N=24)
diags=[];cs=[];qs=[];spectral=[];L0=1.
def ds(L,kind,side,law,together=True):
    a=2*L; b=a if together else 2*L0
    x,T=data(a);y,V=data(b);z,U=data((a+b)/2)
    q=x[0,0];v=k0*U[side,kind][1,0,0,3];r=sector(y,V[side,kind],law)
    return q,v,r
def lratio(q,v,g):
    return float(2*np.log(abs(v))-np.log(q)-np.log(g))
for L in sorted(set([.75]+list(np.arange(1,6.1,.25))+[7,8,9,10,12,16,20,24,28,32,36,40,44,48,52,56,60])):
    C,T=data(2*L)
    spectral.append([L,C[0,0],C[0,1],C[1,1],C[0,0]*np.exp(4*L)*(2*L)**2.5,C[1,1]*np.exp(2*L)*(2*L)**1.5])
    for side,kind in product((0,1),repeat=2):
        V=T[side,kind]
        q,x,y=qs2(C,V)
        qs.append([side,kind,L,q,x,y,q*y-x*x,lratio(q,x,y),V[2,0,2,0],V[2,0,0,2],V[0,2,0,2]])
        for law,together in product((0,1),repeat=2):
            q,v,r=ds(L,kind,side,law,together)
            g=sum(r)
            # Omit tiny determinants where double precision would underflow, retain log ratio.
            cs.append([side,kind,law,together,L,q,v,*r,g,lratio(q,v,g),np.sign(q*g-v*v) if L<40 else 'log',
                 np.exp(2*np.log(abs(v))-np.log(q)),g/(6*data(2*(L if together else L0))[0][1,1]**3)])
R.save('two_point','L XX XY YY scaled_XX scaled_YY',spectral)
R.save('degree2','full normal L QXX QXY QYY det log_ratio TXXXX TXXYY TYYYY',qs)
R.save('competition','full normal law both L Q11 Q13 wick six_4plus2 sixth Q33 log_ratio sign lower_Q33 Q33_over_Wick',cs)
R.check('strict_linear_norm',min(a[1] for a in spectral)>0)
R.check('cubic_diagonal_positive',min(r[10] for r in cs)>0)
R.check('quadratic_violation_all_sampled',min(r[7] for r in qs)>0)
R.check('long_gap_signs',all((a[11]>0)==bool(a[0]*a[3]) for a in cs if a[4]>=10))
R.check('sixth_changes_result',max(abs(a[9]/a[10]) for a in cs if a[2])>1.e-6)
rr=[]
for side,kind,law,bb in product([0,1],repeat=4):
    a=np.array([r[:12] for r in cs if r[:4]==[side,kind,law,bb] and r[4]>=24],float)
    l=a[:,4]
    x=np.stack([l,np.log(l),np.ones_like(l),1/l,1/l**2,1/l**3],axis=1)
    for j,col in enumerate([5,6,10,11]):
        ys=a[:,col] if j==3 else np.log(abs(a[:,col]))
        z=np.linalg.lstsq(x,ys,rcond=None)[0]
        gamma=2.5
        r1=[-4,-gamma];r2=[-(1+bb)*(3-side),-(4.5 if not side else gamma)];r3=[-6*bb,-4.5*bb]
        ans=[r1,r2,r3,[2*r2[i]-r1[i]-r3[i] for i in [0,1]]][j]
        rr.append([side,kind,law,bb,j,z[0],ans[0],z[1],ans[1],np.max(abs(np.einsum('ij,j->i',x,z)-ys))])
R.save('fit','full normal law both item slope predicted_slope power predicted_power fit_error',rr)
R.check('leading_exponents',R.metric('slope_error',max(abs(r[5]-r[6]) for r in rr))<.015)
R.metric('subleading_error',max(abs(r[7]-r[8]) for r in rr))
def root(x,c,law,k):
    q,v,r=ds(x,c,1,law,1)
    scaling=k/k0
    return lratio(q,v*scaling,r[0]+r[1]*scaling+r[2]*scaling**2)
roots=[]
for kind,law,k in product([0,1],[0,1],[k0,k0/10,k0/100]):
    # A crossing found inside the bracket. No assertion of global uniqueness.
    lo,hi=2.,12.
    t=brentq(root,lo,hi,args=(kind,law,k),xtol=2.e-10)
    roots.append([kind,law,k,t,root(t-.01,kind,law,k),root(t+.01,kind,law,k)])
R.save('crossings','normal law k L ln_ratio_minus ln_ratio_plus',roots)
R.check('transition',all(r[-2]<0<r[-1] for r in roots))
# Within one-field spectral integral and radial convolution quadrature comparisons
conv=[]
for d in [1.5,2.,7.,10.,36.,96.]:
    K,Q=data(d)
    for N,nm,nr,tail in [(16,16,2048,16),(34,56,8192,26)]:
        u=Field(nm=nm,nr=nr);P=u.cross(d);H=integral(u,d,N,tail)
        for j in (0,1):
            tp,sp=pole_parts(u,d,j)
            for side in (0,1):
                z=side,j;V=H[z]
                errors=[np.max(abs(P/K-1)),abs(V[1,0,0,3]/Q[z][1,0,0,3]-1),
                        abs(V[0,2,0,2]/Q[z][0,2,0,2]-1),abs(V[0,3,0,3]/Q[z][0,3,0,3]-1),
                        abs(V[2,0,0,2]/Q[z][2,0,0,2]-1)]
                conv.append([side,j,d,N,nm,nr,tail,*errors,
                        abs(H[0,j][1,0,0,3]/tp-1),abs(H[0,j][2,0,0,2]/sp-1)])
R.save('convergence','full normal distance N nm nr tail covariance T13 T22 T33 TXXYY parts13 polar22',conv)
R.check('grid_refinement',R.metric('relative_spread',max(max(c[7:12]) for c in conv if c[3]==34))<5.e-6)
R.check('independent_pole_parts',R.metric('polar_spread',max(max(c[12:]) for c in conv if c[3]==34))<2.e-8)
for i in (0,1):
    for L in [1.,3.,5.,10.,40.]:
        q,v,r=ds(L,0,i,1,True)
        R.say('full',i,'L',L,'Q11,13,33',q,v,sum(r),'ratio',np.exp(lratio(q,v,sum(r))))
R.done()
