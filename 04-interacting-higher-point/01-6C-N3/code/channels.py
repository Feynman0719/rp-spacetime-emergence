"""Positive scalar KL kernels: exact hiding, tag rank, and a linear RP witness."""
from bench import *
from scipy.special import roots_jacobi,roots_legendre
from scipy.linalg import svdvals
from itertools import product
R=Run('N3-channels',614304)
# Previous h=0 cancellation over four axes, m=1, k=(1,1,0,0)/sqrt(2)
def F(q,d):
    return (.5/(2+q*q)+.25/(2+q*q+.5*d*(q+1)**2)+.25/(2+q*q+.5*d*(q-1)**2))
def K(t,d):
    a=1+d/2;alpha=d/(2*a);E=np.sqrt(1/a+1-alpha**2);w=np.sqrt(2)
    return .25*(np.exp(-w*t)/w+np.cos(alpha*t)*np.exp(-E*t)/(a*E))
rows=[]
for d in [.25,.5,1.,2.,4.]:
    for t in [.4,1.2,np.pi*(1+2/d),8.]:
        x=K(t,d);y=quad(lambda q:F(q,d),0,np.inf,weight='cos',wvar=t,limlst=300,epsabs=1.e-13)[0]/np.pi
        rows.append([d,t,x,y,abs(x-y)])
R.save('axis_average','delta time_sum residue direct difference',rows)
R.check('independent_cosine',R.metric('max_cosine_error',max(x[-1] for x in rows))<2.e-13)
R.check('h0_not_RP',R.metric('K_2pi',K(2*np.pi,2))<-0.00005)
times=list(np.linspace(4,10,121))+[2*np.pi]
R.save("tilted_kernel","t value old_free",[[t,K(t,2.),K(t,0.)] for t in sorted(times)])
# SPD channels with a common unmixed time. Convex angular profile.
nodes,w=roots_legendre(64)
lam=1.5+.5*nodes
v=np.stack([.6+.09*nodes,1.4-.09*nodes])
def mix(s,t):
    return np.sum(w*.25/(lam+s*(1+(v-1)*t)))
def d2(s,t):
    return np.sum(w*.5*(s*(v-1))**2/(lam+s*(1+(v-1)*t))**3)
rows=[]
for s,t in product([.5,1.,3.],np.linspace(.05,.95,19)):
    h=.002
    y=(-mix(s,t+2*h)+16*mix(s,t+h)-30*mix(s,t)+16*mix(s,t-h)-mix(s,t-2*h))/(12*h*h)
    rows.append([s,t,mix(s,t),d2(s,t),y,abs(y-d2(s,t))])
R.save('convex','s t value second finite_difference abs_error',rows)
R.check('strict_convexity',min(x[3] for x in rows)>.001 and max(x[-1] for x in rows)<5.e-9)
# A mixed time axis, two channels with overlapping masses and opposite tilts.
# Tag W rows 00,01,11 for O_0=phi and O_1, modelled by channel vectors (1,z).
rows=[];inv=[]
for s in (.25,1.,3.):
    tilt=.25*(1+.35*nodes)
    def phi(x):
        return np.sum(w[None,:]*.25/(lam[None,:]+s*(1+x*x+2*x*np.array([[1.],[-1.]])*tilt[None,:])),axis=1)
    h=1e-4
    deriv=(phi(-2*h)-8*phi(-h)+8*phi(h)-phi(2*h))/(12*h)
    slope=-.5*s*np.sum(w*tilt/(s+lam)**2)
    for a in (1.,.1,.01,.001,1.e-5,0.):
        W=np.array([[1.,1.],[1.,1.+a],[1.,(1.+a)**2]])
        D=np.einsum('ij,j->i',W,deriv)
        ex=np.einsum('ij,j->i',W,np.array([slope,-slope]))
        sg=svdvals(W)[-1]
        res=norm(np.linalg.lstsq(W,D,rcond=1e-12)[0]-[slope,-slope])
        rows.append([s,a,slope,*D,sg,norm(D-ex),res])
        if a==1.:inv.append(res)
R.save('tags','s separation single_slope S2 S3 S4 sigma_min differentiation_error inversion_error',rows)
R.check('unresolved_slope_cancels',max(abs(x[3]) for x in rows)<2e-12)
R.check('visible_rank',max(inv)<1.e-11 and max(abs(x[6]-np.sqrt(12-np.sqrt(130))) for x in rows if x[1]==1.)<2.e-14)
R.check('rank_collapse',all(x[-1]>.01 and x[6]<1.e-14 for x in rows if x[1]==0))
R.metric('max_tag_error',max(x[-2] for x in rows))
# Haar orbit of I+b uu^T on S^3. U=(u.p)^2/|p|^2 is Beta(1/2,3/2).
z,c=roots_jacobi(90,.5,-.5);z=.5*(z+1);c=c/c.sum()
def radial(s,lam,b):return 2/(lam+s+np.sqrt((lam+s)*(lam+s+b*s)))
t=np.array([.08,.25,.51,.86,1.25,1.86,2.3])
rows=[];gmin=[];mom=[];gramrows=[]
for label,la,b in [('minus',1.,2.),('plus',2.,4.)]:
    for s in np.geomspace(.05,120,37):
        exact=radial(s,la,b)
        mix=np.sum(c/(la+s*(1+b*z)))
        swapped=np.sum((c/(1+b*z))/(s+la/(1+b*z)))
        rows.append([label,la,b,s,exact,mix,swapped,abs(exact-mix),abs(exact-swapped)])
    for k in (0.,.5,1.):
        E=np.sqrt(k*k+la/(1+b*z))
        W=np.exp(-np.outer(t,E))*np.sqrt(c/(2*E*(1+b*z)))
        G=np.einsum('ij,kj->ik',W,W)
        gmin.append(np.linalg.eigvalsh(G)[0])
        gramrows.append([label,k,gmin[-1],np.linalg.eigvalsh(G)[-1],norm(G)])
R.save('unresolved','tag lambda tilt s exact direct radial_KL err_direct err_KL',rows)
R.save('radial_gram','tag momentum min max frobenius',gramrows)
R.check('Haar_exact_radial',R.metric('Haar_error',max(max(x[-2:]) for x in rows))<2e-11)
R.check('KL_Gram_roundoff',min(gmin)>-3.e-16)
for s in (.1,.5,1.,2.,5.):
    a=radial(s,1.,2.);b=radial(s,2.,4.)
    C=.5*(a+b);Q=.5*(b-a);L=.5*(a*a+b*b)-C*C
    mom.append([s,a,b,C,Q,L,abs(a-C+Q)+abs(b-C-Q),abs(L-Q**2)])
R.save('tagged_haar','s minus plus mean tagged3 pair_covariance recovered_error cov_error',mom)
R.check('tagged_nonGaussian',all(x[4]!=0 and x[5]>0 and max(x[-2:])<1.e-15 for x in mom))
# Finite set of angular phases. Verify the closed Fourier coefficients.
ang=np.array([.0,.38,1.07,2.41]);ab=np.array([1.2,1.5,1.65,1.72])
dlt=np.array([.57,.87,.66,.5]);s=2.;n=8192
x=2*np.pi*np.arange(n)/n
rows=[]
for k in range(1,65):
    phase=np.exp(-2j*k*ang);u=ab*s+1;v=dlt*s;h=np.sqrt(u**2-v**2)
    y=np.sum(phase*(-v/(u+h))**k/h)/4
    val=np.mean(np.exp(-2j*k*x)*np.mean(1/(u[:,None]+v[:,None]*np.cos(2*(x[None,:]-ang[:,None]))),axis=0))
    rows.append([k,min(phase.real),y.real,y.imag,val.real,val.imag,abs(y-val)])
R.save('finite_angles','mode min_cos Re_closed Im_closed Re_direct Im_direct error',rows)
R.check('common_recurrence',any(x[1]>.05 for x in rows) and max(x[-1] for x in rows)<1e-14)
R.metric('first_common_mode',next(x[0] for x in rows if x[1]>.05))
R.done()
