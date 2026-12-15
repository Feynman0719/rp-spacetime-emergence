"""Scale-free regularity, unit-gap control and the large-time artifact of strict perturbation."""
from model import *
from scipy.special import exp1
run=Run('diagnostics',61553)
audit=[];origin=[];art=[];ratios=[]
wdir=np.linspace(-1,1,13)
sp=np.sqrt(1-wdir**2)
z=.25*np.exp(2j*np.pi*np.arange(40)/40)
def evalpts(t,r,y,origin=False):
    x=t[:,None]*wdir[None,:]+int(origin);u=t[:,None]*sp[None,:]
    return {k:np.column_stack((c,f)).reshape(len(t),len(wdir),4) for k,(c,f) in
        general(x.ravel(),u.ravel(),np.zeros(x.size),r,y,32).items()}
def sizes(x):return np.stack([abs(x[:,:,0]),np.linalg.norm(x[:,:,1:],axis=-1)],axis=-1)
for eps in [0.,.1,1.]:
    for r0 in [1.4,.75,1.]:
        o=Flow(eps,r0)
        for s in np.linspace(0,4.4,89):
            p=o.point(s);r=p['r'];y=p['y'];v=r**(-.5);a=(1+v*v)*.5
            T=np.r_[np.linspace(.5,2,19),np.geomspace(2,1e5,27)]
            xyz=evalpts(T,r,y)
            cauchy=evalpts(z,r,y,True)
            h=np.array([.125,.0625,.03125]);near=evalpts(h,r,y,True)
            for k in ['strict','power']:
                P=cauchy[k]
                jet=np.stack([np.mean(P/z[:,None,None]**l,axis=0).real for l in range(3)])
                rem=near[k]-jet[0]-h[:,None,None]*jet[1]
                rem[:,:,0]-=h[:,None]**2*jet[2,:,0][None,:]
                bval=(sizes(rem)/h[:,None,None]**[3,2]).max((0,1))
                R=T[T>=1];UV=sizes(xyz[k][T>=1])*R[:,None,None]**[p['zeta_b'],p['zeta_f']]
                A=UV.max((0,1))
                shell=sizes((xyz[k]-xyz['kin'])[T<=2]).max((0,1))/y
                audit.append([eps,r0,s,k,*shell,*A,*bval,*(bval/A),*sizes(P).max((0,1))])
            vgap=stats(p)
            # normalized trial e(t)=sqrt(2w)exp(-w t), evaluate by direct real q integral
            w=1/np.sqrt(a)
            hk=abs(1-v)/2*quad(lambda q:4*w*w*q*q/(w*w+q*q)**2/(1+a*q*q)/np.pi,0,np.inf)[0]
            origin.append([eps,r0,s,hk,vgap['h_gap_test'],abs(hk-vgap['h_gap_test']),
                vgap['B_gap_b']/vgap['A_gap_b'],vgap['B_gap_f']/vgap['A_gap_f']])
run.save('shell','eps r0 s scheme diff_b_y diff_f_y A_b A_f B_b B_f ratio_b ratio_f contour_b contour_f',audit)
run.save('unit_gap','eps r0 s observed expected error B_over_A_b B_over_A_f',origin)
run.check('gap',run.metric('max_gap_error',max(p[5] for p in origin))<2.e-13)
run.check('contour',max(max(p[-2:]) for p in audit)<20.)
run.check('regularity',max(max(p[4:12]) for p in audit)<30.)
# Strict truncation even at equal speeds eventually has negative reflected diagonal.
# Use ratios to the strictly positive unperturbed kernel, never exp(-u) for large u.
for u in [.1,.5,1.,4.,10.,50.]:
    e=np.exp(2*u)*exp1(2*u)
    eta=np.euler_gamma
    d=quad(lambda x:2*np.exp(-2*x)*(np.log(x)+np.log(x+u)+2*eta),0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
    de=quad(lambda x:2*np.exp(-2*x)/(x+u),0,np.inf,epsabs=1.e-11,epsrel=1.e-11)[0]
    A=np.log(u/2)+eta
    ratios.append([u,d,A+e,d-de,A-e,max(abs(d-A-e),abs(d-de-A+e))])
for y in [.001,.02,.1,.2]:
    for name,a in [('scalar',y),('dirac',y/4)]:
        lu=np.log(2)+1+1/a
        # E in [0,exp(-lu)/2]; clamp upper estimate at exp(-600)/2
        Ehi=.5*np.exp(-min(600,lu))
        m=1-a*(lu-np.log(2)+np.euler_gamma)
        art.append([y,name,a,lu/np.log(10),Ehi,m-a*Ehi,m+a*Ehi,-a])
run.save('log_derivative','u direct_b formula_b direct_f formula_f error',ratios)
run.save('artifact','y field a log10_u E_upper ratio_lo_est ratio_hi_est analytic_strict_upper',art)
run.check('log_derivative',max(p[-1] for p in ratios)<1e-9)
run.check('artifact',max(p[-2] for p in art)<0.)
run.done()
