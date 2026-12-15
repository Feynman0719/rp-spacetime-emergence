"""Step 4A and 4B. Fourier tails, local derivative tree and finite reflection weights."""
from bench import *
from itertools import product
from scipy.integrate import quad
import sympy as sp
R=Run("4-range-tree",614214)
# K=e^{-|u|}+4(1-|u|)_+ is positive type, not RP.
def K(t):return np.exp(-abs(t))+4*np.maximum(1-abs(t),0)
rows=[]
for t in [np.array([.1,.4]),np.array([.51,.8,1.1,1.5])]:
    Q=K(np.add.outer(t,t))
    rows.append([t[0],len(t),np.linalg.eigvalsh(Q)[0],np.linalg.det(Q[:2,:2])])
R.save('range','t_min size min det2',rows)
R.check('full_fails_far_pass',rows[0][2]<-.05 and abs(rows[1][2])<1e-14)
rows=[]
for q in [0,.2,1,3,10,20]:
    # recovered Fourier symbol, with outside integral plus compact core
    tail=2*np.exp(-1)*(np.cos(q)-q*np.sin(q))/(1+q*q)
    core=2*quad(lambda t:K(t)*np.cos(t*q),0,1,epsabs=1e-13)[0]
    spec=2/(1+q*q)+4*np.sinc(q/(2*np.pi))**2
    rows.append([q,tail,core,spec,abs(tail+core-spec)])
R.save('symbol','q tail core exact error',rows)
R.check('entire_core',max(x[-1] for x in rows)<1e-12 and all(x[-2]>0 for x in rows))
# Far RP does not give a tempered unshifted measure: K(u)=1/(1+u-1)
# on u>=1. Positive extension of the function on full time via triangle-mixture.
t=np.array([.51,.6,.9,1.1])
G=1/np.add.outer(t,t)
R.check('shifted_unbounded_spectrum',np.linalg.eigvalsh(G)[0]>0)
# Cluster: Wick product at t±r of a single oscillator. Reflection swaps the two offsets.
r=.5; w=1.2
def B(t):return (np.exp(-2*w*abs(t))+np.exp(-w*(abs(t-2*r)+abs(t+2*r))))/(2*w)**2
rows=[]
for start in [.03,.12,.26,.51,.75]:
    t=start+np.arange(4)*.14;Q=B(np.add.outer(t,t))
    rows.append([start,np.linalg.eigvalsh(Q)[0],norm(Q-2*np.exp(-2*w*np.add.outer(t,t))/(2*w)**2)])
R.save('cluster','start min tail_deviation',rows)
R.check('bilocal_threshold',all(x[-2]>-1e-12 and x[-1]<1e-12 for x in rows[-2:]) and min(x[1] for x in rows)<-1e-4)
# Normal ordered derivative vertex on a spatial 2pi-torus, normalized volume.
# Single modes sqrt(2)cos(k.x). Time-local insertions are limits at fixed spatial momentum.
rows=[];blocks=[]
for k in [(3,0,0),(2,2,1)]:
    w=np.sqrt(1+sum(i*i for i in k)); d4=sum(i**4 for i in k)
    tt=np.array([.035,.19,.31,.52]);u=np.add.outer(tt,tt)
    Q0=2*np.exp(-2*w*u)/(2*w)**2
    coef=-36*(w**4+d4)/(2*w)**4
    Q1=coef*(u+1/(2*w))*np.exp(-2*w*u)
    p=np.exp(-2*w*tt);P=np.eye(4)-np.outer(p,p)/(p@p)
    pqp=np.einsum('ij,jk,kl->il',P,Q1,P)
    for i,a in enumerate(tt):
        for j,b in enumerate(tt):
            f=lambda z:np.exp(-2*w*(abs(z+a)+abs(z-b)))
            integ=sum(quad(f,x,y,epsabs=1e-14)[0] for x,y in [(-np.inf,-a),(-a,b),(b,np.inf)])
            rows.append([str(k),a,b,Q0[i,j],Q1[i,j],coef*integ,abs(Q1[i,j]-coef*integ)])
    for g in [.001,.0005,.00025]:
        A=Q0+g*Q1
        blocks.append([str(k),g,norm(pqp),norm(np.einsum('ij,jk->ik',P,Q1)),np.linalg.eigvalsh(A)[0],np.linalg.det(A[:2,:2])/g**2])
R.save('vertex','mode t s Q0 Q1 analytic_check error',rows)
R.save('firstorder','mode g null_null null_cross min_truncated det2_over_g2',blocks)
R.check('tree_integral',max(x[-1] for x in rows)<1e-12 and rows[0][3]==rows[16][3] and rows[0][4]!=rows[16][4])
R.check('tree_null',max(x[2] for x in blocks)<1e-12 and min(x[3] for x in blocks)>.001)
R.check('second_order_warning',all(x[-2]<0 and x[-1]<0 for x in blocks))
x,y,a,b,g,t,s=sp.symbols('x y a b g t s')
F=lambda t,s,x,y:x*y*(a+g*b*(t+s))
det=F(t,t,x,x)*F(s,s,y,y)-F(t,s,x,y)**2
R.check('truncation_determinant',sp.expand(det+(g*b*x*y*(t-s))**2)==0)
# B4-invariant quartic in spacetime. On-shell anisotropic angular factor.
R.check('same_r_different_quartic',sum(j**4 for j in (3,0,0))==81 and sum(j**4 for j in (2,2,1))==33)
# FILS sign: matrix of weights across two halves, not the operator exponential.
X=np.array(list(product([-1,1],repeat=3)))
rows=[]
for h in [-.8,-.3,0.,.1,.3,.8]:
    T=np.diag([.7,.4,h]);Q=np.exp(np.einsum('ij,jk,lk->il',X,T,X))
    rows.append([h,np.linalg.eigvalsh(Q)[0],psd_min(Q)])
R.save('FILS','h min relative_min',rows)
R.check('cross_coupling',all((h<0)==(z<-1e-8) for h,z,_ in rows))
R.done()
