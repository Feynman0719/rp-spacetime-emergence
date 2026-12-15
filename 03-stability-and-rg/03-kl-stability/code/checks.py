"""Independent Fourier integrals, small defects, counterexamples, general SPD pencil tests."""
from model import *
run=Run('check',72803)
compare=[];mixed=[];delayed=[];islands=[];general=[];isot=[];censor=[]
for name in MSET:
    for rho in ([0.] if name=='critical' else [0.,.65,1.,-1.]):
        for v,z in [(1.,0.),(1.,1.),(.83,.63),(1.04,1.),(1.25,0.),(1.14,-.79)]:
            A=poles(*measure(name,136),v,z,9,rho=rho)
            B=realaxis(name,v,z,9,220,rho)
            compare.append([name,rho,v,z,*[norm(X-Y) for X,Y in zip(A,B)],max(abs(both(A)-both(B)))])
            if v==1:isot.append([name,rho,z,*both(A)])
run.save('fourier','name rho v z matrixS matrixD matrixM matrixF defect_error',compare)
run.save('isotropic','name rho z '+' '.join(KEYS),isot)
run.check('frequency_vs_mass',run.metric('matrix_error',max(max(x[4:]) for x in compare))<5e-10)
run.check('zero_control',max(max(x[3:]) for x in isot)<1.e-11)
# General metric, arbitrary simple reflection. Test positive sign of the pulse and analytic bounds.
for j in range(40):
    n0=directions()['fin'][j%4]
    U=np.linalg.qr(run.rng.normal(size=(4,4)))[0]
    eig=run.rng.uniform(.52,1.98,size=4)
    A=np.einsum('ij,j,kj->ik',U,eig,U);D=np.linalg.inv(A)
    L=np.einsum('ij,j,kj->ik',U,np.sqrt(eig),U)
    a=n0@A@n0;bv=A@n0-a*n0;t=norm(bv);k=bv/t
    T=np.linalg.svd(np.vstack((n0,k)))[2];e=T[2]
    l,w=measure('mixed',72);E=np.sqrt(1+l);Z=sum(w/(1+l))
    q,V=angle(200,1)
    def density(k):
        p=q[:,None]*n0+k
        B=np.einsum('ai,ij,aj->a',p,A,p)
        C=np.sum(w/(l+B[:,None]),axis=1)
        return p,C
    p,C=density(k)
    def im(B):return abs(np.sum(V[0]*B).imag)/(t*Z)
    hS=im(C);hF=im(q*q*C*(e@D@e))
    p,C=density(T[3]);R=np.einsum('ai,ji->aj',p,L)
    v0=unit(L@n0-(n0@L@n0)*n0)
    # projected onto the n-v0 bivector
    hD=abs(np.sum(V[0].conj()*C*(-1j)*np.einsum('ai,i->a',R,v0)))/(t*Z)
    lo=np.array([sum(w/(2*E*(1+E)**3)),sum(w/(4*np.sqrt(2)*(1+2*E)**2)),sum(w/(4*(1+E)**3))])/Z
    general.append([j,j%4,t,*eig,hS,hD,hF,*lo])
run.save('spd','id normal tau a b c d hS_tau hD_tau hF_tau loS loD loF',general)
run.check('general_metrics',all(min(x[7+i]-x[10+i] for i in range(3))>0. for x in general))
def par(v,l):
    a=(1+v*v)/2;alpha=(1-v*v)/(2*a)
    omega=np.sqrt((l+v*v/a)/a)
    ny=(1-v-alpha*(1+v))/2
    return a,alpha,omega,ny
def evaluate(l,w,v,T,s,zero):
    a,alpha,o,ny=par(v,l)
    Z=o-1j*alpha
    g2=np.exp(-2*T*Z)*2*s/(Z+s)**2
    if zero:g2*=((Z-s)/(Z+s))**2
    S=np.sum(w*g2/(2*a*o)).real
    D=np.sum(w*g2.conj()*((1+v)/2-1j*ny/o)/(2*a)).real
    return np.array([S,D,S/v**2])/sum(w/(1+l))
# Independent time translate: possible to miss the negative sign in every small truncation.
for name in MSET:
    for j in (2,3,4,5):
        v=1+2.**(-j)
        a,al,o,ny=par(v,0.)
        T=np.pi/(2*abs(al))
        sets=[evaluate(*measure(name,m),v,T,1.,False) for m in (112,216)]
        delayed.append([name,j,v,T,*sets[-1],max(abs(sets[0]/sets[1]-1))])
run.save('translated','name j v T S D F change',delayed)
run.check('negative_translated',all(max(p[4:7])<0 for p in delayed))
run.metric('translated_change',max(p[-1] for p in delayed))
# A unit Hardy test with an actual zero at the moving real pole.
for j in [4,6,8,10,12,16,20,26,32,40]:
    v=1+2.**(-j)
    a,al,o,ny=par(v,np.array([.25,4.]))
    T=1.15*j*np.log(2)/(o[1]-o[0])
    d=[evaluate(*measure('mixed',m),v,T,o[0],True) for m in (64,124)]
    mixed.append([j,2.**(-j),T,*d[1],max(abs(d[0]/d[1]-1))])
run.save('pole_gap','j gap T S D F change',mixed)
run.check('pole_gap',all(max(x[3:6])<0 for x in mixed) and max(x[-1] for x in mixed)<1e-8)
# Fixed absolutely continuous measure: smooth islands at mass 100^j, plus a threshold interval.
# Values at each island's centre and an OUTER bound on all other islands + first interval.
mp.mp.dps=200
for j in range(3,13):
    delta=mp.exp(-j*j);v=1+delta;R=mp.mpf(100)**j;K=4*j*j
    a=(1+v*v)/2;al=(1-v*v)/(2*a);s=mp.sqrt((R**2+v*v/a)/a)
    def val(t):
        o=mp.sqrt(((R+t*delta**2)**2+v*v/a)/a);z=o-1j*al
        f2=2*s/(z+s)**2*((z-s)/(z+s))**2*(2*z*s/(z+s)**2)**(2*K)
        return mp.re(f2)/(2*a*o)*mp.mpf(2)**(-j)
    A=val(0);change=max(abs(val(t)/A-1) for t in (-1,1))
    tail=4*(mp.mpf('.04')**(2*K))
    islands.append([j,K,float(mp.log10(delta)),float(mp.log10(-A)),float(mp.log10(tail)),float(change),float(mp.log(-A)/mp.log(delta))])
run.save('ac_islands','j K log10_gap log10_negative_center log10_other_upper end_change effective_power',islands)
run.check('island_separation',all(x[3]>x[4] and x[5]<.001 for x in islands))
# Refine both dimensions when d is extremely small.
for name in ('smooth','mixed','critical','light'):
    for j in [4,6,8,10,12]:
        for N in (4,8,16,24):
            x=vals(name,1+2.**(-j),1.,N=N,m=156)
            censor.append([name,j,N,*x])
run.save('resolution','name j N '+' '.join(KEYS),censor)
run.check('nesting',all(min(np.array(b[3:])-a[3:])>-5e-12 for a,b in zip(censor,censor[1:]) if a[2]<b[2]))
# Incompatible index tensor with isotropic denominator, and a rotated spin frame.
bad=[]
l,w=measure('smooth',128);E=np.sqrt(1+l);Z=sum(w/E**2)
q,V=angle(196,1);p=q[:,None]*n+I[2]
C=np.sum((w/Z)/(q[:,None]**2+1+l),axis=1)
P=exterior(p)
for eta in (0.,.01,.05,.2):
    D=I+eta*np.outer(I[0],I[0])
    B=np.einsum('ja,bau,uv,biv->bji',J,P,D,P)
    M=compress(V*C,B,1)
    # F kernel at |k|=1: n-wedge-k and tau-wedge-k
    x=exterior(n)@I[2];z=exterior(tau)@I[2]
    h=abs(x@((M-adj(M))/(2j))@z)
    pred=eta/2*sum(w/Z/E/(1+E)**2)
    U=I+(np.cos(eta)-1)*(np.outer(n,n)+np.outer(tau,tau))+np.sin(eta)*(np.outer(tau,n)-np.outer(n,tau))
    Y=np.einsum('ij,ajk->aik',g(n),-1j*g(np.einsum('ij,bj->bi',U,p)))
    hD=dh(compress(V.conj()*C,Y,1))[1]
    bad.append([eta,h,pred,hD,abs(h-pred)])
run.save('frames','eta hF_block hF_exact hD error',bad)
run.check('frames',max(a[-1] for a in bad)<1e-11 and min(bad[-1][1:4])>1.e-3)
# Common laboratory frame vs a single common geometric-mean frame.
frame=[]
for b,c in ((1.2,1.2),(1.2,1.1),(1.2,1.19),(1.2,1.199),(1.2,1.1999),(1.,1.)):
    def measure_frame(s):
        L=peak('smooth',b/s,N=8)
        R=peak('mixed',c/s,N=8)
        return [L[1],R[3],max(L[1],R[3])]
    frame.append([b,c,abs(b/c-1),*measure_frame(1),*measure_frame(np.sqrt(b*c))])
run.save('common','v1 v2 rel hS_lab hD_lab max_lab hS_ref hD_ref max_ref',frame)
run.check('common',frame[0][5]>.01 and frame[0][-1]<1.e-12)
run.done()
