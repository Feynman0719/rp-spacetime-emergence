"""6A noncommuting mass mixing, exact normal slices, tangential optimization, fourth-order control."""
from bench import *
from scipy.optimize import minimize,brentq
from numpy.polynomial.polynomial import polymul,polyval,polyder
R=Run('poles',614242)
m=2.5
def mixed(e,x,r):
    a=[m+x*x+r*r,0,1]; b=[m+2*x*x+3*r*r,-2*x,2]
    den=polymul(a,b);den[0]-=e*e
    d=polyder(den)
    poles=np.roots(den[::-1]);poles=poles[poles.imag<0]
    assert len(poles)==2
    Z=1j*poles
    B=np.array([-1j*np.array([[polyval(q,b),e],[e,polyval(q,a)]])/polyval(q,d) for q in poles])
    return Z,B
def parts(Z,B):
    # exp(-Z_i t) = cos_i(t)-i sin_i(t), with real exponential envelope.
    # L maps [cos_i,sin_i] to un-conjugated exponentials.
    # Scale sin(wt) by 1/w BEFORE taking the Gram square root,
    # including w=0 by continuity. Avoid subtracting two nearly equal numbers.
    a=Z.real[:,None]+Z.real
    x=Z.imag[:,None]; y=Z.imag
    d=(a*a+(x-y)**2)*(a*a+(x+y)**2)
    cc=a*(a*a+x*x+y*y)/d
    cs=(a*a+y*y-x*x)/d
    D=np.block([[cc,cs],[cs.T,2*a/d]])
    w,u=np.linalg.eigh((D+D.T)/2)
    assert min(w)>-1e-10
    S=u*np.sqrt(np.maximum(0,w))
    L=S[:len(Z)]-1j*x*S[len(Z):]
    M=np.einsum("ia,ijk,ib->ajbk",L,B,L)
    X=M.reshape(len(S.T)*len(B[0]),-1)
    def ext(x):return [max(0.,-np.linalg.eigvalsh(x.real)[0]),np.max(abs(np.linalg.eigvalsh(x.imag)))]
    return np.array([*ext(X[::2,::2]),*ext(X)])
def get(e,x,r):
    Z,B=mixed(e,x,r)
    return parts(Z,B)*np.array([(m*m-e*e)/m]*2+[m-abs(e)]*2)
def lag(e,x,r,N=36,K=2048):
    s=np.sqrt(m+x*x+r*r);q=s*np.tan(np.arange(K)*np.pi/K)
    a=m+q*q+x*x+r*r;b=a+(q-x)**2+2*r*r
    t=np.array([[b,e+0*q],[e+0*q,a]])/(a*b-e*e)
    idx=np.add.outer(np.arange(N),np.arange(N))+1
    F=(np.fft.fft(t,axis=-1)/K)[:,:,idx].transpose(2,0,3,1).reshape(2*N,2*N)
    v=[]
    for Y in [F[::2,::2],F]:
        v.extend([max(0.,-np.linalg.eigvalsh(Y.real)[0]),np.max(abs(np.linalg.eigvalsh(Y.imag)))])
    return np.array(v)*np.array([(m*m-e*e)/m]*2+[m-abs(e)]*2)
rows=[];ref=[];fit=[];test=[]
labels=['slow_d','slow_h','full_d','full_h']
grid=[(x,r) for x in np.geomspace(.05,8.,19) for r in [0.,.15,.5,1.,2.,4.]]
for e in [0.,.0001,.0003,.001,.003,.01,.03,.1,.3,.6,1.,1.5]:
    initial=np.array([get(e,x,r) for x,r in grid])
    opt=[]
    for j in range(4):
        i=initial[:,j].argmax();x,r=grid[i]
        if e==0 and j<2:x,r,v=1.,0.,0.
        else:
            scale=e*e if j<2 else 1
            sol=minimize(lambda y:-get(e,*abs(y))[j]/scale,[x,r],method='Nelder-Mead',
                        options={'xatol':1e-7,'fatol':1e-8,'maxiter':110})
            x,r=abs(sol.x);v=get(e,x,r)[j]
        opt.append(v)
        num=lag(e,x,r)[j]
        ref.append([e,labels[j],x,r,initial[i,j],v,num,abs(v-num)])
    rows.append([e,*opt,opt[0]/e**2 if e else 0,opt[1]/e**2 if e else 0])
for j in range(4):
    a=np.array(rows[1:7])
    slope,beta=np.polyfit(np.log(a[:,0]),np.log(a[:,j+1]),1)
    fit.append([labels[j],slope,np.exp(beta)])
R.save("mix","eps slow_d slow_h full_d full_h slow_d_scaled slow_h_scaled",rows)
R.save("opt","eps channel tangent transverse initial peak lag36 error",ref)
R.save("fits","target exponent coefficient",fit)
R.check('laguerre_pole_agreement',R.metric('max_lag_error',max(v[-1] for v in ref))<5e-11)
R.check('slow_quadratic',all(abs(x[1]-2)<.001 for x in fit[:2]))
R.check('full_baseline',min(x[3] for x in rows)>.001 and min(x[4] for x in rows)>.01)
R.check('partial_decoupled',rows[0][1:3]==[0.,0.])
# Derivative in eps^2 at fixed tangential k=1, projected to the free null space.
x=1.; w=np.sqrt(m+x*x)
q=.5*x-1j*np.sqrt(.75*x*x+m/2)
z=1j*q;C=-1j/((q*q+w*w)**2*(4*q-2*x))
F=np.array([np.sqrt(2*w)*(z-w)**i/(z+w)**(i+1) for i in [1,2]])
L=m*C*np.outer(F,F)
R.say('fixed k=1 null compression derivative',L,'det(H)',np.linalg.det(L.real))
qreal=w*np.tan(np.arange(4096)*np.pi/4096)
a=qreal**2+w*w
F0=np.fft.fft(m/a**2/(a+(qreal-x)**2))/4096
R.check('exact_limit_witness',np.linalg.det(L.real)<0 and norm(L.imag)>0 and
        R.metric('derivative_fft_error',norm(L-np.array([[1,-1],[-1,1]])*F0[[[3,4],[4,5]]]))<1e-14)
for e in [.2,.1,.03,.01,.003,.001,.0003,.0001]:
    A=1-4*e**2;s=np.sqrt(A)
    r=np.sqrt(2/(1+s));t=np.sqrt((1+s)/(2*e*e))
    tr=(1/r**2-1/t**2)/(4*s)
    det=-(t-r)**2/(16*A*r*r*t*t*(t+r)**2)
    d=-2*det/(tr+np.sqrt(tr**2-4*det))
    angle=brentq(lambda u:e**2*u**3-2*(u+1),1.,10/e)
    delta=e*e*angle**2/((1+angle)*(1+angle+e*e*angle**2))
    # Free first pole and second pole in Laguerre basis, scaled by the fast rate.
    I=np.arange(16)
    def vec(a):return np.sqrt(2*t)/(a+t)*((a-t)/(a+t))**I
    P=(np.outer(vec(r),vec(r))/r-np.outer(vec(t),vec(t))/t)/(2*s)
    test.append([e,r,t,d,d/e**2,-np.linalg.eigvalsh(P)[0],delta,delta/e**2])
R.save('quartic','ell slow_rate fast_rate d_space d_scaled lag16 anisotropy anis_scaled',test)
R.check('fourth_limit',abs(test[-1][4]-.25)<.0002 and abs(test[-1][-1]-1)<.001)
R.check('fourth_bounds',all(0<x[5]<=x[3]+1.e-13 and x[3]<x[-2]<=x[0]**2 for x in test))
R.done()
