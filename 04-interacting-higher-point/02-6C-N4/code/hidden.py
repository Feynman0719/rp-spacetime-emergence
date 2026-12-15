"""Arb ball enclosures for a continuous covariance with a fast, nonlocal,
infinite-angular and heavy-tailed perturbation. Real-center limit of smooth tests.
All Hankel matrices below are conjugated by the positive diagonal exp(2*t_i).
"""
from bench import *
from flint import arb as A, ctx,arb_mat
import math,flint
R=Run('N4-hidden',614419)
ctx.dps=640
R.say('python-flint',flint.__version__,'dps',ctx.dps)
B=A(320)*A.pi()**2
N=B*2/3
def val(v,n=34):return v.str(n,radius=True)
def P(q,m,t):return (t/(2*m))**(q-2)*(m*t).bessel_k(q-2)/(8*A.pi()**2*q.gamma())
def c(t):return P(A(1),1,t)+P(A(3)/4,2,t)
def kk(t,B4):
    k0=t.bessel_k(0);k1=t.bessel_k(1)
    k2=k0+2/t*k1; k3=k1+4/t*k2; k4=k2+6/t*k3
    return N/(8*A.pi()**2)*((t/2)**4*k4/120+A(3)/20*(t/2)**2*k2/6-t**2/80*(t/2)*k1/2+B4*t**4/1920*k0)
def kr(t):return B*3**8*P(A(6),3,t)
def c4(t,b4,d,s,fast):
    k=kk((t*3/2 if fast else t),b4)
    r=kk(3*t,b4) if fast else kr(t)
    # Y is a product times one Wick exponential. Subtract all three disconnected terms.
    return (2*s).exp()*((1+2*k**2)**d*(4*s*r).exp()-1)-2*k**(2*d)*(2*s*r).exp()
def a4(d,s,eta):return (eta/(B*s.exp()*((d+s)**3+3*s*(d+s)+s)))**2
def ko(x):return 1 if x>0 else -1 if x<0 else 0
def hankel(row,n):
    return arb_mat([[row[i+j] for j in range(n)] for i in range(n)])
def msmall(R0,b4,d,s,eta,fast):
    def v(t):return (2*t).exp()*(2*c(t)**2+a4(d,s,eta)*c4(t,b4,d,s,fast))
    a=v(R0);b=v(R0+A(1)/2);cc=v(R0+1)
    return 1-b/(a*cc).sqrt()
def ldl(row,q,case):
    H=hankel(row,q)
    L=arb_mat(q,q);W=[]
    for i in range(q):
        L[i,i]=1
        for j in range(i):
            L[i,j]=(H[i,j]-sum(L[i,k]*L[j,k]*W[k] for k in range(j)))/W[j]
        v=H[i,i]-sum(L[i,k]**2*W[k] for k in range(i))
        # A second calculation invokes a different linear algebra routine.
        D=hankel(row,i+1).det()
        assert ko(v) and ko(v)==ko(D)
        W.append(v)
        pivots.append(case+[i+1,val(v),val(D),ko(D),v.rel_accuracy_bits()])
        if v<0:
            # Last column of the inverse transpose of L (certified ball), then round.
            w=[A(1)]*(i+1)
            for j in range(i-1,-1,-1):
                w[j]=-sum(w[k]*L[k,j] for k in range(j+1,i+1))
            scale=10**65
            z=[int((v*scale).mid().floor().unique_fmpz()) for v in w]
            val0=sum(H[k,j]*z[k]*z[j] for k in range(i+1) for j in range(i+1))/scale**2
            norm=sum(H[k,k]*z[k]**2 for k in range(i+1))/scale**2
            assert val0<0<norm
            for k,t in enumerate(z):witnesses.append(case+[i+1,k,str(t),str(scale)])
            assert val0/norm<0
            def detshift(x):
                M=hankel(row,i+1)
                for j in range(i+1):M[j,j]*=1-x
                return ko(M.det())
            # The upper left i by i block is positive definite. Exactly one eigenvalue is negative.
            hi=A(0);lo=val0/norm
            for attempt in range(64):
                if detshift(lo)==1:break
                lo*=2
            else:raise ArithmeticError('no lower bracket')
            for t in range(28):
                mid=(hi+lo)/2
                sign=detshift(mid)
                if sign>0:lo=mid
                elif sign<0:hi=mid
                else:raise ArithmeticError("too few digits")
            assert lo<hi<0 and (hi-lo)/(-lo)<A('1e-6')
            # Error from replacing every point by a nonnegative smooth density on a small ball.
            normal,T0,h,eta=case
            factor=10**6*sum(abs(z[j])*(A(T0)+2*j*h).exp() for j in range(i+1))**2/scale**2
            radius=0
            while factor*A(10)**(-radius)>-val0/4:radius+=1
            assert radius>0 and val0+factor*A(10)**(-radius)<0
            return [i+1,val(val0),val(val0/norm),float(val0/norm),val(lo),val(hi),radius,val(val0+factor*A(10)**(-radius))]
    return [0,'none','none',0.,'none','none',0,'none']
pivots=[];witnesses=[];first=[];series=[];controls=[]
for normal,b4 in enumerate([A(1),A(1)/2]):
    for T0,h in [(5,2),(8,1),(12,1),(14,.5)]:
        qmax=76 if h==.5 else (42 if h==1 else 24)
        W=[];C=[]
        for r in range(2*qmax-1):
            t=A(T0+h*r); factor=(2*t).exp()
            W.append(factor*2*c(t)**2)
            C.append(factor*a4(2,A(1),1)*c4(t,b4,2,A(1),True))
            assert W[-1]>0 and C[-1]>0
            series.append([normal,T0,h,r,T0+h*r,val(W[-1],130),val(C[-1],130)])
        for e in ['0.5','0.1','0.01','0.001','0']:
            row=[x+y*A(e)**2 for x,y in zip(W,C)]
            case=[normal,T0,h,e]
            out=ldl(row,qmax,case)
            first.append(case+out)
            for j in range(qmax-1):
                a,b,g=row[2*j:2*j+3]
                q=1-b/(a*g).sqrt()
                controls.append(case+[j,val(q),ko(q)])
R.save('gram','normal T0 spacing index T scaled_wick scaled_conn_unit',series)
R.save('pivots','normal T0 spacing eta size pivot determinant sign bits',pivots)
R.save('minors','normal T0 spacing eta offset normalized_min sign',controls)
R.save('first','normal T0 spacing eta first_size quadratic diagonal_relative relative_float eig_lower eig_upper minus_log10_eps smooth_upper',first)
R.save('witness','normal T0 spacing eta size index numerator denominator',witnesses)
R.check('wick',all(x[4]==0 for x in first if x[3]=='0'))
R.check('detected',all(x[4]>2 and x[7]<0 for x in first if x[3]=='0.5'))
R.check('two_slices',all(x[-1]==1 for x in controls))
R.check('pivots',all(x[-1]>50 and x[-2]!=0 for x in pivots))
# Independently audit pointwise sign changes of the earlier two products using ball arithmetic.
other=[]
for d,s in [(8,0),(2,1)]:
    for normal,b4 in enumerate([A(1),A(1)/2]):
        hits=('20','20.25') if d==8 and not normal else ('21.25','21.5') if d==8 else ('13.25','13.5') if not normal else ('14','14.25')
        for j,t in enumerate(hits):
            z=msmall(A(t),b4,d,A(s),A(1)/2,False)
            other.append([d,s,normal,t,val(z),ko(z),z.rel_accuracy_bits()])
R.save('other','degree sigma2 normal T normalized_min sign bits',other)
R.check('product_interval',all(x[-2]==(-1)**j for j,x in enumerate(other)))
# C and |C'| decrease. The two integrals in C are completely monotone in radius.
x=A(3)
deriv=sum((x/(2*m))**(q-2)*m*(m*x).bessel_k(q-3)/(8*A.pi()**2*q.gamma()) for q,m in [(A(1),1),(A(3)/4,2)])
R.check('smooth_input',c(x)<1 and 0<deriv<1 and 720*A(6).exp()+144*A(2).exp()+8<10**6)
R.done()

