"""Audits for the polynomial, unbounded-insertion version of the cluster induction.
The atomic average in this discrete identity test is restricted to separated
Wick contractions. It is not used in any estimate of ordinary L^p norms.
"""
from bench import *
import math
from math import pi,atan2,cos,cosh,sinh,exp,sin,log,sqrt
from scipy.special import kv,gamma
from functools import lru_cache
from fractions import Fraction as F
R=Run("N4-outer",614416)
def angle(w,b):
    # analytic Gudermannian: atanh(sin z)=w, with |Re z|<pi/2
    return 2*np.arctan(np.tanh(w/2))/b
def start(theta,y,b):
    deficit=atan2(cos(b*theta),sinh(b*y))
    u=np.arctanh(sin(b*theta)/cosh(b*y))
    return float(u),deficit
def steps(D):
    v=pi/2-D
    k=0
    while D<pi/2:
        h=min(pi/2-D,(1.-(k+2.)**-2)*D)
        yield k,D,h,D-h,min(D+h,pi/2)
        k+=1;D=min(D+h,pi/2)
def rmax(h,b):
    return -log(math.tan(h/2))/b
models=[];cor=[]
for b in (1.01,1.1,1.4,1.75,1.91):
    ang_limit=pi/(2*b)
    for theta in (-pi/4,-.1,0.,.21,pi/4):
        for y in (.5,1.,2.,4.,7.,11.,15.,27.,45.,90.):
            u,D=start(theta,y,b)
            levels=list(steps(D))
            k=len(levels);f=min(t[3] for t in levels)
            heights=[rmax(t[3],b) for t in levels]
            err=abs(angle(complex(u,pi/2-D),b)-(theta+1j*y)) if y<=7 else 0.
            gap=cos((pi/2+ang_limit)/2)*exp(y-max(heights))
            models.append([b,theta,y,u,D,D*exp(b*y),k,exp(k*log(2)-b*y),f/D,max(heights)-y,gap,err])
            if theta==pi/4:
                for j,d,h,low,hi in levels:
                    cor.append([b,y,j,low/D,rmax(low,b)-y,2**(-j-1)])
R.save("strip","b real_angle y u deficit scaled_deficit steps scaled_points min_fraction excess margin inverse_error_up_to_7",models)
R.save("uniform","b y j fraction extra_height weight",cor)
R.check('real_chart',R.metric('angle_error',max(t[-1] for t in models))<2.e-9)
R.check("width_floor",min(t[8] for t in models)>1/9.1 and min(t[-2] for t in models)>1.e-5)
R.check("height",R.metric('extra_height',max(t[-3] for t in models))<6.)
R.check("anchor_cost",R.metric('max_length_factor',max(t[7] for t in models))<40.)
# Strict exponents over rational numbers. Choose b=(1+beta)/2, beta<2.
cases=[]
for g in [F(0),F(1,20),F(1,4),F(1,2),F(3,4),F(1)]:
    for a in [F(i,4) for i in range(20)]:
        if a<3+g:
            beta=min(F(7,4),(1+(3+g)/a)/2) if a else F(7,4)
            b=(beta+1)/2
            slack=4-(beta*a+1-g)
            assert 1<b<beta<2 and slack>0
        else:b=beta=slack=F(0)
        cases.append([str(g),str(a),str(b),str(beta),str(slack),int(a<3+g),int(a<2+2*g or (not g and a==2))])
R.save("powers","gamma alpha strip_b order_beta slack R3 R2",cases)
R.check("powers",all(r[-2]>=r[-1] for r in cases) and any(r[-2]>r[-1] for r in cases))
# Uniform Wick bounds for one variable with fixed degree.
# Count j-th Hermite powers by multiplying H_a H_b = sum_r binom(a,r)binom(b,r)r! H_(a+b-2r).
mom=[]
for d0 in range(1,9):
    v={0:1}
    for p in range(1,129):
        new={}
        for deg,c in v.items():
            for j in range(min(deg,d0)+1):
                a=deg+d0-2*j
                new[a]=new.get(a,0)+c*math.comb(deg,j)*math.comb(d0,j)*math.factorial(j)
        v=new
        if p%2==0:
            u=exp(log(v[0])/p)/sqrt(math.factorial(d0))
            bound=(d0*p)**(d0/2)/sqrt(math.factorial(d0))
            mom.append([d0,p,u,bound,u/p**(d0/2),len(str(v[0]))])
R.save("hermite","degree order normalized_moment_root bound scaled_root digits",mom)
R.check('chaos_moment',all(r[2]<=r[3] and (r[1]!=2 or abs(r[2]-1)<1e-13) for r in mom))
# Two or more rigidly rotated outer points, a symmetric average at each anchor.
def rot(points,z):
    y=points.astype(complex)
    y[:,0]=np.cos(z)*points[:,0]-np.sin(z)*points[:,1]
    y[:,1]=np.cos(z)*points[:,1]+np.sin(z)*points[:,0]
    return y
refl0=np.array([-1.,1.,1.,1.])
n=np.array([1.,0.,0.,0.])
samples=np.vstack((np.eye(4)[:2],-np.eye(4)[:2]))
def end(k,z):
    j=np.arange(k)
    Y=np.column_stack((1.+j*.5,.06*np.sin(j*1.2),.22*j,.1*np.sin(j)))
    return rot(Y,z)
def V(k,m,z,ep):
    return [(2*a+1)*ep*n+ep*.32*samples for a in range(m)]+[u[None,:]+(2*m-1)*ep*n for u in end(k,z)]
def gram(u,v):
    P=[np.conj(t)*refl0 for t in u[::-1]]+v
    c=np.zeros((len(P),len(P)),complex)
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            x=P[i][:,None,:]-P[j][None,:,:]
            r=np.sqrt(np.sum(x*x,axis=2))
            assert min(r.real.ravel())>0
            c[i,j]=np.mean((r/2)**(-1.25)*kv(1.25,r))/(8*pi*pi*gamma(.75))
    @lru_cache(None)
    def mat(z):
        if z==0:return 1.
        m=z&(-z);idx=m.bit_length()-1;y=z^m
        w=y;out=0j
        while w:
            p=w&(-w)
            out+=c[idx,p.bit_length()-1]*mat(y^p)
            w=w^p
        return out
    return mat((1<<len(P))-1)
samp=[]
for k in (1,2,3):
    for m in (1,2,4):
        for b in (1.04,1.25,1.6):
            for y in (1.,2.5,4.):
                theta=.57
                r,D=start(theta,y,b)
                h=next(steps(D))[2]
                w=complex(r,pi/2-D)
                lo=angle(w-1j*h,b);hi=angle(w+1j*h,b)
                ep=.015*exp(-y)
                a=V(k,m,lo,ep);bb=V(k,m,hi,ep)
                c=V(k,2*m,lo,ep);d=V(k,0,hi,ep)
                old=gram(a,bb)
                nn=gram(c,d)
                ll=gram(c,c)
                hh=gram(d,d)
                assert ll.real>0 and hh.real>0
                error=abs(nn/old-1.)
                samp.append([k,m,b,y,lo.real,lo.imag,hi.real,hi.imag,ep,old.real,old.imag,nn.real,nn.imag,error,abs(old)**2/(ll.real*hh.real)])
R.save("recut","k m b y x1 y1 x2 y2 eps old_r old_i new_r new_i relative cauchy",samp)
R.check("averaged_anchors",R.metric("cut_discrepancy",max(a[-2] for a in samp))<3e-9)
R.check("positive_after_move",min(a[-1] for a in samp)>0 and max(a[-1] for a in samp)<1.+1.e-10)
R.done()
