"""Logarithmic KL multipliers and a sharp probabilistic control for theorem Z.
The rare-event example is finite-dimensional and is not an RP field."""
from bench import *
from math import log,exp,sqrt,lgamma
from scipy.special import expit,roots_laguerre
from scipy.integrate import quad
R=Run("N4-mark",511099)
# Lambda=e^s, spectral law d lambda/(log lambda)^(1+b).
# Split the tail s>=2T into its saturated value and a Fermi correction.
def split(T,b):
    x=2*T
    y=x**(-b)/b
    left=quad(lambda z:expit(-z)*(1-z/x)**(-1-b),0.,min(x-2,100.),
              epsabs=5.e-14,epsrel=5.e-14,points=[0.])[0]
    right=quad(lambda z:expit(-z)*(1+z/x)**(-1-b),0.,100.,
               epsabs=5.e-14,epsrel=5.e-14)[0]
    return y+x**(-1-b)*(left-right)
def checklog(T,b):
    # u=log(s/(2T)); tail replaced beyond 2T+100, error e^-100.
    x=2*T;a=log(2/x);c=log(1+100/x)
    bounds=sorted([a,0.,c]+[log(1+j/x) for j in [-70,-10,-1,1,10,70]
                            if j>2-x])
    v=quad(lambda u: np.exp(-b*u)*expit(x*np.expm1(u)),a,c,
          points=bounds,epsabs=3.e-13,epsrel=3.e-13)[0]+exp(-b*c)/b
    return v*x**(-b)
KL=[]
for b in [.25,.5,.75,1,1.25,1.5,2,3]:
    for j in range(2,42):
        T=2.**j
        u=split(T,b); v=checklog(T,b)
        KL.append([b,j,T,u,v,abs(u/v-1),u*b*(2*T)**b,u*T*log(T),u*T**2])
R.save('density','b j log_p split independent error rel_leading cap_Z1 cap_ordinary1',KL)
dif=R.metric('KL_max_relative',max(v[5] for v in KL))
R.check('density',dif<1.e-12)
R.check('asymptote',all(abs(v[6]-1)<1.e-12 for v in KL if v[1]>=24))
# Independent mean-one exponential marks U,V. X_N^2=m/p on
# {U>T,V>log T}. Multipliers E[P_N |Y|^2q]/m from integer recurrences.
def relmoment(t,n):
    # E[(1+V/t)^n]
    y=1.
    for k in range(1,n+1): y=1+k*y/t
    return y
x,w=roots_laguerre(160)
def fisher(t,a):
    # May use noninteger exponent. Scale by t^a.
    # The log-gamma formula would underflow for very high t.
    return w@np.exp(a*np.log1p(x/t))
out=[];mom=[]
for a in [.5,1.,1.5,2.]:
    for j in range(2,42):
        T=2.**j;t=log(T);m=(T*t)**(-a)
        c=fisher(T,a)*fisher(t,a)
        alt=quad(lambda y:exp(-y)*(1+y/T)**a,0,np.inf,
                 epsabs=5.e-14,epsrel=5.e-14)[0]*quad(
                 lambda y:exp(-y)*(1+y/t)**a,0,np.inf,epsabs=5.e-14,epsrel=5.e-14)[0]
        A=m*T**(2*a)*relmoment(T,int(2*a))
        B=m*t**(2*a)*relmoment(t,int(2*a))
        out.append([a,j,T,m,c,alt,abs(c-alt),A,B,c*c/(A*B),.5*(log(m)+T+t)/T])
        for q in [1,2,3,5,10,16,24]:
            p=int(2*q*a)
            z=relmoment(t,p)
            scaled=exp((log(m)+p*log(t)+log(z))/(2*q))/q**a
            z2=fisher(t,p)
            mom.append([a,j,q,scaled,z,z2,abs(z/z2-1)])
R.save('rare','alpha j T variance triple independent error local_variance remote_variance CS_fraction logheight_over_logN',out)
R.save('powers','alpha j q norm_div_q_alpha exact laguerre error',mom)
R.metric('quad_max_abs',max(z[6] for z in out))
R.metric('mark_max_relative',max(z[-1] for z in mom))
R.metric('max_weighted_ratio',max(z[3] for z in mom))
R.check('rare',all(z[4]>1 and 0<z[9]<=1.+1.e-12 and z[6]<1.e-11 for z in out))
R.check('remote_powers',max(z[-1] for z in mom)<1.e-11)
R.check('contrast',all(z[7]>1.e4 and z[8]<1.e-4 and z[4]>1 for z in out if z[1]>=36))
R.check('asymptotic_height',max(z[-1] for z in out)<1)
# Uniform-in-m induction: (D_{l-1} b^alpha /D_l)^(bm), D_l/D_prev=2*16^alpha.
cost=[]
for a in [.5,1.,1.5,2.]:
    for b in range(1,17):
        for m in (1,2,5,10,20,40,100,200,500):
            r=b*m
            cost.append([a,b,m,r*(a*log(b/16)-log(2)),-r*log(2)])
R.save('cost','alpha b m log_ratio upper',cost)
R.check('cost',all(z[-2]<=z[-1] for z in cost))
R.done()
