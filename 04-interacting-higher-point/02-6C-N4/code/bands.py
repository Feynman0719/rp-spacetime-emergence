"""Radial shell integrals shared by the two heat-scale laws."""
from bench import *
from scipy.special import roots_legendre, roots_hermite, gamma, kve, expit
from math import sqrt,exp,log,pi,sin,lgamma,comb,factorial
from functools import lru_cache
from itertools import product
from fractions import Fraction
mass=2.;width=.5
def weight(z): return 2**(z+2)/gamma(z+2)
def nodes(n,L=0.,H=1.):
    x,w=roots_legendre(n)
    return (L+H)*.5+(H-L)*.5*x,w*((H-L)*.5)
def cov(k,time,z,Z): # positive time, initial exponential removed
    t=np.hypot(k,mass)
    u=np.hypot(k,1.)
    return ((time/(2*t))**(z-.5)*kve(z-.5,t*time)*np.exp((k-t)*time)/(sqrt(pi)*gamma(z))
             +Z*np.exp((k-u)*time)/(2*u))
def wick(K,t,z,Z,bins=32):
    k,w=nodes(bins,K,K+width)
    val=np.sum(w*k**2*cov(k,2*t,z,Z)**2*np.exp(-4*t*(k-K)))/pi**2
    return log(val)-4*t*K

# Absorb s into two derivative factors per leg. The tensor channel for
# a spatial Fourier vector k and a time variable x is
# L=v v^T-n n^T/2, v=(n*(-x/2)+i*sqrt(s)*k, M*sqrt(s)).
# Average |L_ab|^2 over the spatial sphere then pair the same labels.
def band(s,K,bins):
    if bins<0:
        # Change to v=2s(k^2-K^2) before resolving a thin edge at large time.
        v,w=nodes(-bins)
        h=np.minimum(130.,2*s*((K+width)**2-K**2))[:,None]
        y=h*v
        r=s[:,None]*K*K+.5*y
        b=w*h*np.exp(-y)*np.sqrt(r/s[:,None])/(8*pi**2*s[:,None])
        return [np.sum(b*r**ell,axis=1)[:,None] for ell in range(3)]
    k,w=nodes(bins,K,K+width)
    r=s[:,None]*k**2
    b=w*k**2/(2*pi*pi)*np.exp(-2*s[:,None]*(k**2-K**2))
    return [np.sum(b*r**ell,axis=1)[:,None] for ell in range(3)]
def amplitudes(s,B,x,diag):
    m=s[:,None]*mass**2
    z=x*x/4
    H=z-.5
    yield m*m*B[0],1
    for ia,ca in ((1/2,2),(0,2)) if diag else ((1,1),(0,3)):
        yield m*(ia*z*B[0]+(1-ia)*B[1]/3),2*ca
    kinds=[(0,0,False,2),(0,0,True,2),(.5,0,False,8),(.5,.5,False,2),(.5,.5,True,2)] if diag else [(0,0,False,6),(0,0,True,3),(1,0,False,6),(1,1,True,1)]
    for a,b,same,number in kinds:
        # P=I-n n^T. Here a=n_i^2,b=n_j^2,c=n_i*n_j*P_ij
        c=a-a*b if same else -a*b
        dd=(1-a)**2 if same else a*b
        yield (a*b*H**2*B[0]+((a*(1-b)+b*(1-a)+2*c)*z-2*c*H)*B[1]/3
               +((1-a)*(1-b)+2*dd)*B[2]/15),number
@lru_cache(None)
def connected(K,t,J,u,z,diag,nodes_s=104,bins=28,herm=5,tail=105.):
    # Return log of the connected pair test, kappa removed.
    A=2*(K*K+J*J+mass**2);T=t+u;X=T*sqrt(A)
    s0=T/(2*sqrt(A))
    cut=np.arccosh(1.+tail/X)
    r,w=nodes(nodes_s,-cut,cut)
    s=s0*np.exp(r)
    x,g=roots_hermite(herm); g=g/sqrt(pi)
    h=T/(2*np.sqrt(s[:,None]))
    lhs=amplitudes(s,band(s,K,bins),x+h,diag)
    rhs=amplitudes(s,band(s,J,bins),x-h,diag)
    P=np.zeros_like(x+h);n=0
    for (a,al),(b,be) in zip(lhs,rhs,strict=True):
        assert al==be and a.min()>=-1.e-13 and b.min()>=-1.e-13
        P+=a*b*al;n+=al
    assert n==25
    damp=s**(z-1.5)*np.exp(-2*X*np.sinh(r/2)**2)
    v=weight(z)*np.sum(np.sum(P*g,axis=1)*w*damp)/(16*pi**1.5)
    return log(v)-X

# Independent evaluation for the time-axis formula by integrating s first.
# X~exp(-x^2)/sqrt(pi). T_i = E[P_i(X+h)^2 P_i(X-h)^2].
import sympy as sym
x,h=sym.symbols("x h")
Ti=[];coeff=[]
for i,poly in enumerate([1,-x/2,x*x/4-sym.Rational(1,2)]):
    f=sym.sympify(poly)
    pol=sym.Poly(sym.expand((f.subs(x,x+h)*f.subs(x,x-h))**2),x,h)
    C=[sym.S(0)]*(2*i+1)
    for (a,b),q in pol.terms():
        assert a%2==0 and b%2==0
        C[b//2]+=q*sym.factorial2(a-1)/2**(a//2)
    Ti.append([float(q) for q in C])
    for j,q in enumerate(C):coeff.append([i,j,str(q)])

def exact_s(K,t,J,u,z,bins=32):
    k,w=nodes(bins,K,K+width);j,g=nodes(bins,J,J+width)
    W=(w*k*k)[:,None]*(g*j*j)[None,:]/(2*pi*pi)**2
    A=2*(mass**2+k[:,None]**2+j[None,:]**2);T=t+u
    X=T*np.sqrt(A);X0=T*sqrt(2*(mass**2+K*K+J*J))
    val=np.zeros_like(A)
    for it in range(3):
        B=0.
        for ell in range(3-it):
            B+=comb(2,it)*comb(2-it,ell)*mass**(4*(2-it-ell))*[1.,1/3,11/75][ell]*(k[:,None]*j[None,:])**(2*ell)
        for jx,C in enumerate(Ti[it]):
            nu=z-1.5+4-2*it-jx
            val+=B*C*(T/2)**(2*jx)*2*(T/(2*np.sqrt(A)))**nu*kve(nu,X)
    return log(weight(z)*np.sum(W*val*np.exp(X0-X))/(16*pi**1.5))-X0
