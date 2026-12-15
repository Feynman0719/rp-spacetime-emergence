"""Bessel kernels of a positive multiplier with a negative low-mass pole."""
from bench import *
from scipy.special import k1,kv, roots_legendre, roots_hermitenorm, gamma
from math import pi,sqrt,exp,log,prod
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

def D(m,x):
    return (m**6*k1(m*m*x)-m**3*k1(m*x))/(4*pi**2*x)
@lru_cache(None)
def gl(p):return roots_legendre(p)
@lru_cache(None)
def I(a,b,n=180):
    x,w=gl(n)
    low=log(2.)
    hi=log(max(3.,160/max(a,b)))
    m=np.exp((low+hi)/2+x*((hi-low)/2))
    return (hi-low)/2*np.sum(w*m*D(m,a)*D(m,b))
def cb(a):
    # integral over the common low mass for coincident times a=b
    return 2**4*gamma(3.5)**2*gamma(4.5)*gamma(2.5)/gamma(7)/(4*pi**2)**2*a**(-9)
@lru_cache(None)
def J(a,b):
    v,w=gl(186)
    x=v*65+65
    h=x/max(a,b)
    return np.sum(w*65*h**6*k1(h*a)*k1(h*b))/max(a,b)/(4*pi**2)**2/a/b
