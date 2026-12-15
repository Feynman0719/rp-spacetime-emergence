"""Moment-indeterminate continuous mixtures. Exact rational Wick compression."""
from bench import *
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations_with_replacement as comb
from math import comb as choose
from math import prod
from scipy.linalg import eigh
import sympy as sp
R=Run('N3-moment',614302)
mp.mp.dps=120
N=36
a=[Fr(1)]
for j in range(1,N+1):a.append(a[-1]*Fr(1,4**(j-1))/(1-Fr(1,4**j)))
def real(x):return mp.mpf(x.numerator)/x.denominator
def fmt(x):return mp.nstr(x,30)
def total(k,par):
    return sum(a[j]*4**(k*j) for j in range(par,N+1,2))
def momx(k):return Fr(16**(k+1)-1,15*(k+1))*prod(1+4**i for i in range(1,k+1))
def momb(k):return sum(choose(k,i)*momx(i)*Fr(-3,2)**(k-i) for i in range(k+1))
def linear(m):return [m(k) for k in range(5)]
rows=[]
for k in range(17):
    x,y=total(k,0),total(k,1);r=prod(1+4**i for i in range(1,k+1))
    f,g=x/total(0,0),y/total(0,1)
    # rigorous omitted positive tail bound for both parities combined
    fst=a[-1]*4**(N*k)*Fr(4**k,4**N)/(1-Fr(1,4**(N+1)))
    tail=fst/(1-Fr(4**k,4**(N+1))/(1-Fr(1,4**(N+2))))
    R.check("truncated_tail_k%02d"%k,abs(x-y)<tail and
      max(abs(f-r),abs(g-r))<tail*(1+r) and max(abs(f/r-1),abs(g/r-1))<Fr(1,10**100))
    rows.append([k,str(momx(k)),str(momb(k)),fmt(real(x-y)),fmt(real(tail)),fmt(real(f/r-1)),fmt(real(g/r-1))])
R.save('euler','k common_moment_U4j common_moment_b even_minus_odd unnormalized_tail_bound relative_even relative_odd',rows)
R.metric('even_bad_probability',float(1/(30*total(0,0))))
def integ(t,j):
    x=mp.mpf(4)**j
    if t==0:return mp.mpf('8.5')*x-mp.mpf('1.5')
    # E[b exp(-t(b+1/2)) | j], U uniform on [1,16]
    ant=lambda u: -mp.exp(-t*u)*(t*(u-mp.mpf('.5'))+1)/(t*t)
    return (ant(16*x-1)-ant(x-1))/(15*x)
rows=[]
for t in (0,.01,.1,.2,.5,1,1.5,2,2.1,2.5,3,4,5,6,7,8,10):
    vals=[mp.fsum(real(a[j])*integ(mp.mpf(str(t)),j) for j in range(par,N+1,2))/real(total(0,par)) for par in (0,1)]
    rows.append([t,*[fmt(x) for x in vals]])
    if t==6:
        R.metric('cos_witness_even',float(vals[0]))
        R.metric('cos_witness_odd',float(vals[1]))
        R.check('separated_bounded_probe',vals[0]<-0.002 and vals[1]>0)
R.save('bounded_probe','t even odd',rows)
# Times log 2, log 3, log 4, zero tangential frequency, 1-d fibre.
# Monomial moments computed over the rationals. Each leg pair has kernels K + bH.
T=[2,3,4];m=len(T)
X=[Fr(1,t) for t in T]+[Fr(t) for t in T]
def kernel(i,j):
    q=min(X[i]/X[j],X[j]/X[i])
    return q/2,q*q/4
@lru_cache(None)
def wick(u):
    if not u:return (Fr(1),)
    if len(u)%2:return (Fr(0),)
    w=[Fr(0)]*(len(u)//2+1)
    for j in range(1,len(u)):
        k,h=kernel(u[0],u[j])
        for i,s in enumerate(wick(u[1:j]+u[j+1:])):
            w[i]+=s*k;w[i+1]+=s*h
    return tuple(w)
basis=[q for d in range(5) for q in comb(range(m),d)]
def form(z,ref):
    return sp.Matrix([[sum(a*b for a,b in zip(wick(u+tuple(j+ref*m for j in v)),z))
                        for v in basis] for u in basis])
def inertia(A):
    plus=minus=zero=0
    while A.rows:
        ii=next((i for i in range(A.rows) if A[i,i]),None)
        if ii is None:
            ij=next(((i,j) for i in range(A.rows) for j in range(i) if A[i,j]),None)
            if ij is None:zero+=A.rows;break
            i,j=ij;A[i,:]=A[i,:]+A[j,:];A[:,i]=A[:,i]+A[:,j];ii=i
        if ii:A.row_swap(0,ii);A.col_swap(0,ii)
        v=A[0,0]
        if v>0:plus+=1
        else:minus+=1
        A=A[1:,1:]-(A[1:,0]*A[0,1:])/v
    return plus,minus,zero
cases=[('free',linear(lambda k:Fr(int(k==0)))),
       ('even_and_odd',linear(momb)),('negative_component',linear(lambda k:Fr(-2,5)**k)),
       ('free_mean_symmetric',linear(lambda k:Fr(0) if k%2 else Fr(1,(k+1)*2**k)))]
gram=[];rows=[]
for name,z in cases:
    G,A=form(z,1),form(z,0)
    R.check('exact_reflection_symmetry_'+name, G==G.T and A==A.T)
    for i,u in enumerate(basis):
        for j,v in enumerate(basis[:i+1]):
            gram.append([name,i,j,''.join(str(s) for s in u) or 'unit',''.join(str(s) for s in v) or 'unit',str(G[i,j]),str(A[i,j])])
    for d in (1,2,3,4):
        b=sum(len(u)<=d for u in basis)
        x,y=G[:b,:b],A[:b,:b]
        pos,neg,zeros=inertia(x)
        ev=eigh(np.array(x,float),np.array(y,float),eigvals_only=True)
        rows.append([name,d,b,pos,neg,zeros,ev[0],ev[-1]])
        pa=(name=='negative_component' or (name=='free_mean_symmetric' and d>=3))
        R.check("inertia_%s_%d"%(name,d),((neg>0)==pa) and pos+neg+zeros==b)
R.save('wick_rational','law i j left right reflected ordinary',gram)
R.save('inertia','law degree_le size positive negative zero approx_min approx_max',rows)
R.done()
