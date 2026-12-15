"""The UV exception. Rational checks on positive quadrature differences,
normal-frequency growth and truncated moment matching for a stopped product."""
from bench import *
from fractions import Fraction as F
import sympy as sp
from math import prod
R=Run('N3-escape',614305)
def pole(j):return 2**(j*j)
def data(j):
    return tuple(sum(pole(i)**k for i in range(1,j+1)) for k in range(4))
def quad(j,s):
    a,b,c,d=data(j)
    x=s*a+b;y=s*b+c;z=s*c+d
    return (a*a*z-2*a*b*y+b*b*x)/(x*z-y*y)
def diff(j,s):return quad(j,s)+1/(s+pole(j+1))-quad(j+1,s)
s=sp.symbols('s',positive=True)
rows=[]
for j in range(2,10):
    x=sp.cancel(diff(j,s))
    p,q=map(lambda h:sp.Poly(h,s),sp.fraction(x))
    rows.append([j,p.degree(),q.degree(),int(p.LC()),int(q.LC()),int(min(q.all_coeffs()))])
R.save('gap_degree','j numerator_degree denominator_degree numerator_lead denominator_lead min_denominator_coefficient',rows)
R.check('C0_gap_degree_exact',all(a[1:3]==[0,5] and min(a[3:])>0 for a in rows))
rows=[]
for j in range(2,19):
    for x in [F(1,3),F(1),F(100),F(2**30)]:
        v=quad(j,x)
        err=sum(1/(x+pole(i)) for i in range(1,j+1))-v
        d=diff(j,x);c=F(10*j*j,pole(j-1))
        R.check('quadrature_%s_%s'%(j,x),d>0 and v<=c and 0<=err<=sum(pole(i)**4 for i in range(1,j+1))/x**5)
        rows.append([j,str(x),float(v),float(c),float(err),float(d),float(d*x**4)])
R.save('quadrature','j s Qj upper gap_to_full difference D_axis',rows)
# Algebraic expectations with W uniform on [0,1] and Y=(4^J-1)/3.
# E[Y^r] is determined by E[4^(rJ)]=product_{i=1}^r (1+4^i).
from math import comb
def ey(k):return sum(F(comb(k,i)*(-1)**(k-i)*prod(1+4**j for j in range(1,i+1)),3**k) for i in range(k+1))
R.check('Y_mean',ey(1)==F(4,3))
rows=[]
for x in [F(1,4),F(1),F(4),F(16),F(256),F(2**16),F(2**30)]:
    h=[x**4*diff(j,x) for j in range(2,15)]
    for L in (3,5,8,12,14):
        # S_L = D_2+Y_2*(D_3+Y_3*( ... )). Integrate moments backwards.
        m=[F(1),F(0),F(0),F(0),F(0)]
        for j in range(L,1,-1):
            m=[sum(comb(r,i)*h[j-2]**(r-i)*ey(i)*m[i] for i in range(r+1)) for r in range(5)]
        ex=m[1]/2
        var=m[2]/3-ex**2
        rows.append([str(x),L,float(ex),float(ex/16),float(3*var),float(3*var/256),
                     float(m[4]/5),float(abs(ex-sum(ey(1)**j*z for j,z in enumerate(h[:L-1]))/2))])
R.save('moments','s last_j mean_axis mean_diagonal fourth_cumulant_axis fourth_cumulant_diagonal fourth_moment_scale recurrence_error',rows)
R.check('nonisotropic_S2_S4',all(r[2]==r[3]*16 and r[4]==r[5]*256 and r[5]>0 and r[-1]==0. for r in rows))
R.check('can_have_large_mean',rows[-1][2]>1.e22)
# For a path with two nonzero increments, Abel summation is exact including the boundary term.
rows=[]
for x in [F(1),F(2),F(10)]:
    X=[F(1),F(21),F(21),F(441)]
    # finite common tail; it cancels in each difference
    H={j:quad(j,x)+sum(1/(x+pole(i)) for i in range(j+1,12)) for j in range(2,7)}
    lhs=sum(v*diff(i,x) for i,v in enumerate(X,2))
    pos=H[2]+sum((X[i]-X[i-1])*H[i+2] for i in range(1,len(X)))
    rows.append([str(x),float(lhs),float(pos),float(X[-1]*H[6]),str(lhs-pos+X[-1]*H[6])])
R.save('telescoping','s direct positive_part boundary exact_error',rows)
R.check('finite_boundary_retained',all(a[-1]=='0' for a in rows))
R.done()
