"""Finite control. Exact second coefficient, unnormalized reflection matrix."""
from bench import *
import sympy as s
R=Run('4B-Schur',614215)
z,u,v=s.symbols('z u v',real=True)
def av(p,vs):
    total=0
    for powers,c in s.Poly(p,*vs).terms():
        if any(j%2 for j in powers):continue
        total+=c*s.prod(s.factorial2(j-1) for j in powers)
    return s.expand(total)
a=s.Rational(1,2);b=s.Rational(1,3)
x=a*z+u;y=b*z+v
f=s.Matrix([t*t-av(t*t,[z,u,v]) for t in [x,y]])
d=x-y;var=av(d*d,[z,u,v]);V=d**4-6*var*d*d+3*var**2
F=[f.applyfunc(lambda p:av(p*(-V)**j/s.factorial(j),[u,v])) for j in range(3)]
Q=[sum((F[i]*F[j-i].T for i in range(j+1)),s.zeros(2)).applyfunc(lambda p:av(p,[z])) for j in range(3)]
n=s.Matrix([b*b,-a*a]);w=s.Matrix([a*a,b*b])
R.check('Q0_rank1',Q[0]==2*w*w.T)
R.check('first_order_null',(n.T*Q[1]*n)[0]==0 and Q[1]*n!=s.zeros(2,1))
P=Q[0].pinv()
diag=(n.T*Q[2]*n)[0];cross=(n.T*Q[1]*P*Q[1]*n)[0]
R.check('strict_schur',diag>cross>0)
R.save("coefficients","order i j exact",[(l,i,j,str(Q[l][i,j])) for l in range(3) for i in range(2) for j in range(2)])
R.say('n',n,'nQ2n',diag,'nQ1Q0plusQ1n',cross,'schur',diag-cross)
R.metric('schur_exact',str(diag-cross))
R.done()
