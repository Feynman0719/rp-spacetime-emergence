"""Three versus three at the middle gap of the six ordered times.
One-dimensional reversible reset model. Independent generator lift and
chronological event enumeration. The signs are tests of the argument,
not a test that sharp sixth moments follow from its 4D axioms.
"""
from bench import *
from math import factorial,comb
from fractions import Fraction
from functools import lru_cache
from scipy.linalg import expm
from scipy.special import roots_legendre
from itertools import product, combinations
R=Run('N4-median',853217)
np.seterr(over="ignore",divide="ignore",invalid="ignore")
def chain(n):
    x,w=roots_legendre(n)
    v=np.tile((x+3)/2,2)
    signs=np.repeat([-1.,1.],n)
    p=np.tile(w/4,2)
    Q=np.outer(v,p*v)/(p@v)-np.diag(v)
    return Q,p,signs
def lift(Q,p,sig,a):
    """On the past filter y, dy/dt=sign-a*y; monomials up to degree 6."""
    n=len(p)
    eye=np.eye(n)
    L=np.zeros((n*7,n*7)); Y=L.copy()
    st=np.zeros(n*7); st[:n]=p
    for j in range(7):
        idx=slice(j*n,(j+1)*n)
        L[idx,idx]=Q-j*a*eye
        if j:
            prev=slice((j-1)*n,j*n)
            L[prev,idx]=j*np.diag(sig)
            st[idx]=np.linalg.solve(j*a*eye-Q.T,j*sig*st[prev])
            Y[idx,prev]=eye
    assert norm(st@L)<1.e-11*(1+norm(st))
    return L,st,Y
def gen(Q,p,sig,a,s,eps,n):
    L,st,Y=lift(Q,p,sig,a)
    S=s*np.eye(len(st))-L
    prop=np.linalg.solve(S,s*np.eye(len(st)))
    w=st@Y
    v=None
    for j in range(2,7):
        w=w@prop@Y
        if j==3:v=w[:len(p)]/p
    allu=sum(w[:len(p)])
    G=s*np.eye(len(p))-Q
    m=np.linalg.solve(G,s*v)
    b=-(v*p)@m
    long=-(v*p)@expm(-2*eps*G)@m
    mask=np.ones(len(p))
    # Two-sided sixth averages for the auxiliary two-copy inequality
    # y(t) is a reversed version of U(t).
    B=expm(L*(2*eps))
    A6=0.; A33=0.
    for i in range(7):
        h=np.zeros_like(st)
        h[(6-i)*len(p):(7-i)*len(p)]=mask
        term=(st@np.linalg.matrix_power(Y,i))@B@h
        A6+=comb(6,i)*term/64
        if i==3:A33=term
    f=st[6*len(p):].sum()
    return allu,b,long,f,A6,A33
def events(Q,p,sig,a,s):
    """Six ordered observation times with 5 independent Exp(s) gaps.
    Insert 6 earlier (V) or later (U) sign sources in all possible orders.
    Integrate each gap by a resolvent. No lift to the filter state here.
    """
    eye=np.eye(len(p))
    @lru_cache(None)
    def res(opened,inner):
        rate=a*opened+inner*s
        return np.linalg.solve(rate*eye-Q,eye)
    def seq(code):
        @lru_cache(None)
        def rec(i,left,right):
            if i==6 and not left+right:return np.ones(len(p))
            z=np.zeros(len(p))
            if left<code[i:].count('V'):
                z+=sig*rec(i,left+1,right)
            if right:
                z+=right*sig*rec(i,left,right-1)
            if i<6:
                if code[i]=='U':
                    z+=rec(i+1,left,right+1)
                elif left:
                    z+=left*rec(i+1,left-1,right)
            return z if (i,left,right)==(0,0,0) else res(left+right,int(0<i<6))@z
        return float((p@rec(0,0,0))*s**5)
    return [seq(''.join('V' if j<3 and m&(1<<j) else 'U' for j in range(6))) for m in range(8)]
def constants():
    total={k:0 for k in range(1,4)}
    out=[]
    for r in range(1,4):
        for subset in combinations(range(1,4),r):
            ii=(0,)+subset+(7,)
            blocks=[j-i-1 for i,j in zip(ii,ii[1:])]
            c=720
            for b in blocks:c//=factorial(b)
            total[r]+=c
            out.append([''.join(map(str,subset)),r,':'.join(map(str,blocks)),c])
    return out,total
c,tot=constants()
R.save('words','slots count blocks coefficient',c)
R.say('word costs',tot)
R.check('simplex',len(c)==7 and min(tot.values())>0)
allrows=[]; errrows=[]; two=[]; bounds=[]
for n in [1,2,4,8,12]:
    Q,p,sig=chain(n)
    for a in [0.5,1.,2.]:
        for s in [.125,.5,2.,8.,32.]:
            eps=1./(4*s)
            x,b,long,u6,w6,t33=gen(Q,p,sig,a,s,eps,n)
            y=events(Q,p,sig,a,s)
            e1=abs(x-y[0])/max(x,1.e-15)
            e2=abs(b+y[-1])/max(-b,1.e-15)
            assert x>0 and b<0
            # expansion of the three X-Y substitutions, Y=U+V
            delta=[]
            for idx in range(1,8):
                val=sum(v for k,v in enumerate(y) if k&idx==k)
                delta.append(val*(-1)**(idx.bit_count()+1))
            e3=abs(sum(delta)-x+b)/x
            D=(720*x)**(1/6)/s
            m=u6**(1/6)
            z=2*m # Minkowski upper bound on ||U+V||_6
            num=720*(x-b)/s**6
            den=sum(tot[k]*(z/s)**k*D**(6-k) for k in tot)
            for j in range(1,8):
                k=j.bit_count()
                co=next(o[-1] for o in c if sum(1<<(int(k0)-1) for k0 in o[0])==j)
                val=720*abs(delta[j-1])/s**6
                bound=co*(z/s)**k*D**(6-k)
                bounds.append([n,a,s,j,val,bound,val/bound])
            allrows.append([n,a,s,eps,x,b,long,b-long,y[0],-y[-1],D,num,den,num/den])
            errrows.append([n,a,s,e1,e2,e3])
            two.append([n,a,s,u6,w6,t33,(u6+t33)/2])
R.save('resolvent','n a s eps allU replaced long short allU_events replaced_events D change upper fraction',allrows)
R.save('diff','n a s err_D6 err_B err_expand',errrows)
R.save('copies','n a s single mean6 cube_cube pair_upper',two)
R.save('cost','n a s code absolute upper fraction',bounds)
ee=[R.metric(k,max(v[j] for v in errrows)) for j,k in enumerate(['d6_err','b_err','exp_err'],3)]
R.metric('max_word_fraction',max(v[-1] for v in bounds))
R.check('two_methods',max(ee)<5.e-12)
R.check('long_gap_minus_rp',all(r[5]<r[6]<0 and r[7]<0 for r in allrows))
R.check('substitution',all(0<=r[-1]<=1 for r in allrows+bounds))
R.check('two_copy_inequality',all(0<r[4]<=r[6]+1.e-12 for r in two))

# Independent exact rational example, single rate a=1, s=2.
# The even/odd sign resolvent is scalar. Each sign insertion flips parity.
def exact(code):
    @lru_cache(None)
    def rec(i,l,r,odd):
        if i==6 and not l+r:return Fraction(int(odd==0))
        ans=Fraction()
        if l<code[i:].count('V'):ans+=rec(i,l+1,r,1-odd)
        if r:ans+=r*rec(i,l,r-1,1-odd)
        if i<6:
            if code[i]=='U':ans+=rec(i+1,l,r+1,odd)
            elif l:ans+=l*rec(i+1,l-1,r,odd)
        if i+l+r:ans/=l+r+2*int(0<i<6)+Fraction(3,2)*odd
        return ans
    return 32*rec(0,0,0,0)
fr=[]
for m0 in range(8):
    code=''.join('V' if j<3 and m0&(1<<j) else 'U' for j in range(6))
    z=exact(code)
    q=events(*chain(1),1.,2.)[m0]
    fr.append([code,str(z),float(z),q,abs(q-float(z))])
R.save('fraction','word exact floating events error',fr)
R.check('exact',max(v[-1] for v in fr)<1.e-14)
R.done()

