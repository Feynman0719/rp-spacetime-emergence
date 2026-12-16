"""Check the published calculations using exact arithmetic and the final text."""
from fractions import Fraction as F
from math import factorial as fac
from itertools import product,combinations
from decimal import Decimal as D
from catalogue import *
def bodies():
    ans={}
    for t in ['U',*['K-'+g for g in GROUPS]]:
        for s in src(t).read_text().split(r'\topic{')[1:]:
            key=s.split('}',1)[0]
            assert key not in ans
            ans[key]=s
    return ans
def require(s,*args):
    for a in args:assert a in s,(s[:39],a)
def editorial(b):
    for n in ('U.0','U.6'):
        require(b[n],'V.4','G17','V.5b','discriminating power','physical content','letters')
    require(b['U.6'],'Only after applying the HSMI theorem','distinct from $t$')
    require(b['I.R1'],'independent Lemma I.R6','three-dimensional','lattice',r'\pi/4',r'$B_3$','adapting the method')
    require(b['I.R6'],'Lemma I.R6','adapts Qiu',r'\beta',r'\frac{a r^d}{(a+r)^{d+2}}','2611.35889')
    require(b['I.R7'],'Start with a nonorthogonal pair',r'45^\circ')
    require(b['I.4'],r'\|F_j-\theta F_j\|_{L^2}\longrightarrow0',r'\|b-\theta b\|_2','without a star','Reverse implication')
    require(b['I.2'],r'|\sigma|\le s_i+s_j','total test weight','eq:fourroots','eq:lower','Power criteria',r'r^{8-M+2(\sigma-s_i-s_j)}',r'r^{8+4a+2\sigma-M}')
    require(b['II.1'],'Rows two and three','opposite sides','mixing')
    require(b['II.2a'],'unverified for general interacting theories','Criterion II.2a')
    require(b['II.2b'],'non-strict','complex functions','integral remainder')
    require(b['II.2c'],'-17/5184','(1/81+1/64)(j+1)!',r'\mu_j=(j+1)/3','P_m(4',r'j!R^{-j}',r'2(2m-1)!!(2/d)^{3m}')
    require(b['III.1'],'binary divergence in U.4b','d(t_j)=o(t_j)')
    require(b['III.4c'],'tabularx','(1) Vacuum','(2) Normal commutation','(3) Modular covariance','Prop.','2.4','2.11','graph core','restricted')
    require(b['V.4'],'compatibility check','already obtained in G17')
    require(b['V.5b'],'discriminatory power','physical content')
    require(b['V.5c'],'Corollary 9.2','spacelike-cone intersections')
    citations=(ROOT/'CITATION_CHECK.md').read_text()
    require(citations,'funct-an/9406005v2','1505.01759v3','math/0111019v2','math/0412061v3','math/0208233v2','2611.35889v1','(2.19)','(2.5)','(1.4)','(21)','(2.1)','strict')
def swaps(b):
    data=[("XYdDAB",[1],"dDXYAB"),("dXYABD",[3,2],"dDYXBA"),("XYdABD",[1,3,2],"dDXABY")]
    for s,moves,out in data:
        require(b['II.1'],s.replace('d',"d'"),out.replace('d',"d'"),','.join('b_'+str(n)for n in moves))
        mixed=False
        for n in moves:
            i=n-1
            a,c=s[i:i+2],s[i+2:i+4]
            mixed|=any(len(set(x)&set('XYd'))==1 for x in (a,c))
            s=s[:i]+c+a+s[i+4:]
        assert s==out and mixed
def green():
    # Compute pairings independently from color words using inversions.
    def moment(seq,pos):
        total=F(0)
        for w in product((0,1),repeat=4):
            sign=(-1)**sum(w[i]>w[j] for i,j in combinations(range(4),2))
            for pairs in (((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))):
                term=F(sign,4)
                for i,j in pairs:
                    term*=F(int(w[i]==w[j]),(pos[seq[i]]-pos[seq[j]])**2)
                total+=term
        return total
    for k in range(33):
        s=F(k,32);pos=dict(zip('ABCD',[1,2,-1,-2-s]))
        f=moment('ABCD',pos)-moment('CABD',pos)
        assert f==F(1,9)/(3+s)**2-F(1,4)/(4+s)**2
        if k==0:assert f==F(-17,5184)
        # Series for 1/(a+h)^2 obtained by convolution of two geometric series.
        prev=None
        for j in range(33):
            def d(a):
                return fac(j)*sum((-1)**i/a**(1+i)*(-1)**(j-i)/a**(1+j-i)for i in range(j+1))
            m=(F(1,81)+F(1,64))*fac(j+1)/3**j
            assert abs(d(3+s)/9-d(4+s)/4)<=m
            if prev is not None:assert m/prev==F(j+1,3)
            prev=m
    # Partial matching polynomial by deleting the final vertex.
    H=[[1],[1]]
    for n in range(2,33):
        row=H[-1]+[0]*(n//2+1-len(H[-1]))
        for l,c in enumerate(H[-2]):row[l+1]+=(n-1)*c
        H.append(row)
        if n%2==0:
            assert row==[F(fac(n),fac(n-2*l)*2**l*fac(l)) for l in range(n//2+1)]
def independent(b):
    # B4 cosines, spin powers from Chebyshev polynomials, and the recut exponents.
    normals=[(1,0,0,0),(1,-1,0,0),(0,1,-1,0),(0,0,1,-1)]
    dot=lambda x,y:sum(a*c for a,c in zip(x,y))
    for i,j in combinations(range(4),2):
        x,y=normals[i],normals[j];cs=F(dot(x,y)**2,dot(x,x)*dot(y,y))
        m=4 if (i,j)==(0,1)else 3 if i+1==j else 2
        val={2:2*cs-1,3:4*(-F(1,2))**3+F(3,2),4:8*cs**2-8*cs+1}[m]
        assert (m!=3 or (dot(x,y)<0 and cs==F(1,4))) and val==(1 if m==3 else -1)
    require(b['U.1'],'4,2,2,3,2,3','-,-,-,+,-,+')
    for M in range(8,65,8):
        for a in range(M//4):
            for si,sj in product([F(0),F(1,2),F(1)],repeat=2):
                for w in range(-int(2*(si+sj)),int(2*(si+sj))+1):
                    exp=8+4*a+w-M
                    assert exp<=4+w
                    assert exp-(4+4*a)+4-2*(si+sj)==8+w-2*(si+sj)-M<=0
    # Legendre gap in V.3b.
    x=[F(1),F(1,2)]
    for j in range(1,15):x.append(((2*j+1)*x[-1]/2-j*x[-2])/(j+1))
    assert x[7]==max(x[3::2])==F(457,2048)
    assert 4*(x[15]**2+x[14]**2-x[14]*x[15])<3*x[7]**2
    assert 1-2*x[7]==F(567,1024)
    require(b['V.3b'],'457/2048','567/1024')
    # Compare the retained cross-part tabulations at their declared precision.
    rows=table(OLD/'qa/coefficients.tsv')
    assert len(rows)==20
    for r in rows:
        val=D(r['stored']);printed=D(r['printed']);unit=D(r['last printed unit'])
        assert abs(val-printed)<=unit/2
        if r['part']=='II-body':
            assert r['printed'] in b['II.4']
        else:
            line=src('T-'+r['part']).read_text().splitlines()[int(r['line'])-1]
            assert printed in [D(s) for s in re.findall(r'(?:\d+\.\d+|\.\d+|\d+)',line)],(r,line)
    for s in ['2 & 4 & 1','2.43131 & 4 & 1','0.90183 & 4 & 1']:require(b['II.4'],s)
def run():
    b=bodies()
    editorial(b);swaps(b);green();independent(b)
    for key,word in [('U.6','Only after applying the HSMI theorem'),('I.4',r'\|F_j-\theta F_j\|_{L^2}\longrightarrow0'),('I.2','eq:fourroots'),('I.R7','Start with a nonorthogonal pair'),('II.2c','-17/5184'),('III.4c','graph core')]:
        modified=b.copy()
        modified[key]=b[key].replace(word,'')
        try:editorial(modified)
        except AssertionError:continue
        raise AssertionError('Undetected missing correction '+key)
    print('Six in-memory omissions of review corrections rejected.')
    print('Review markers, three exchange permutations, normal pairs, scaling, Legendre gap and 20 transferred values checked.')
    print('Green p=2 exact contractions at 33 points, derivatives 0-32 and partial matching coefficients through 32 slots checked.')
if __name__=='__main__':run()
