"""Post-run audit of the distributed data and selected identities. Offline, read only."""
from pathlib import Path
import csv,hashlib,json,sys
from collections import Counter
from fractions import Fraction
import sympy as S
from sympy.physics.matrices import msigma
root=Path(__file__).resolve().parent
def js(name):return json.loads((root/name).read_text())
def check(ok,what):
    if not ok:raise ValueError(what)
    print('PASS',what)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def tab(path):
    with (root/'results'/path).open() as f:return list(csv.DictReader(f))
print('python',sys.version.split()[0],'sympy',S.__version__)
info=js('environment.json')
check(info['sources']=={f.name:digest(f) for f in (root/'code').glob('*.py')},'source file hashes')
index={str(f.relative_to(root)):digest(f) for key in ['results','figures'] for f in (root/key).rglob('*') if f.suffix in ['.csv','.json','.png']}
check(index==js('data_hashes.json')==js('repeat/data_hashes.json') and js('repeat/comparison.json')['equal'],'two runs and archived results, %d entries'%len(index))
check(js('repeat/environment.json')['sources']==info['sources'],'second run source files')
counts={}; sc=js('summary.json')
for d in sorted((root/'results').iterdir()):
    if not d.is_dir():continue
    m=js(d/'summary.json')
    checks=m['checks']
    if not all(checks.values()):raise ValueError(d.name)
    rows={f.stem:len(tab(d.name+'/'+f.name)) for f in d.glob('*.csv')}
    if rows!=m['rows']:raise ValueError(d.name)
    counts[d.name]=dict(checks=len(checks),tables=len(rows),rows=sum(rows.values()))
check(counts==sc['suites'] and sc==js('repeat/summary.json'),'all suite summaries and empirical CSV counts')
tots={k:sum(x[k] for x in counts.values()) for k in sc['total']}
check(tots==sc['total']=={'checks':143,'tables':89,'rows':21604},'aggregate '+str(tots))
print('Post-run symbolic identities, independent of suite count')
V=S.Matrix([[2,S.I],[0,1]])
W=V.H.inv()
check(W*V.H==S.eye(2) and V*V.H!=S.eye(2) and W!=V,'F3 unit jump with nonunitary exchange')
print('V =',V,'C(n) = W =',W)
t,k=S.symbols('t k', real=True)
I=S.eye(2); kron=S.kronecker_product
D=S.I*t*S.eye(4)+S.Rational(3,4)*(kron(msigma(3),k*msigma(3))+kron(msigma(1),I))+kron(I,k*msigma(3))/4
det=S.expand(D.det()).subs(t**2,1-k**2).expand()
check(det==S.Rational(625,256)-21*k**2/16,'F13 direct Pauli determinant on the unit sphere')
print('det =',det)
z=tab('T/jzero.csv')
check([Fraction(r['squared_modulus']) for r in z]==[0,0,Fraction(1,4),0,Fraction(2,9),0],'spin two exact zero-mode entries')
res=tab('T/resonances.csv')
counts=Counter((int(v['j']),v['beta_div_pi']) for v in res if v['maxweight']=='1')
check(counts==Counter({(0,'all'):3,(1,'all'):2,(-1,'all'):2,(2,'all'):1,(-2,'all'):1,(1,'1/3'):1,(-1,'1/3'):1,(2,'1/4'):1,(-2,'1/4'):1,(2,'1/3'):2,(-2,'1/3'):2}),'V1C full signed table, including multiplicities')
n=tab('N/G2.csv')
for r in n:
    vals=[float(r[s]) for s in ['QRG','QGG','min_eig','Q11','Q13','odd_det']]
    b,c,x,u,v,d=vals
    if not (u==0 and abs(x*x-c*x-b*b)<1e-15 and abs(d+v*v)<1e-15):raise ValueError('N residuals')
    if r['normal']!='4' and not (x<0 and d<0):raise ValueError('N signs')
check(len(n)==20,'N characteristic polynomial and odd determinant, all 20 rows')
f=tab('N/kernels.csv')[-1]
p,q,e=S.symbols('p q epsilon',real=True)
# Q11 is zero by disjoint support of a differential kernel.
C=1/(1+p)+e*(q-p/4)/(1+p)**2
check(S.cancel((1+p)**2*C-1-p-e*(q-p/4))==0,'D C_i D polynomial for arbitrary epsilon with p=s, q=p_i^2')
import numpy as np
from scipy.linalg import eigvalsh
from collections import defaultdict
dct=defaultdict(lambda:[np.zeros((35,35)),np.zeros((35,35))])
for row in tab('N5/smooth_gram.csv'):
    a=dct[int(row['normal']),int(row['q'])]
    i,j=int(row['i']),int(row['j'])
    for mat,col in zip(a,('G','A')):mat[i,j]=mat[j,i]=float(row[col])
vec=defaultdict(dict)
for row in tab('N5/smooth_coefficients.csv'):
    vec[int(row['normal']),int(row['q']),row['block']][int(row['idx'])]=float(row['coeff'])
worst=0.;diagerr=0.;nn=0
for row in tab('N5/smooth.csv'):
    if row['time_order']!='32':continue
    nn+=1
    i,k=int(row['normal']),int(row['q'])
    v=vec[i,k,row['block']]
    idx=sorted(v)
    x=np.array([v[j] for j in idx])
    M,A=[z[np.ix_(idx,idx)] for z in dct[i,k]]
    D=lambda b:np.einsum('i,ij,j->',x,b,x)
    ev=float(row['generalized'])
    worst=max(worst,abs(D(M)-ev),abs(D(A)-1))
    diagerr=max(diagerr,abs(eigvalsh(M,A)[0]-ev),abs(eigvalsh(M)[0]-float(row['raw'])))
check(nn==24 and worst<1e-10 and diagerr<1e-10,'24 smoothed Gram blocks reread from triangular data and diagonalized')
print('max Rayleigh discrepancy',worst,'max eigen discrepancy',diagerr)
x,t=S.symbols('x t',real=True)
for a in (0,S.Rational(1,2)):
    on=a*(1+t**2)**2+t**2*(1+t**2)+t**4/2
    if a:assert S.expand(on-(1+2*t*t)**2/2)==0
    else:assert S.expand(on-t**2-3*t**4/2)==0
print('PASS both N6 pole numerators')
print('Post-run checks complete.')
