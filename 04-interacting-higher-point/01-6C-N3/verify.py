"""Read-only independent audit of the archived signed forms. No main code imports."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import csv, sys, json, math, hashlib, sympy as sp
from collections import defaultdict
getcontext().prec=55
base=Path(__file__).resolve().parent
def check(cond,msg):
    if not cond:raise AssertionError(msg)
    print('PASS',msg)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def js(s):return json.loads((base/s).read_text())
def data(s):
    with (base/'results'/s).open() as f:return list(csv.DictReader(f))
def cmp(x,y,tol='2.e-12'):
    x,y=D(x),D(y)
    return abs(x-y)<=D(tol)*max(D(1),abs(y))
def select(r,*fields):return tuple(r[k] for k in fields)
print('Python',sys.version.split()[0],'Sympy',sp.__version__)
a,b=js('environment.json'),js('repeat/environment.json')
check(a['sources']==b['sources']=={p.name:sha(p) for p in (base/'code').glob('*.py')},'exact source digests for both runs')
check(a['packages']==b['packages'] and a['threads']==b['threads']==1,'single-thread manifests and package versions')
files={str(p.relative_to(base)):sha(p) for d in ['results','figures'] for p in (base/d).rglob('*') if p.suffix in ('.csv','.png','.json')}
check(len(files)==56 and files==js('data_hashes.json')==js('repeat/data_hashes.json') and js('repeat/comparison.json')['equal'],'all 56 archived CSV, JSON and PNG digests')
report=js('summary.json')
check(report==js('repeat/summary.json'),'run counts match')
for tag,vals in report['suites'].items():
    s=js('results/'+tag+'/summary.json')
    counts={p.stem:len(data(tag+'/'+p.name)) for p in (base/'results'/tag).glob('*.csv')}
    check(counts==s['rows'] and all(s['checks'].values()) and vals==dict(tables=len(counts),rows=sum(counts.values()),checks=len(s['checks'])),tag+' assertions and row counts')
check(report['total']==dict(checks=167,tables=46,rows=20269),'complete suite totals')
def witness(paths):
    G=defaultdict(dict);A=defaultdict(dict);co=defaultdict(dict)
    if paths=='continuous':
        key=('normal','q');gfile='smooth_gram';cfile='smooth_coefficients';gk='G';ak='A';ck='coeff'
        goals={(r['normal'],r['q'],r['block']):D(r['generalized']) for r in data(paths+'/smooth.csv') if r['time_order']=='32'}
    else:
        key=('normal','kappa');gfile='gram';cfile='coefficients';gk='reflected';ak='ordinary';ck='coefficient'
        goals={(r['normal'],r['kappa'],r['block_0_is_schur']):D(r['generalized']) for r in data(paths+'/selected.csv')}
    for r in data(paths+'/'+gfile+'.csv'):
        k=select(r,*key);i,j=int(r['i']),int(r['j'])
        G[k][i,j]=G[k][j,i]=D(r[gk]);A[k][i,j]=A[k][j,i]=D(r[ak])
    for r in data(paths+'/'+cfile+'.csv'):
        k=select(r,*key,'block')
        co[k][int(r['idx'])]=D(r[ck])
    check(set(co)==set(goals),paths+' all optimized vectors available')
    errs=[]
    for key,v in co.items():
        g=G[key[:-1]];a=A[key[:-1]]
        if key[-1]=='0':v[0]=-sum(x*g[i,0] for i,x in v.items())
        def dot(m):return sum(m[i,j]*u*w for i,u in v.items() for j,w in v.items())
        num,den=dot(g),dot(a)
        if not (num<0 and den>0 and cmp(num/den,goals[key])):raise ValueError((key,num,den,goals[key]))
        errs.append(abs(num/den-goals[key]))
    check(True,'%s %d independent Decimal Rayleigh quotients, max absolute error %.5g'%(paths,len(errs),max(errs)))
witness('continuous');witness('vertex')
for x in data('vertex/exact_null_rows.csv'):
    for g,y,j,k in [('QXX','QYY','QXY','det22'),('Q11','Q33','Q13','det13')]:
        det=D(x[g])*D(x[y])-D(x[j])**2
        if D(x[g])!=0 or not (det<0 and abs(det/D(x[k])-1)<D('2e-14')):raise ValueError(x)
check(True,'16 negative 2x2 determinants with analytic zero rows')
# All roots are real for the symmetric matrix. Descartes variations give inertia exactly.
forms=defaultdict(lambda:sp.zeros(35))
for r in data('moment/wick_rational.csv'):
    i,j=int(r['i']),int(r['j']);B=forms[r['law']]
    B[i,j]=B[j,i]=sp.Rational(r['reflected'])
def changes(C):
    vals=[v>0 for v in C if v]
    return sum(int(x!=y) for x,y in zip(vals,vals[1:]))
for r in data('moment/inertia.csv'):
    dim=int(r['size']);M=forms[r['law']][:dim,:dim]
    d=sp.ilcm(*[v.q for v in M]);c=(d*M).charpoly().all_coeffs()
    plus=changes(c);minus=changes([(-1)**j*y for j,y in enumerate(c)])
    if [plus,minus,dim-plus-minus]!=[int(r[f]) for f in ('positive','negative','zero')]:raise ValueError(r)
check(True,'all 16 exact signatures by characteristic polynomials, independent of symmetric elimination')
for r in data('contact/contact_rp.csv'):
    a,b,c=map(D,select(r,'a','b','c'))
    B=a*c-b*b
    if B<=0 or (6*a**4+36*B)<=0 or (48*a**6+1152*a**2*B)<=0:raise ValueError(r)
check(True,'positive contact feature matrix and parity determinants')
for r in data('continuous/refinement.csv'):
    if not (D(r['support_gap'])>0 and D(r['optimized_vector_reused'])<0):raise ValueError(r)
check(True,'refined support remains strictly positive')
for r in data('escape/moments.csv'):
    if not (cmp(D(r['mean_axis']),16*D(r['mean_diagonal'])) and cmp(D(r['fourth_cumulant_axis']),256*D(r['fourth_cumulant_diagonal']))):raise ValueError(r)
check(True,'axis ratios 16 and 256')
s=sp.symbols('s',positive=True)
x=sp.symbols('x',nonnegative=True)
W=sp.Matrix([[1,1],[1,1+x],[1,(1+x)**2]])
check(sp.expand((W.T*W).det()).subs(x,1)==14 and sp.trace(W.T*W).subs(x,1)==24,'tag singular value squared = 12 - sqrt(130)')
a,b,c,f,g=sp.symbols('a b c f g')
Q=sp.exp(a*f*g+b*(f*g**3+f**3*g)+c*f**3*g**3)
def coef(i,j):return sp.diff(Q,f,i,g,j).subs({f:0,g:0}).expand()
check(coef(2,4)==48*a*b and sp.expand(coef(2,2)*coef(4,4)-coef(2,4)**2-48*a**6-1152*a**2*(a*c-b**2))==0,'formal 2/4 coefficient and determinant by differentiation')
check(sp.expand(coef(1,1)*coef(3,3)-coef(1,3)**2-6*a**4-36*(a*c-b**2))==0,'formal 1/3 determinant by differentiation')
print('VERIFIED. Numerical tests do not certify the infinite-dimensional arguments.')
