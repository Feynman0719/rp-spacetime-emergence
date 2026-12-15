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
check(tots==dict(checks=20,tables=20,rows=1695)==sc['total'],'20 suite checks, 1695 observations in 20 tables')
import math
def slope(x,y):
    X=list(map(math.log,x));Y=list(map(math.log,y));xm=sum(X)/len(X);ym=sum(Y)/len(Y)
    return sum((a-xm)*(b-ym) for a,b in zip(X,Y))/sum((a-xm)**2 for a in X)
r=tab('scan/defects.csv')
k=tab('scan/slopes.csv')
for row in k:
    f=[x for x in r if (x['name'],x['side'])==(row['name'],row['side'])][-6:]
    for j,fld,power in [('h','h_slope',1),('d','d_tail_atom',2)]:
        if row[fld]=='NA':continue
        a=slope([float(v['delta']) for v in f],[float(v[j+row['spin']]) for v in f])
        checkfit=abs(a-float(row[fld]))<1e-10 and abs(a-power)<.0018
        if not checkfit:raise ValueError(row)
check(len(k)==36 and len(r)==156,'independent regression (36 h and 6 atomic d slopes)')
b={(x['name'],x['spin']):x for x in tab('bounds/envelopes.csv')}
check(all(float(b[x['name'],s]['dyadic_lower'])<float(x['h'+s])/float(x['tau'])<float(b[x['name'],s]['upper']) for x in r for s in 'SDF'),'468 compressed h/tau values within dyadic and moment bounds')
check(all(max(float(x[k]) for k in 'SDF')<0 for f in ['translated','pole_gap'] for x in tab('check/'+f+'.csv')),'102 negative translated scalar, spin-average and transverse tests')
s,E=S.symbols('s E',positive=True)
base=[1/(2*(s+E)),-(s*s+s*E+E*E)/(2*(s+E))]
for k,goal in enumerate([1/(4*s*E*(s+E)**3),1/(4*(s+E)**3)]):
    check(S.simplify(S.diff(base[k],s,E)/(4*s*E)-goal)==0,'exact squared-denominator pulse moment q^'+str(2*k+2))
G=[S.kronecker_product(msigma(1),S.eye(2))]+[S.kronecker_product(msigma(2),msigma(j)) for j in (1,2,3)]
check(all(a*b+b*a==2*int(i==j)*S.eye(4) for i,a in enumerate(G) for j,b in enumerate(G)),'Euclidean Clifford relations')
X,m,c=S.symbols('X m c',real=True)
P=(c*m*S.eye(4)+S.I*X*G[1])*G[0]
check(P.H==P and P**2==(X**2+c**2*m**2)*S.eye(4),'Dirac residue involution at saturation, contraction otherwise')
check(all(abs(float(x['error']))<1e-11 for x in tab('check/frames.csv')),'index-frame mismatch analytic block')
print('PASS all post-run checks')
