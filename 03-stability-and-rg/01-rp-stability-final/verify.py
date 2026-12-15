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
check(tots==sc['total']=={'checks':23,'tables':13,'rows':512},'aggregate '+str(tots))
import math
x=S.symbols('x',real=True)
c=(2+x*x)/(2*(1+x*x));s=x*x/(2*(1+x*x));b=x/(2*(1+x*x))
G=S.Matrix([[c,b],[b,s]])
H=S.diag(1,-1)*G;K=S.Matrix([[0,1],[1,0]])*G
check(S.simplify(H.det()+x*x/(4*(1+x*x)))==0 and H.det()==K.det()
      and S.simplify(H.trace()-1/(1+x*x))==0 and S.simplify(K.trace()-x/(1+x*x))==0,'rank two determinants and traces')
for j in range(1,6):
    v=S.Matrix([(-1)**(i//2)*S.binomial(j,i//2) if i%2==0 else 0 for i in range(2*j+1)])
    W=S.Matrix(2*j+1,2*j+1,lambda i,k:S.Rational(1,(i+k+1)) if (i+k)%2==0 else 0)
    assert W.det()>0 and (v.T*W*v)[0]/v.dot(v)<=S.Rational(j+1,4**j)
print('PASS moment conditioning examples, degrees 2 through 10')
def co(i):return float(i)
check(all(abs(co(u['slope'])-({'negative':2}.get(u['target'],1)))<1e-4
          for u in tab('free/fits.csv') if co(u['cutoff'])==1e-4),'speed fits')
check(all(co(u['shell_bound'])>=co(u['residual']) for u in tab('free/levels.csv')),'level-set bounds')
check(all(abs(co(u['lag36'])-co(u['peak']))<1e-14 for u in tab('mix/opt.csv')),'48 independent real-axis checks')
g=tab('tubes/spikes.csv')[-1]
check(co(g['monotonicity_gap'])>0 and abs(co(g['rotation_gap'])-math.exp(-1)/48)<.0001,'Stieltjes and angular countersequence')
check(all(co(g['d18'])>0 and co(g['max_ratio'])<.75 for g in tab('tubes/boxes.csv')),'positive sampled defects')
row=tab('light/light.csv')[-1]
check(co(row['ir_gap'])>.149 and co(row['h'])<1e-11 and co(row['error'])<1e-13,'light pole and infrared metric')
w=[S.Integer(1),-S.Rational(2,5),S.Rational(1,15)]
psi=sum(2*x/S.pi * a*a*t/(a*a+x*x)**2 for a,t in enumerate(w,1))
check(S.integrate(x*psi,(x,-S.oo,S.oo))==S.Rational(2,5) and S.limit(psi*x**6,x,S.oo)==0 and sum(map(abs,w))==S.Rational(22,15),'exact first moment and tail of three-scale test')
import numpy as np
base=np.eye(4)
D=[base[0]]+[(base[i]-base[i+1])/np.sqrt(2.) for i in range(3)]
W=np.array([[1.,.2,-.1,0],[0,1,.3,.1],[0,0,1.,-.25],[0,0,0,1]])
refs=[np.linalg.solve(W,(base-2*np.outer(n,n)).dot(W)) for n in D]
def residual(A):return np.hstack([(T.T.dot(A).dot(T)-A).ravel() for T in refs])
def unit(A):return A/np.linalg.norm(A)
basis=[unit(np.outer(i,j)+np.outer(j,i)) for l,i in enumerate(base) for j in base[l:]]
sv=np.linalg.svd(np.stack([residual(b) for b in basis],axis=1),compute_uv=False)
check(sv[-1]<1e-13 and sv[-2]>.1,'conjugated B4: one invariant line')
X=unit(W.T.dot(W))
for eps in [1.e-6,.02,.2]:
    Y=unit(X+eps*np.diag([.2,.1,.6,.8]))
    bd=np.sqrt(2)*(np.linalg.norm(residual(X))+np.linalg.norm(residual(Y)))/sv[-2]
    check(np.linalg.norm(X-Y)<=bd and np.linalg.norm(np.linalg.solve(X,Y)-base,2)<=bd/np.linalg.eigvalsh(X)[0],'singular value comparison, perturbation '+str(eps))
u=S.eye(4);u[1,0]=S.Rational(1,100)
R=S.diag(-1,1,1,1);T=u*R
check(T*T==S.eye(4) and (T*R)**10000==S.eye(4)+10000*(u-S.eye(4)),'noncompact shear, exact integer power')
print('Post-run checks complete.')
