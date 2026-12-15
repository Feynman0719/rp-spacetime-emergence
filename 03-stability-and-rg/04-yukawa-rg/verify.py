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
check(tots=={'checks':22,'rows':18459,'tables':20}==sc['total'],'empirical counts '+str(tots))
import numpy as np, math
r,h=S.symbols('r h',positive=True)
f=2/(r*(1+r)**2)
v=2/(r*(1+r)); b=1+v+f
F=2*(r-1)*f/3
G=(1+r)/r+4/(3*(1+r)**2)
C=2*b+3*F
check(S.cancel((1-r**2)/r-r*F+(r-1)*G)==0 and G.subs(r,1)==S.Rational(7,3) and C.subs(r,1)==5,'velocity and coupling coefficients')
check(S.cancel(b-(3*r+2*r**2+r**3+4)/(r*(1+r)**2))==0,'unscaled Yukawa vertex plus legs')
w=(1+S.sqrt(145))/72
check(S.simplify(1+w-36*w**2)==0,'positive isotropic quartic ratio')
D=tab('flow/trajectory.csv'); E=tab('kernel/defects.csv')
def col(d,k):return np.array([float(p[k]) for p in d])
def sel(d,x):
    return [p for p in d if p['eps']==x['eps'] and p['r0']==x['r0'] and float(p['s'])>=3]
err=[]
for p in tab('flow/fit.csv')+tab('kernel/slopes.csv'):
    rows=sel(D,p) if 'observable' in p else [q for q in sel(E,p) if q['scheme']==p['scheme']]
    x=col(rows,'t')
    if not float(p['eps']):x=np.log(x)
    z=np.log(abs(col(rows,p.get('observable',p.get('part')))))
    err.append(abs(((x-x.mean())*(z-z.mean())).sum()/((x-x.mean())**2).sum()+float(p['measured'])))
check(max(err)<1.e-10,'all %d fitted slopes from raw tables'%len(err))
check(max(abs(col(D,'vb')/col(D,'vf')-col(D,'r')))<1.e-13 and
      max(abs(col(D,'g')**2/(8*math.pi**2*col(D,'vf')**3)-col(D,'y')))<1.e-13,'unit invariants')
check(np.max(abs(col(D,'Zb')-np.exp(-2*col(D,'s'))))<1.e-14 and np.min(col(D,'sigma2'))>.75,'Zb and conditioning')
check(np.max(abs(col(E,'hfp')-col(E,'hfm')))<1.e-12 and np.max(abs(col(E,'dfp')-col(E,'dfm')))<1.e-12,'two independently assembled charge sectors')
check(max(abs(col(E,'delta')-np.maximum.reduce([col(E,k) for k in 'hb db dfp hfp dfm hfm'.split()])))<1e-14,'combined defect')
for p in D:
    if p['r0']=='1.0':continue
    assert abs(float(p['gap']))<=30*float(p['h_gap_test']) and abs(float(p['gap']))<=10*float(p['Lshell'])
check(True,'analytic unit-gap bound and kinetic loss on grid')
I=tab('flow/integrals.csv')
for e in ('0.0','0.1','1.0'):
    q=[a for a in I if a['r0']=='1.4' and a['eps']==e]
    assert np.all(np.diff(col(q,'I_dt'))>=0) and np.all(np.diff(col(q,'I_y_dt'))>=0)
    assert abs(float(q[-1]['I_y_dt'])-.36850711491)<1.e-9
check(True,'integrals at s=9 in the three flows')
check(all(float(p['ratio_hi_est'])<float(p['analytic_strict_upper']) for p in tab('check/artifact.csv')),'large-time sign at isotropy')
print('ARCHIVE AUDIT COMPLETE')
