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
check(tots=={'checks':25,'rows':9882,'tables':21}==sc['total'],'empirical counts '+str(tots))
import numpy as np
r=S.symbols('r',positive=True)
W0=2*(3*r**2-1)/(1+r)**2
Ws=2*(1+r**2)*(r+2)/(3*r*(r+1)**2)
H=2*(r**2-1)/(3*r)
G=4*(4*r**2+3*r+1)/(3*(r+1)**2)+2*(r+1)/3
check(S.cancel(r*(Ws-W0-H)+(r-1)*G)==0 and G.subs(r,1)==4,'velocity identity')
check(S.cancel(4/(3*r)+H-S.Rational(2,3)*(r+1/r))==0,'charge identity')
# Exact Laurent evaluation of the first derivative in the Landau null channel
z=S.symbols('z',nonzero=True)
cos=(z+1/z)/2;sin=(z-1/z)/(2*S.I)
R=(1+cos)/2;K=-2*cos/3;L=(1+R)/2
A=-S.I*sin/2*(2*K-S.Rational(2,3))-R*(2*K+S.Rational(2,3))
B=S.I*sin/2*(2*L/3+R/2)+R*(2*L/3-(1-R)/2)
def coeff(P,k):return P.expand().coeff(z,k)
def logq(k):return S.Rational((-1)**abs(k),abs(k)) if k else 2*S.log(2)
M=[S.simplify(coeff(B,-m)+sum(coeff(A,k)*logq(k+m) for k in range(-2,3))) for m in (1,2,3)]
check(M==[S.Rational(5,144),-S.Rational(1,36),S.Rational(1,60)] and M[0]*M[2]-M[1]**2<0,'exact Landau matrix '+str(M))
def col(D,k):return np.array([float(v[k]) for v in D])
D=tab('flow/trajectory.csv')
check(max(abs(col(D,'r')-col(D,'v')/col(D,'cA')))<1e-12 and max(abs(col(D,'y')-col(D,'e')**2/(8*np.pi**2*col(D,'cA'))))<1e-13,'common unit invariants')
def slope(x,t):
    return np.sum((x-x.mean())*(t-t.mean()))/np.sum((x-x.mean())**2)
def select(R,w):return [p for p in R if p['eps']==w['eps'] and p['r0']==w['r0']]
A=tab('flow/asymptotic.csv');E=tab('kernel/defects.csv')
err=[]
for w in tab('flow/fit.csv'):
    Q=[p for p in select(A,w) if float(w['start'])<=float(p['s'])<=float(w['stop'])]
    x=col(Q,'t')
    err.append(abs(slope(x if float(w['eps']) else np.log(x),np.log(abs(col(Q,'gap'))))+float(w['measured'])))
for w in tab('kernel/slopes.csv'):
    Q=[p for p in select(E,w) if p['scheme']==w['scheme'] and 1.e-5<abs(float(p['gap']))<.004]
    err.append(abs(slope(np.log(abs(col(Q,'gap'))),np.log(col(Q,w['observable'])))-float(w['gap_slope'])))
check(max(err)<1.e-10,'refit %d exponents from archived CSV'%len(err))
check(max(abs(col(E,'deltaF')-np.maximum(col(E,'hF'),col(E,'dF'))))<1.e-15,'combined F defect')
check(all(max(abs(col(E,k+i+'p')-col(E,k+i+'m')))<1.e-12 for k in ['h','d'] for i in ['0','1','3']),'two charges, all gauges')
P=tab('check/precision.csv')
check(all(float(q['rho104'])<0 and float(q['rho148'])<0 and float(q['relative_change'])<1.e-26 for q in P),'negative high precision witnesses')
check(all(float(p['strict_ratio'])+float(p['E_uncertainty'])<-float(p['a']) for p in tab('check/tails.csv') if int(p['witness'])),'strict late loss of positivity')
check(max(max(col(tab('check/identities.csv'),k)) for k in ['Ward','BianchiL','BianchiR','gauge'])<1.e-12,'Ward, Bianchi and gauge residuals')
import subprocess
cert=subprocess.check_output([sys.executable,'-B',str(root/'certify.py')])
check(cert==(root/'certificate.log').read_bytes(),'independent integer-interval certificate: 8 negative trials')
print('ARCHIVE AUDIT COMPLETE')
