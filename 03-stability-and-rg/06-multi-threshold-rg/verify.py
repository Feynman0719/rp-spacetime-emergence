"""Read-only integrity checks, independent regressions and symbolic spot checks."""
from pathlib import Path
import sys,json,math,statistics as st,hashlib,csv
import sympy as S
D=Path(__file__).resolve().parent
def check(x,msg):
    if not x:raise AssertionError(msg)
    print('PASS',msg)
def H(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p):return json.loads((D/p).read_text())
def table(p):
    with (D/'results'/p).open() as f:return list(csv.DictReader(f))
print('Python',sys.version.split()[0],'Sympy',S.__version__)
m=js('environment.json');n=js('repeat/environment.json')
for tag,suffix in [('inputs','*.csv'),('sources','*.py')]:
    root=D/('inputs' if tag=='inputs' else 'code')
    check(m[tag]==n[tag]=={p.name:H(p) for p in root.glob(suffix)},tag+' match both run manifests')
data={str(p.relative_to(D)):H(p) for key in ['results','figures'] for p in (D/key).rglob('*') if p.suffix in ['.csv','.json','.png']}
check(js('repeat/comparison.json')['equal'] and len(data)==24 and data==js('data_hashes.json')==js('repeat/data_hashes.json'),'24 results with identical SHA-256 in both runs')
report=js('summary.json')
check(report==js('repeat/summary.json'),'same suite totals')
stats={}
for k in report['suites']:
    x=js('results/'+k+'/summary.json')
    rows={p.stem:len(table(k+'/'+p.name)) for p in (D/'results'/k).glob('*.csv')}
    check(rows==x['rows'] and all(x['checks'].values()),k+' checks and rows')
    stats[k]=dict(checks=len(x['checks']),tables=len(rows),rows=sum(rows.values()))
check(report['suites']==stats and {k:sum(t[k] for t in stats.values()) for k in report['total']}==dict(checks=22,tables=17,rows=6195),'archived row and assertion counts')
T=table('flow/tail.csv');fits=table('flow/fit.csv')
for v in fits:
    group=[x for x in T if all(x[k]==v[k] for k in ['r0','channel','eta'])]
    q=v['quantity']; e=float(v['eta'])
    X=[float(x['t']) if e else math.log(float(x['t'])) for x in group]
    slope=st.linear_regression(X,[-math.log(float(x[q])) for x in group]).slope
    theory=(7/15 if v['channel'][0]=='Y' else 3.)*(e or 1)
    if q=='eps_over_tau':theory=0
    if q in ('eps_over_tau','epsilon') and not e:theory+=1
    if abs(slope-float(v['measured']))>1e-9 or abs(theory-slope)>.000072:raise ValueError(v)
check(len(fits)==112,'112 independent log regressions against analytic exponents')
for x in table('flow/trajectory.csv'):
    d,y,t,e,R,o,h0=[float(x[k]) for k in ['gap','y','tau','epsilon','eps_over_y_gap','h_obs','h_ref']]
    A=x['channel'] in ('QF','Ypsi')
    if abs(t-abs(d)/(2*(1+d if A else 1)))>1e-12 or abs(e-y*abs(d)*R)>1e-13 or abs(h0-o)>e+1e-12:raise ValueError(x)
check(True,'all 2184 metric shifts and operator triangle bounds')
for x in table('bands/slope.csv'):
    q=[p for p in table('bands/mixture.csv') if p['spin']==x['spin'] and p['case']==x['case']][-6:]
    a=st.linear_regression([math.log(float(t['delta'])) for t in q],[math.log(float(t['h'])) for t in q]).slope
    if abs(a-float(x['exponent']))>1.e-11:raise ValueError(x)
check(True,'12 positive-mixture regressions')
r=S.symbols('r',positive=True)
w0=2/(r*(1+r)**2);w1=w0*(1+2*r)/3
CY=2*(1+w0+2/(r*(1+r)))+3*(w1-w0)
GY=(r+1)/r+4/(3*(1+r)**2)
GQ=4*(4*r**2+3*r+1)/(3*(1+r)**2)+2*(r+1)/3
CQ=2*(r+1/r)/3
check((GY/CY).subs(r,1)==S.Rational(7,15) and (GQ/CQ).subs(r,1)==3,'exact speed exponents')
check(S.diff(w1-w0,r).subs(r,1)==S.Rational(1,3),'Yukawa fermion logarithm')
W0=2*(3*r*r-1)/(1+r)**2;W1=2*(1+r**2)*(r+2)/(3*r*(1+r)**2)
check(S.diff(W1-W0,r).subs(r,1)==-S.Rational(8,3),'QED fermion logarithm')
q,Q,a=S.symbols('q Q a',positive=True)
x=S.symbols('x')
K=(q-1)**2/2
A=Q+(1/r-1)*K;B=Q+(r-1)*K
def odd(f):
    df=S.diff(f,r).subs(r,1)
    return S.simplify((df-df.subs(q,-q))/2)
check(S.simplify(odd((A*S.log(A)-B*S.log(B))/B**2)-2*q*(1+S.log(Q))/Q**2)==0,'Yukawa boson odd derivative')
check(S.simplify(odd((1-A**a)/A+a*B*S.log(B)/A**2)+q*(1+a+3*a*S.log(Q)-(1-a)*Q**a)/Q**2)==0,'QED field odd derivative')
for k in [3,4]:
    b=S.Integer(k)
    L=S.simplify(S.digamma(b)-S.digamma(b-S.Rational(3,2)))
    check(S.simplify(L-2*S.log(2)+(S.Rational(1,2) if k==3 else S.Rational(5,6)))==0,'log moment b='+str(k))
print('PASS all post-run checks')
