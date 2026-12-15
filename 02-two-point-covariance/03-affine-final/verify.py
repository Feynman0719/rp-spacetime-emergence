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
check(tots==sc['total']=={'checks':47,'tables':18,'rows':632},'aggregate '+str(tots))
check(Fraction(50,19683)-Fraction(25,13122)==Fraction(js('results/4_schur/summary.json')['metrics']['schur_exact']),'exact Schur difference')
check(all((float(r['Q30'])<0)==(float(r['shear'])>0) for r in tab('1_affine/realpacket.csv')),'real affine tests')
check(all(abs(float(r['mean'])-int(r['rounded']))<1e-8 for r in tab('3_growth/multiplicities.csv')),'harmonic multiplicities')
print('Post-run checks complete.')
