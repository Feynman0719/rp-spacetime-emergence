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
check(tots=={'checks':30,'rows':1893,'tables':19}==sc['total'],'empirical counts '+str(tots))
import numpy as np
sys.path.insert(0,str(root/'code'))
from model import n,t,I,mass,helD,dyn,Lmat,mm,mv
def col(r,k):return np.array([float(z[k]) for z in r])
D=tab('scan/peaks.csv')
err=[]
for a in tab('scan/fits.csv'):
    tag=a['model'];name=a['part']
    dat=[x for x in D if x['model']==tag and 0<float(x['eps'])<=.001]
    key=name[0]+('2' if name.endswith('minus') else '1')
    X=np.log(col(dat,'eps'));y=np.log(col(dat,key))
    z=np.sum((X-X.mean())*(y-y.mean()))/np.sum((X-X.mean())**2)
    err.append(abs(z-float(a['slope'])))
check(max(err)<1e-11,'regressions from archived peaks')
# Verify the contour geometry on the actual audit set, by direct denominators.
# For the two split pencils use the determinant winding around the interior and exterior poles.
auds=tab('scan/audit.csv');tans=tab('scan/tangents.csv')
signs=[];inside=[];outside=[]
for a in auds:
    tag=a['model'];eps=float(a['eps'])
    k0=tans[int(a['id'])]
    k=t*float(k0['tau'])+I[2]*float(k0['y'])+I[3]*float(k0['z'])
    w=np.sqrt(mass(tag)+k@k)
    if tag in ('Hel','LA','LF'):
        # degree 4 or 6 on the fixed section; interpolate on |q|=w
        z=np.exp(2j*np.pi*np.arange(32)/32)
        p=k+(w*z[:,None])*n
        if tag=='Hel':
            M=helD(p,eps);r=2
        else:
            M=dyn(p[:,1:],eps)+1j*p[:,0,None,None]*np.eye(6);r=3
        c=np.fft.fft(np.linalg.det(M))/len(z)
        assert max(abs(c[2*r+1:]))<1e-11*max(abs(c))
        poles=np.roots(c[:2*r+1][::-1])
    else:
        A=Lmat(tag,eps)
        u=mv(A,n)*w;v=mv(A,k)
        poles=np.roots([u@u,2*u@v,mass(tag)+v@v]);r=1
    for sg in [1,-1]:
        ds=np.sort(abs(poles-sg*1j))
        inside.append(ds[r-1]);outside.append(ds[r])
check(len(auds)==116 and max(inside)<.55 and min(outside)>.55,'contours on 116 slices, max inside %.4f, min outside %.4f'%(max(inside),min(outside)))
check(max(col(auds,'matrix_diff'))<1.e-13,'independent contour matrices')
W=tab('exact/witness.csv')
check(all(S.sympify(z['exact_second'])<0 and abs(S.sympify(z['exact_skew']))>0 for z in W),'exact signs')
rows=tab('obstructions/orbit.csv')
M=S.zeros(4)
for a in rows:
    v=S.Matrix([S.Rational(a['v'+str(j)]) for j in range(4)])
    u=S.Matrix([S.Rational(a['u'+str(j)]) for j in range(4)])
    M+=v*u.T/16
    ii=[j for j in range(4) if u[j]<0];jj=[j for j in range(4) if u[j]>0]
    seed=S.Matrix([1,-1,-1,1])/2
    assert all(v[j]==-seed[len(ii)-a-1] for a,j in enumerate(ii))
    assert all(v[j]==seed[len(ii)+a] for a,j in enumerate(jj))
check(8*M==S.Matrix([[-1,0,0,0],[0,-1,-1,-1],[0,0,0,-2],[0,0,0,2]]),'16 sign vertices and derivative')
spec=tab('obstructions/spectrum.csv')
check(all(min(float(j['eigenvalue']) for j in spec if all(j[k]==x[k] for k in ['N','model','normal']))==float(x['min']) for x in tab('obstructions/ridge.csv')),'all compressed minima')
check(max(col(tab('ir/full.csv'),'error'))<1.e-14 and max(col(tab('ir/fits.csv'),'error'))<1.e-12,'infrared probe and exponents')
from itertools import combinations,combinations_with_replacement
import sympy as S
pairs=list(combinations(range(4),2))
coeff=list(combinations_with_replacement(range(4),2))
cub=list(combinations_with_replacement(range(4),3))
def rank(sym):
 mat={};row=0
 indices=[(i,j) for i in range(6) for j in range(i if sym==1 else i+1,6)]
 for a,b,c in combinations(range(4),3):
    for j in range(6):
        for k,ij,sign in [(a,(b,c),1),(b,(a,c),-1),(c,(a,b),1)]:
            i=pairs.index(ij)
            if sym==-1 and i==j:continue
            id=indices.index((min(i,j),max(i,j)))
            for w,m in enumerate(coeff):mat[row+cub.index(tuple(sorted((k,*m)))),10*id+w]=sign*(sym if i>j else 1)
        row+=len(cub)
 cols=len(indices)*len(coeff)
 M=S.SparseMatrix(row,cols,mat)
 r=M.to_DM().rank()
 return row,cols,r,cols-r
check(rank(1)==(480,210,200,10) and rank(-1)==(480,150,144,6),'Bianchi: symmetric dimension 10 and antisymmetric dimension 6 over Q')
print('Post-run checks complete.')
