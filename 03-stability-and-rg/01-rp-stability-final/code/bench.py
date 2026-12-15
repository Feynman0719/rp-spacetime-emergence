"""Common numerical safeguards and run records. All algorithms are offline."""
from pathlib import Path
import csv, json, hashlib, sys, os, time, platform, warnings
from datetime import datetime, timezone
from importlib.metadata import version
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import mpmath as mp
from scipy.integrate import quad, IntegrationWarning
warnings.filterwarnings("error", category=IntegrationWarning)
np.seterr(invalid="raise",divide="raise",over="raise")
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def norm(x): return float(np.linalg.norm(x))
def err(x,y): return norm(x-y)/max(1.0,norm(y))
def adj(x): return x.conj().T
def herm(x): return (x+adj(x))/2
def unit(x): return x/norm(x)
def refl(n): return np.eye(len(n))-2*np.outer(n,n)/np.dot(n,n)
def psd_min(a):
    if err(a,adj(a))>2e-10: raise ValueError("non-Hermitian input")
    return float(np.linalg.eigvalsh(herm(a))[0])/max(norm(a),1e-30)
def directions():
    e=np.eye(4)
    return dict(fin=[e[0]]+[unit(e[i]-e[i+1]) for i in range(3)],
                dense=[e[0]]+[unit(e[0]+2*e[j]) for j in range(1,4)],axes=list(e))
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False)+'\n')
class Run:
    def __init__(self,tag,seed):
        if len(sys.argv)!=2:
            raise SystemExit(f"usage: python3 {Path(sys.argv[0]).name} NEW_DIRECTORY")
        self.out=Path(sys.argv[1]); self.out.mkdir(parents=True,exist_ok=False)
        self.rng=np.random.default_rng(seed)
        self.data=dict(tag=tag,seed=seed,checks={},metrics={},rows={})
        self.log=(self.out/'run.log').open('w',buffering=1)
        self.start=time.monotonic()
        self.say(datetime.now(timezone.utc).isoformat(),tag,'seed',seed)
        self.say('run',sys.executable, *sys.argv)
        self.say(platform.platform(),platform.python_version())
        self.say({n:version(n) for n in ('numpy','mpmath','sympy','scipy')})
        for p in [Path(__file__),Path(sys.argv[0])]: self.say(p.name,sha(p))
    def say(self,*line):
        print(*line,file=self.log); print(*line,flush=True)
    def save(self,name,fields,rows):
        out=self.out/(name+'.csv'); fields=fields.split()
        with out.open("w",newline="") as f:
            w=csv.writer(f,lineterminator='\n'); w.writerow(fields)
            num=0
            for row in rows:
                if len(row)!=len(fields): raise ValueError((name,row))
                for val in row:
                    if isinstance(val,(float,np.floating)) and not np.isfinite(val):
                        raise ValueError((name,val))
                w.writerow(row); num+=1
        if num==0: raise ValueError(name)
        self.data['rows'][name]=num
        self.say('CSV',name,num,'rows',sha(out))
    def metric(self,key,val):
        if isinstance(val,np.generic): val=val.item()
        if key in self.data['metrics']: raise ValueError(key)
        self.data['metrics'][key]=val; self.say(key,'=',val)
        return val
    def check(self,key,test):
        if key in self.data['checks']: raise ValueError(key)
        self.data['checks'][key]=bool(test)
        self.say('PASS' if test else 'FAIL',key)
        if not test: raise AssertionError(key)
    def done(self):
        dump(self.out/'summary.json',self.data)
        self.say('ALL CHECKS PASSED',len(self.data['checks']),'elapsed_s',round(time.monotonic()-self.start,4))
        self.log.close()
