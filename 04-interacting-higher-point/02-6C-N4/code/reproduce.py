"""Run offline in a new directory. Optional --against verifies the raw results."""
from pathlib import Path
from importlib.metadata import version
from datetime import datetime,timezone
import argparse,sys,platform,hashlib,os,subprocess,json,tempfile,time
ap=argparse.ArgumentParser()
ap.add_argument("new_directory",type=Path)
ap.add_argument("--against",type=Path,help="directory containing results/")
arg=ap.parse_args()
dst=arg.new_directory
if dst.exists():raise SystemExit("Choose a new and empty path. No existing run is overwritten.")
here=Path(__file__).resolve().parent
dst.mkdir(parents=True,exist_ok=False)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def index(root):
    return {str(p.relative_to(root)):digest(p) for d in ["results","figures"]
          for p in sorted((root/d).rglob('*')) if p.suffix in ['.json','.csv','.png']}
def dump(dest,data):dest.write_text(json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
env=os.environ.copy()
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS',
            'NUMEXPR_NUM_THREADS'):env[key]='1'
env['PYTHONHASHSEED']='0'
start=time.monotonic()
jobs=[(n,n) for n in ('distance','pade','gram','spectrum','exchange','nonlinear','angular','logic','cone','insertion','tube','eighth','strings','limits','heat','outer','highest','product','hidden','jet','resolved','order','contrast','square','critical','twins','faces','masked','ward','remote','mark','sharp','median','infra','finite','pairs','vieta','source','project','cyclic','degree')]+[('figures','plots')]
manifest=dict(start_utc=datetime.now(timezone.utc).isoformat(),cpu=platform.machine(),os=platform.platform(),
    interpreter=sys.executable,python=platform.python_version(),command=sys.argv,
    packages={x:version(x) for x in ("numpy","scipy","sympy","mpmath","matplotlib","python-flint")},
    sources={p.name:digest(p) for p in sorted(here.glob('*.py'))},seed_hash=0,threads=1)
dst.joinpath('results').mkdir()
dump(dst/'environment.json',manifest)
with (dst/'driver.log').open('w',buffering=1) as log,tempfile.TemporaryDirectory() as cache:
    env.update({'MPLCONFIGDIR':cache,'XDG_CACHE_HOME':cache,'MPLBACKEND':'Agg'})
    counts={}
    for name,mod in jobs:
        path=dst/'results'/name if name!='figures' else dst
        cmd=[sys.executable,'-B',str(here/(mod+'.py')),str(path)]
        print(" ".join(cmd),file=log)
        print('Starting',name,flush=True)
        subprocess.run(cmd,env=env,check=True,stdout=log,stderr=subprocess.STDOUT)
        if name!='figures':
            result=json.loads((path/'summary.json').read_text())
            if not all(result['checks'].values()):raise AssertionError(name)
            counts[name]={'checks':len(result['checks']),'tables':len(result['rows']),
                          'rows':sum(result['rows'].values())}
    checksums=index(dst)
    dump(dst/'data_hashes.json',checksums)
    total={k:sum(row[k] for row in counts.values()) for k in ['checks','tables','rows']}
    dump(dst/'summary.json',{'suites':counts,'total':total})
    print(counts,total,flush=True);print(counts,total,file=log)
    if arg.against:
        expected=index(arg.against)
        diff=sorted(k for k in set(expected)|set(checksums) if expected.get(k)!=checksums.get(k))
        audit=dict(reference=str(arg.against),entries=len(checksums),mismatches=diff,
                   equal=not diff,filter='results/**/*.csv, results/**/*.json, figures/*.png')
        dump(dst/'comparison.json',audit)
        print(audit,flush=True);print(audit,file=log)
        if diff:raise SystemExit("Files differ. See comparison.json (exact raw hashes, not a numerical tolerance).")
    print('Completed',datetime.now(timezone.utc).isoformat(),'elapsed_s',round(time.monotonic()-start,3),file=log)

