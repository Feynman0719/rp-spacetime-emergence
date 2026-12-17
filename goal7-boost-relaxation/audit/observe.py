#!/usr/bin/env python3
"""Observe only metadata of specified names. No tree walking or target changes."""
from pathlib import Path
from datetime import datetime, timezone
import json
import sys
HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1]
ROOTS = ['goal6b-intrinsic-letters','6C-N5','pre-claude-audit','final-I-V','lean-I-V','claude-review-I-V',
         'goal6-local-algebras','../work/n5','../../QM_github']
DOCS = {'final-I-V':['src/K-V.tex','src/U.tex','PROOF_INDEX.md','ASSUMPTIONS.md'],
        'goal6-local-algebras':['K-VI.tex','ASSUMPTIONS.md','PROOF_INDEX.md',
                               'src/obstructions.tex','src/line.tex','src/dual.tex','src/twist.tex',
                               'src/spin.tex','src/fields.tex','src/phase.tex','src/setting.tex',
                               'src/exterior.tex','lean/lean-toolchain','lean/lake-manifest.json'],
        'lean-I-V':['lean-toolchain','lake-manifest.json','.lake/packages/mathlib/.git/HEAD']}
FIELDS = ('dev','ino','mode','nlink','size','mtime_ns','ctime_ns','atime_ns')
def obs(n):
    try:
        x=(PARENT/n).lstat()
        return {a:getattr(x,'st_'+a) for a in FIELDS}
    except OSError as e:
        return {'error':e.errno}
def now():
    return datetime.now(timezone.utc).isoformat()
def sample(label):
    if label=='begin':
        for name in ['goal6b-intrinsic-letters','goal6-local-algebras']:
            DOCS[name]=['ASSUMPTIONS.md','PROOF_INDEX.md']+['src/'+p.name for p in sorted((PARENT/name/'src').glob('*.tex'))]
        DOCS['goal6-local-algebras'].append('EXTERNAL_HYPOTHESES.md')
        names=ROOTS+sorted(e.name for e in PARENT.iterdir() if e.name.startswith(tuple('goal'+str(i)+'-' for i in range(1,6))))
        names += [r+'/'+p for r,files in DOCS.items() for p in files]
    else:
        names=json.loads((HERE/'begin.json').read_text())['paths']
    start=now()
    data={n:obs(n) for n in names}
    with (HERE/(label+'.json')).open('x') as f:
        json.dump(dict(start=start,end=now(),paths=data),f,indent=2,sort_keys=True)
        f.write('\n')
    print('Recorded names',len(data))
def report():
    a,b=(json.loads((HERE/(k+'.json')).read_text()) for k in ['begin','end'])
    assert a['paths'].keys()==b['paths'].keys()
    print('Part VII | Restricted metadata comparison')
    print('First pass',a['start'],a['end'])
    print('Last pass ',b['start'],b['end'])
    print('Selected directories and named reference files',len(a['paths']))
    diffs=0
    for path,x in a['paths'].items():
        y=b['paths'][path]
        if x!=y or 'error' in x:
            diffs+=1
            print(path,[(k,x.get(k),y.get(k)) for k in sorted(set(x)|set(y)) if x.get(k)!=y.get(k) or k=='error'])
    print('Names with observed differences or lookup errors',diffs)
    print('Scope  Named paths only, no recursive walk, content hash, ACL inspection or attribution.')
    print('Ordinary reference reads can affect access times. Agreement does not certify all files.')
if __name__=='__main__':
    if len(sys.argv)==1: report()
    elif sys.argv[1:] in (['begin'],['end']): sample(sys.argv[1])
    else: raise SystemExit('Use no arguments for the offline comparison.')
