"""Read-only comparison of input trees. Store evidence only in this directory."""
from pathlib import Path
import datetime as dt, json, hashlib, stat, os, sys, gzip
OUT = Path(__file__).resolve().parent
QM = OUT.parents[2]
def roots():
    rs = [p for parent in (QM, QM/'outputs', QM/'work') for p in parent.iterdir()
          if (p.name.startswith(tuple(f'goal{i}-' for i in range(1,6))) or p.name in
              ('final-I-V','claude-review-I-V','pre-claude-audit','QM_github')) and p.is_dir()]
    rs += [QM/'outputs/6C-N5',QM/'work/n5',QM.parent/'QM_github']
    return sorted(set(rs))
def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()
def digest(f):
    with f.open('rb',buffering=0) as h:
        return hashlib.file_digest(h,'sha256').hexdigest()
def entry(p):
    st = p.lstat()
    a = [getattr(st,'st_'+k,None) for k in columns[0:-1]]
    if stat.S_ISREG(st.st_mode):
        key = digest(p)
    elif stat.S_ISLNK(st.st_mode):
        key = 'link '+os.readlink(p)
    else:
        key = None
    return a+[key]
columns = 'mode uid gid flags dev ino nlink size birthtime_ns ctime_ns mtime_ns atime_ns content'.split()
def collect(p, data):
    data[str(p.relative_to(QM.parent))] = entry(p)
    if stat.S_ISDIR(data[str(p.relative_to(QM.parent))][0]):
        for q in sorted(p.iterdir()):
            collect(q,data)
def scan():
    start=stamp()
    data={}
    for p in roots(): collect(p,data)
    return dict(start=start,end=stamp(),fields=columns,roots=[str(p.relative_to(QM.parent)) for p in roots()],files=data)
def encoded(a): return json.dumps(a,sort_keys=True,separators=(',',':')).encode('utf-8')
def brief(d):
    return f"{d['start']} to {d['end']}, {len(d['roots'])} trees, {len(d['files'])} entries, SHA256 {hashlib.sha256(encoded(d['files'])).hexdigest()}"
def main():
    target=OUT/'baseline.json.gz'
    if sys.argv[1:]==['--initialize']:
        if target.exists(): raise FileExistsError(target)
        d=scan()
        with target.open('xb') as f: f.write(gzip.compress(encoded(d),mtime=0))
        print('Baseline',brief(d))
        return
    if sys.argv[1:]: raise SystemExit('Expected no arguments to compare.')
    old=json.loads(gzip.decompress(target.read_bytes()))
    cur=scan()
    print('Read-only protection audit. Paths relative to parent of QM. Links not followed.')
    print('Fields:', ', '.join(columns), '(content = SHA256 of regular data or link destination)')
    print('Baseline',brief(old))
    print('Recheck ',brief(cur))
    print('Protected roots:')
    for p in old['roots']: print(' ',p)
    diff=0
    for key in sorted(old['files'].keys() | cur['files'].keys()):
        b,a=old['files'].get(key),cur['files'].get(key)
        if b==a: continue
        diff+=1
        print('Change', key, 'added' if b is None else 'deleted' if a is None else
              {k:[x,y] for k,x,y in zip(columns,b,a) if x!=y})
    print('Differences:',diff)
    print('Endpoint comparison only. No reconstruction of external activity or transient changes.')
    if diff: raise SystemExit(1)
    print('PASS')
if __name__=='__main__': main()
