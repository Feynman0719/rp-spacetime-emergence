"""Inventory the protected trees without following symbolic links."""
import hashlib,os,stat,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT.parent
OLD=SRC/'claude-review-I-V'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def snapshot():
    paths=sorted(d for d in SRC.glob('goal[1-5]-*') if d.is_dir())+[OLD,SRC/'pre-claude-audit',SRC.parent.parent/'QM_github']
    rows={}
    for d in paths:
        assert d.is_dir(),d
        for p in [d,*sorted(d.rglob('*'))]:
            a=p.lstat()
            key=str(Path(d.name)/p.relative_to(d))
            content=os.readlink(p) if p.is_symlink() else sha(p) if stat.S_ISREG(a.st_mode) else '-'
            rows[key]=[a.st_mode,a.st_size,a.st_mtime_ns,content]
    return json.dumps(rows,sort_keys=True,ensure_ascii=False,indent=None,separators=(',',':'))+'\n'
def protected():
    b=(ROOT/'qa/protected.json').read_text()
    a=snapshot()
    if b!=a:
        x,y=json.loads(b),json.loads(a)
        raise ValueError(str([k for k in set(x)|set(y)if x.get(k)!=y.get(k)][:12]))
    d=json.loads(b)
    print(len(set(k.split('/')[0]for k in d)),'protected trees,',len(d),'entries,',sum(stat.S_ISREG(v[0])for v in d.values()),'regular files unchanged.')
if __name__=='__main__':
    import sys
    if '--initial' in sys.argv:
        with (ROOT/'qa/protected.json').open('x')as f:f.write(snapshot())
    protected()
