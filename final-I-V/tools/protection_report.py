"""Compare protected paths and content. Report all metadata observations separately."""
from protect import *
def difference():
    baseline=json.loads((ROOT/'qa/protected.json').read_text())
    now=json.loads(snapshot())
    assert set(baseline)==set(now),sorted(set(baseline)^set(now))[:20]
    changes=['path\tfield\tinitial\tobserved']
    for p,(mode,size,mtime,digest) in baseline.items():
        m,s,t,h=now[p]
        assert stat.S_IFMT(mode)==stat.S_IFMT(m),p
        assert digest==h,p
        if stat.S_ISREG(mode):assert size==s,p
        for field,a,b in (('mode',oct(stat.S_IMODE(mode)),oct(stat.S_IMODE(m))),('size',size,s),('mtime_ns',mtime,t)):
            if a!=b:changes.append(f'{p}\t{field}\t{a}\t{b}')
    n=sum(stat.S_ISREG(x[0])for x in baseline.values())
    print(f'Protected content matches for {len(set(p.split("/")[0] for p in now))} trees, {len(now)} entries and {n} regular files.')
    return '\n'.join(changes)+'\n'
def check():
    s=difference()
    entries=s.splitlines()[1:]
    if entries:
        print('NOTICE: full metadata equality is false. Current differences from the original snapshot:')
        for e in entries:print(e)
    else:print('All captured metadata also match the initial snapshot.')
    # Any new difference from the archived incident requires a new review.
    logged=(ROOT/'qa/protection-delta.tsv').read_text().splitlines()[1:]
    assert set(entries)<=set(logged),'Unexpected protected metadata change'
if __name__=='__main__':
    print(difference(),end='')
