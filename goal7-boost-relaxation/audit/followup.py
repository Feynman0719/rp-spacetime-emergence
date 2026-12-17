"""Read-only check of previously observed discrepancies against upstream manifests."""
import hashlib
import json
from datetime import datetime, timezone, timedelta
from pathlib import Path
from observe import HERE, PARENT, obs

def main():
    before,after=(json.loads((HERE/(s+'.json')).read_text())['paths'] for s in ('begin','end'))
    keys=[k for k in before if before[k]!=after[k]]
    print("Part VII | Metadata anomaly follow-up")
    print("Comparison with the pre-existing per-release manifests, not a pre-run content snapshot.")
    seen=set()
    for key in keys:
        label,local=key.split('/',1)
        if label not in ('lean-I-V','final-I-V'):
            raise ValueError(key)
        folder=PARENT/label
        manifest=(folder/'MANIFEST.sha256').read_text().splitlines()
        expected,=[r.split()[0] for r in manifest if r.split(maxsplit=1)[1].lstrip('*')==local]
        with (folder/local).open('rb') as f:
            actual=hashlib.file_digest(f,'sha256').hexdigest()
        if actual!=expected: raise ValueError("content mismatch "+key)
        seen.add((after[key]['dev'],after[key]['ino']))
        changes=[a for a in before[key] if before[key][a]!=after[key][a]]
        dt=datetime.fromtimestamp(after[key]['ctime_ns']/1e9,timezone(timedelta(hours=9)))
        print("MATCH",key,actual)
        print("  end ctime",dt.isoformat(),"fields",','.join(changes))
        print("  links",before[key]['nlink'],"to",after[key]['nlink'],"current",obs(key)['nlink'])
        if not set(changes)<={'atime_ns','ctime_ns','nlink'}: raise ValueError('unexpected change')
    for p in HERE.parent.rglob('*'):
        s=p.lstat()
        if (s.st_dev,s.st_ino) in seen: raise ValueError("shared inode in release "+str(p))
    print("PASS  All",len(keys),"contents match. No corresponding inode is in this Part VII folder.")
    print("The two snapshots differ. No process attribution or tree-wide unchanged claim is possible.")
    print("This check reads files only. Access time may change on reads. No link restoration attempted.")
if __name__=='__main__': main()
