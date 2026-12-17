#!/usr/bin/env python3
"""Compare only lstat metadata for the baseline paths. Never reopen the input files.
With --record, save one new inventory in this audit directory, never overwrite it.
A nonzero exit for observed differences is intentional.
"""
from pathlib import Path
import datetime as dt
import gzip
import hashlib
import json
import os
import sys

ROOT = Path(__file__).resolve().parent


def encode(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":")).encode("utf-8")


def time():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def check():
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Expected no arguments or --record")
    record = bool(sys.argv[1:])
    snap = json.loads(gzip.decompress((ROOT/"baseline.json.gz").read_bytes()))
    fields = snap["fields"][:-1]
    started = time()
    print("Part VI protection audit | lstat of previously inventoried paths")
    print("Initial inventory from", snap["start"], "to", snap["end"])
    print("Metadata check started", started)
    print("Trees",len(snap["roots"]),"entries",len(snap["files"]))
    print("File hashes compared only during initialization. See initial.log.")
    print("Known paths only. No protected directory listing or file data reads on replay.")
    print("Fields",", ".join(fields))
    before = {p: row[:-1] for p, row in snap["files"].items()}
    after, unavailable = {}, {}
    changes = access = changed_paths = 0
    for name,row in sorted(before.items()):
        if Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError("unsafe inventory path")
        try:
            st = os.lstat(ROOT.parents[3]/name)
        except OSError as exc:
            print("Unavailable",name,exc)
            unavailable[name] = exc.errno
            continue
        after[name]=[getattr(st, "st_"+k, None) for k in fields]
        if row!=after[name]:
            changed_paths += 1
        for k,old,new in zip(fields,row,after[name]):
            if old==new:
                continue
            if k=="atime_ns":
                access += 1
            else:
                changes += 1
            print("Difference",name,k,old,new)
    ended = time()
    for label,d in (("Initial",before),("Final",after)):
        print(label,"known-path metadata SHA256 (all fields, no file bytes)",
              hashlib.sha256(encode(d)).hexdigest())
    print("Metadata check ended", ended)
    print("Paths with changed fields",changed_paths)
    print("Unavailable paths",len(unavailable))
    print("Access time differences",access)
    print("Other differing fields",changes)
    print("No restoration or attribution. A read can affect access times.")
    print("New paths, intervening events and final byte identity are outside this check.")
    if record:
        data = dict(start=started,end=ended,fields=fields,files=after,unavailable=unavailable)
        with (ROOT/"endpoint.json.gz").open("xb") as handle:
            handle.write(gzip.compress(encode(data),mtime=0))
    if changes or access or unavailable:
        print("DIFFERENCES OBSERVED  Full timestamp identity is not certified.")
        return 1
    print("No differences in the checked metadata of known paths.")
    return 0


if __name__=="__main__":
    sys.exit(check())
