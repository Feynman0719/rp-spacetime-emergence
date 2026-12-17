#!/usr/bin/env python3
"""Reconstruct the protection report using only the saved inventories and logs."""
from collections import Counter
from pathlib import Path
import gzip
import datetime as dt
import hashlib
import json
import stat
import sys

HERE = Path(__file__).resolve().parent
DISPLAYED = ["mode", "size", "mtime_ns", "ctime_ns", "atime_ns", "nlink", "ino"]


def get(name):
    return json.loads(gzip.decompress((HERE/name).read_bytes()))


def digest(d):
    s = json.dumps(d, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(s).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def kind(entry):
    if stat.S_ISREG(entry[0]):
        return "file"
    return "directory" if stat.S_ISDIR(entry[0]) else "other"


def compile_report():
    first, last = get("baseline.json.gz"), get("endpoint.json.gz")
    init = (HERE/"initial.log").read_text()
    lines = (HERE/"protection.log").read_text().splitlines()
    fields = last["fields"]
    require(first["fields"] == fields+["content"], "inventory schema")
    left = {p:r[:-1] for p,r in first["files"].items()}
    right, absent = last["files"], last["unavailable"]
    require(left.keys()==right.keys() | absent.keys() and not (right.keys() & absent.keys()),
            "inventory coverage")
    require(digest(first["files"]) in init, "initial snapshot fingerprint")
    for w,a in [("Initial",left),("Final",right)]:
        require(f"{w} known-path metadata SHA256 (all fields, no file bytes) {digest(a)}" in lines,
                w+" metadata fingerprint")
    require("Metadata check started "+last["start"] in lines and
            "Metadata check ended "+last["end"] in lines, "endpoint times")
    roots = first["roots"]
    def group(p):
        names=[name for name in roots if p==name or p.startswith(name+"/")]
        require(len(names)==1, "path must be in one root")
        return names[0]
    home = {p:group(p) for p in left}
    changed = {p:{k:(b,a) for k,b,a in zip(fields,left[p],right[p],strict=True) if b!=a}
               for p in sorted(right) if left[p]!=right[p]}
    diffs=[f"Difference {p} {k} {v[0]} {v[1]}" for p,d in changed.items() for k,v in d.items()]
    require(diffs==[line for line in lines if line.startswith("Difference ")],"field log")
    gaps=[line for line in lines if line.startswith("Unavailable ") and not line.startswith("Unavailable paths ")]
    require(len(gaps)==len(absent), "missing-path log")
    for line,p in zip(gaps,sorted(absent),strict=True):
        require(line.startswith(f"Unavailable {p} [Errno {absent[p]}]"), "unavailable name or code")
    t=sum("atime_ns" in d for d in changed.values())
    for k,count in [("Paths with changed fields",len(changed)),("Unavailable paths",len(absent)),
                    ("Access time differences",t),("Other differing fields",len(diffs)-t)]:
        require(f"{k} {count}" in lines, "summary counter "+k)
    first_changes=[line for line in init.splitlines() if line.startswith("Change ")]
    require(len(first_changes)==7 and all(x.startswith("Change QM_github/.git") and
            "{'atime_ns':" in x and x.count(":")==1 for x in first_changes),
            "initial comparison no longer matches the report")
    region = [("QM", [p for p in left if p.startswith("QM/")]),
              ("QM_github",[p for p in left if p=="QM_github" or p.startswith("QM_github/")])]
    require(sum(len(paths) for name,paths in region)==len(left),"region coverage")
    late = gzip.decompress((HERE/"late.log.gz").read_bytes()).decode().splitlines()
    def without_clock(log):
        return [line for line in log if not line.startswith(("Metadata check started ", "Metadata check ended "))]
    require(without_clock(late)==without_clock(lines), "late and endpoint records differ")
    linked = [p for p in region[0][1] if "nlink" in changed.get(p,{}) and kind(left[p])=="file"]
    def fileid(p):
        return (left[p][fields.index("dev")],left[p][fields.index("ino")])
    cofiles = Counter(fileid(p) for p,r in left.items() if kind(r)=="file")
    alone = sum(cofiles[fileid(p)]==1 for p in linked)
    ctimes = Counter(dt.datetime.fromtimestamp(right[p][fields.index("ctime_ns")]//10**9,
                      dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC") for p in linked)
    def row(label, members):
        a=list(members)
        counts=[len(a),sum(p in absent for p in a),sum(p in changed for p in a),
                sum(p in right and p not in changed for p in a),
                *[sum(f in changed.get(p,{}) for p in a) for f in DISPLAYED]]
        return "| "+label+" | "+" | ".join(map(str,counts))+" |"
    header=["| Coverage | Baseline | Unavailable | Changed | Equal | Mode | Size | mtime | ctime | atime | nlink | Inode |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    rows=[
        "# Part VI · Protection observations",
        "",
        "**Differences were observed. Full preservation of all protected paths and timestamps cannot be certified.**",
        "",
        "Part VI outputs and temporary build products were directed to the new Part VI tree. No repair, permission change, link operation, time reset or version-control operation was issued against the protected trees. Access alone can affect access times. These observations do not identify a process responsible for any change.",
        "",
        "## Evidence and limits",
        "",
        f"- The [initial inventory](baseline.json.gz) spans {first['start']} through {first['end']} UTC by the host clock. It covers {len(roots)} requested roots, {len(left)} names and {sum(kind(r)=='file' for r in left.values())} regular files, counting hard-linked names separately. Names are relative to the parent of QM. It is a rolling scan, not an atomic snapshot of the filesystem before this task.",
        "- The [immediate comparison](initial.log) recorded no changes to hashes, sizes, permission modes or modification times between the two early scans. It reported seven access-time differences under QM_github/.git. The initial reader used ordinary file and directory reads. A contribution from these reads to access-time changes cannot be excluded.",
        "- The [intermediate log](interim.log) is timestamped 08:47 UTC. Its first line says “Final” because it came from an earlier version of the comparison program. Use the later snapshot below as the endpoint.",
        f"- The [endpoint inventory](endpoint.json.gz) spans {last['start']} through {last['end']} UTC by the host clock. The [endpoint log](protection.log) compares lstat fields of the previously known names only. Status 1 is intentional if discrepancies are found. Neither file data nor directory listings were reopened by this comparison. No new names were enumerated. A missing name could have moved or become inaccessible.",
        "- The [10:36 UTC metadata comparison](late.log.gz) and the endpoint log agree line by line except for the two scan times. No claim is made about the intervening interval.",
        "- The endpoint does not prove byte identity, the absence of unobserved intermediate writes, the identity of a writer, or stability after the check. The protocol did not collect ACLs or extended attributes. A null field, including birthtime_ns where unavailable, supplies no evidence.",
        "",
        "## Results",
        "",
        f"Of the original names, {len(changed)} were accessible with at least one different field, {len(absent)} were unavailable and {len(right)-len(changed)} had equal recorded metadata. There were {t} access-time differences and {len(diffs)-t} other field differences among accessible paths.",
        "",
        "Each field column counts accessible names with that field changed. The field columns overlap. Changes of directory size describe directory metadata. File categories use the baseline file type.",
        "", *header
    ]
    for title,members in region:
        rows.append(row(title+" · all",members))
        for k in ["file","directory","other"]:
            sample=[p for p in members if kind(left[p])==k]
            if sample:
                rows.append(row(title+" · "+k,sample))
    rows.extend(["","### Additional fields and link transitions",""])
    for title,members in region:
        meta=Counter(k for p in members for k in changed.get(p,{}) if k not in DISPLAYED)
        links=Counter(changed[p]["nlink"] for p in members if kind(left[p])=="file"
                      and "nlink" in changed.get(p,{}))
        err=Counter(absent[p] for p in members if p in absent)
        rows.extend([f"- **{title}** has the following regular-file link-count transitions. "+
                     (", ".join(f"{a} → {b} on {v} names" for (a,b),v in sorted(links.items())) or "None")+".",
                     "  Other differing fields across all types include "+
                     (", ".join(f"{k} on {v} names" for k,v in sorted(meta.items())) or "none")+
                     ". Unavailable-name counts by error number are "+
                     (", ".join(f"{k} on {v} names" for k,v in sorted(err.items())) or "empty")+"."])
    rows.extend(["",f"Among the {len(linked)} QM regular files with changed link counts, {alone} had no second name for the same device and inode in the baseline, including the sibling tree. The comparison therefore supplies no basis for matching these changes to particular missing sibling paths.",
                 "", "The endpoint ctime values for these QM regular files fall in the following minutes, grouped by the host clock. "+
                 ", ".join(f"{n} at {minute}" for minute,n in sorted(ctimes.items()))+". A final ctime can reflect a later event than a change in link count.","",
                 "Link-count changes can accompany removal or replacement of another hard link to a shared inode. This is a possible mechanism only. The comparison cannot attribute such changes or prove how they occurred.",
                 "","### Breakdown by protected root","",*header])
    for name in roots:
        rows.append(row(name, [p for p,r in home.items() if r==name]))
    rows.extend(["","### QM exceptions beyond regular-file ctime and link counts","",
                 "Every changed or unavailable QM name is included below except regular files whose only changes are ctime and/or nlink. The sibling tree is listed exhaustively in the [endpoint log](protection.log).",""])
    exceptions=0
    for p in sorted(region[0][1]):
        if p in absent:
            rows.append(f"- `{p}` was unavailable with error number {absent[p]}.")
            exceptions+=1
        elif p in changed and (kind(left[p])!="file" or set(changed[p])-{"nlink","ctime_ns"}):
            rows.append("- `"+p+"` changed in "+", ".join(changed[p])+".")
            exceptions+=1
    if not exceptions:
        rows.append("There were no additional exceptions.")
    rows.extend(["","## Offline replay","",
                 "Run `python3 -B audit/report.py` from the release directory to verify the inventories, the per-field differences, missing names, counters and this report without accessing protected inputs. The baseline reader `protect.py` is preserved for disclosure only and is not invoked. No restoration is performed.",
                 ""])
    print(f"Protection evidence | {len(roots)} roots, {len(left)} baseline paths, {len(changed)} changed, {len(absent)} unavailable.")
    print("Offline report and saved differences agree. Full preservation is not certified.")
    return "\n".join(rows)


if __name__=="__main__":
    report=compile_report()
    path=HERE/"report.md"
    if sys.argv[1:]==["--write"]:
        path.write_text(report)
    elif sys.argv[1:]:
        raise SystemExit("Use --write or no arguments")
    require(path.read_text()==report,"saved report differs")
