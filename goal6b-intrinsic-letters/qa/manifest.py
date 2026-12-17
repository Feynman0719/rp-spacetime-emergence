#!/usr/bin/env python3
"""Write or validate the exact release inventory. Does not follow links."""
from hashlib import file_digest
from pathlib import Path
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"MANIFEST.sha256"
SKIP = {".scratch", ".lake", "__pycache__", ".DS_Store"}


def inventory():
    files=[]
    for directory, dirs, names in os.walk(ROOT, followlinks=False):
        dirs[:]=[s for s in dirs if s not in SKIP]
        base=Path(directory)
        if any((base/d).is_symlink() for d in dirs):
            raise RuntimeError("release contains a symlink directory")
        for name in names:
            f=base/name
            if f==OUT or name in SKIP:
                continue
            label=f.relative_to(ROOT).as_posix()
            if not f.is_file() or f.is_symlink() or any(c in label for c in "\n\r\\"):
                raise RuntimeError("invalid release entry "+label)
            with f.open("rb") as handle:
                files.append((label, file_digest(handle, "sha256").hexdigest()))
    files.sort()
    return {label:h for label,h in files}


def main():
    if sys.argv[1:] not in [[],["--write"]]:
        raise SystemExit("Use no options to check, or --write to regenerate")
    index=inventory()
    body="".join(f"{h}  {label}\n" for label,h in index.items())
    if sys.argv[1:]:
        OUT.write_text(body,encoding="utf-8")
    saved=OUT.read_text(encoding="utf-8")
    if saved!=body:
        for row in sorted(set(saved.splitlines()) ^ set(body.splitlines())):
            print("DIFFERENCE",row)
        raise SystemExit("FAIL  release inventory or digest mismatch")
    print(f"PASS  SHA-256 inventory matches all {len(index)} release files")


if __name__=="__main__":
    main()
