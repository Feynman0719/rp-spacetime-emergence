#!/usr/bin/env python3
"""Read-only release checks. Only Lake's generated directory is writable."""
import sys
sys.dont_write_bytecode = True
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tomllib
from tools.protect import protected, sha

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / 'goal5-informational-emergence'
FINAL = ROOT.parent / 'final-I-V'
TOOLCHAIN = 'leanprover/lean4:v4.36.0'
LEAN = '611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9'
MATHLIB = 'fc4f59e577feb1a4956671bc04ac18aaaf8cd842'
MODULES = ['Common', 'Part1', 'Part2', 'Part3', 'Part4', 'Part5', 'Tier3Interfaces', 'Bridge']
FILES = ['LeanIV/' + m + '.lean' for m in MODULES] + ['LeanIV.lean']
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}
MANIFEST = 'MANIFEST.sha256'
LOG = 'lean-verification.log'
AUDIT = 'qa/AxiomAudit.lean'
ENV = {**os.environ, 'LEAN_NUM_THREADS': '2', 'PYTHONDONTWRITEBYTECODE': '1',
       'GIT_OPTIONAL_LOCKS': '0', 'NO_COLOR': '1', 'ELAN_TOOLCHAIN': TOOLCHAIN}
for name in ['LEAN_PATH', 'LEAN_SRC_PATH', 'LEAN_SYSROOT']:
    ENV.pop(name, None)
local = Path.home() / '.elan/toolchains/leanprover--lean4---v4.36.0/bin'
if (local/'lake').is_file():
    ENV['PATH'] = str(local) + os.pathsep + ENV['PATH']

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

def run(*cmd, threads='2'):
    p = subprocess.run(cmd, cwd=ROOT, env={**ENV, 'LEAN_NUM_THREADS':threads},
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode or re.search(r'(?im)\b(?:warning|error)(?:\([^)]*\))?:|sorryAx', p.stdout):
        raise RuntimeError(f"{cmd} returned {p.returncode}\n{p.stdout[-5000:]}")
    return p.stdout.strip()

def inventory():
    result = {}
    for base, dirs, names in os.walk(ROOT):
        if Path(base) == ROOT:
            dirs[:] = [d for d in dirs if d != '.lake']
        for name in dirs + names:
            require(not (Path(base)/name).is_symlink(), 'Unexpected link ' + name)
        for name in names:
            path = Path(base)/name
            key = path.relative_to(ROOT).as_posix()
            if key != MANIFEST:
                result[key] = sha(path)
    return dict(sorted(result.items()))

def checksum():
    got = inventory()
    require(read(MANIFEST) == ''.join(f'{value}  {name}\n' for name,value in got.items()),
            'File inventory or SHA-256 digest differs from the sealed release.')
    return got

def declarations():
    rows = []
    require(set(FILES + [AUDIT]) == {k for k in inventory() if k.endswith('.lean')},
            'Unexpected Lean source inventory')
    for f in FILES:
        text = read(f)
        require(not re.search(r'\b(sorry|sorryAx|admit|axiom|axioms?\s*:=|unsafe|opaque|'
                              r'native_decide|implemented_by|extern|run_cmd|elab|macro|'
                              r'builtin_initialize|initialize|postulate)\b',text), f)
        require(all(a.strip() == 'set_option autoImplicit false' for a in text.splitlines()
                    if 'set_option ' in a), f + ' options')
        if f == 'LeanIV.lean':
            require(text.splitlines() == ['module'] + ['public import LeanIV.' + x for x in MODULES],
                    'The root must contain imports only')
        elif f != 'LeanIV/Bridge.lean':
            require('import LeanIV.' not in text, f + ' must have no project dependencies')
        ns = ''
        for i,line in enumerate(text.splitlines(), 1):
            if line.startswith('namespace '):
                ns = line.split()[1]
            match = re.fullmatch(r'(?:noncomputable )?(theorem|lemma|def|structure|abbrev) (\S+).*',line)
            if match:
                kind, name = match.groups()
                require(ns and re.fullmatch(r'[\w«»]+', name), f'Unparsed declaration {f}:{i}')
                rows.append((kind, ns+'.'+name, f, i))
        require(len(re.findall(r'(?m)^\s*(?:theorem|lemma)\s+',text)) ==
                sum(k in ('theorem','lemma') and file == f for k,_,file,_ in rows), f)
    require(len(rows)==len({r[1] for r in rows}), 'Duplicate declaration')
    return rows

def program(rows):
    return 'import LeanIV\n\n'+''.join('#print axioms '+n+'\n' for _,n,_,_ in rows)

def audit(rows):
    require(read(AUDIT)==program(rows), 'Incomplete axiom queries')
    txt = run('lake','env','lean','-j2','-DwarningAsError=true','-DautoImplicit=false',AUDIT)
    names = []
    for line in txt.splitlines():
        m = re.fullmatch(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",line)
        require(m, 'Unparsed Lean output ' + line)
        ax = set((m[2] or '').split(', ')) - {''}
        require(ax <= ALLOWED, 'Forbidden dependency ' + line)
        names.append(m[1].replace('«','').replace('»',''))
    require(names==[n.replace('«','').replace('»','') for _,n,_,_ in rows],
            'Missing, duplicate or reordered axiom reports')
    return txt

def lineage(rows):
    core = (SOURCE/'FormalCore.lean').read_text()
    old_log = (SOURCE/LOG).read_text()
    require(MATHLIB in old_log and LEAN in old_log, 'Baseline version changed')
    body = core[core.index('/-!'):]
    require(read('LeanIV/Part5.lean').count(body)==1, 'Original Part V proof body changed')
    for imp in core.split('/-!',1)[0].splitlines():
        if imp:
            require('public '+imp+'\n' in read('LeanIV/Part5.lean'), 'Missing '+imp)
    old = re.findall(r'^#print axioms (PartV\.\w+)',core,re.M)
    require(len(old)==34 and [n for k,n,_,_ in rows if n.startswith('PartV.')] == old,
            'Part V baseline differs')
    require(all("'"+n+"' " in old_log for n in old),'Incomplete old log')
    for f in ['U','K-I','K-II','K-III','K-IV','K-V']:
        require((FINAL/'src'/(f+'.tex')).is_file(),f)
    return old

def build():
    cfg = tomllib.loads(read('lakefile.toml'))
    require(read('lean-toolchain').strip()==TOOLCHAIN and
            cfg['leanOptions']=={'warningAsError':True,'autoImplicit':False} and
            cfg['require'][0]['rev']==MATHLIB, 'Unexpected build options or pins')
    version = run('lean','--version')
    require(LEAN in version and '4.36.0' in version, version)
    out = run('lake','build')
    require('Build completed successfully' in out, out[-500:])
    for f in FILES:
        trace = read('.lake/build/lib/lean/'+f[:-5]+'.trace')
        for key in ['-DwarningAsError=true','-DautoImplicit=false',LEAN]:
            require(key in trace, f+' missing '+key)
    packages = json.loads(read('lake-manifest.json'))['packages']
    require(any(p['name']=='mathlib' and p['rev']==MATHLIB for p in packages),'Lockfile')
    for dep in packages:
        loc = '.lake/packages/'+dep['name']
        require(run('git','-C',loc,'rev-parse','HEAD')==dep['rev'],loc)
        run('git','-C',loc,'diff','--exit-code','HEAD','--')
    return version, out

def replay():
    outputs = []
    for m in MODULES:
        module = 'LeanIV.'+m
        print('Kernel replay',module,flush=True)
        text = run('lake','env','leanchecker','-v',module, threads='1')
        require(text=='replaying '+module,text)
        outputs.append(text)
    return outputs

def check_map(rows):
    mapped = re.findall(r'^\| `([^`]+)` \| \[`([^`]+)`\]\(([^)]+)\) \| ',read('PROOF_MAP.md'),re.M)
    require(len({r[0] for r in mapped})==len(mapped),'Duplicate map key')
    require([(n,url) for _,n,url in mapped] ==
            [(n,f+'#L'+str(i)) for k,n,f,i in rows if k in ('theorem','lemma')],
            'Proof map does not match theorem names, order or source locations')

def main():
    payload = checksum()
    protected()
    rows = declarations()
    inherited = lineage(rows)
    check_map(rows)
    version, _ = build()
    print(version)
    print('Lake build passed. All project traces use -DwarningAsError=true.')
    txt = audit(rows)
    log = read(LOG)
    require('\n'+txt+'\n' in log, 'Live axioms differ from receipt')
    for name,digest in payload.items():
        if name != LOG:
            require('\n'+digest+'  '+name+'\n' in log,'Receipt digest '+name)
    count = sum(k in ('theorem','lemma') for k,_,_,_ in rows)
    print(f'{count} theorems ({len(inherited)} inherited), {len(rows)} axiom reports passed.')
    for msg in replay():
        require('\n'+msg+'\n' in log,'Missing replay evidence '+msg)
    protected()
    require(checksum()==payload,'Release changed during verification')
    print(f'SHA-256 passed for {len(payload)} of {len(payload)} release files.')
    print('All checks passed.')

if __name__ == '__main__':
    main()

