#!/usr/bin/env python3
"""Release and upstream content verification. Use --deep for an isolated PDF rebuild."""
import sys, re, argparse, subprocess, os
from pathlib import Path
sys.dont_write_bytecode=True
if not __debug__:raise RuntimeError('The verifier requires Python without -O.')
sys.path.insert(0,str(Path(__file__).resolve().parent/'tools'))
from protect import ROOT, OLD, SRC, sha, protected
from catalogue import table, techrows, make, chapters
from volumes import VOLUMES, TECH, IDS, GROUPS, src, volfile, count
from protection_report import check as check_content
from review_checks import run as review

def inventory():
    return sorted(p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file() and p!=ROOT/'MANIFEST.sha256')
def sums(base):
    rows={}
    for line in (base/'MANIFEST.sha256').read_text().splitlines():
        digest,name=line.split('  ',1)
        assert re.fullmatch('[0-9a-f]{64}',digest) and name not in rows,name
        assert not Path(name).is_absolute() and '..' not in Path(name).parts
        rows[name]=digest
    for name,digest in rows.items():assert sha(base/name)==digest,name
    return rows
def release():
    assert not any(p.is_symlink()for p in ROOT.rglob('*'))
    files=inventory()
    assert sorted(sums(ROOT))==files,'Inventory mismatch'
    assert set(['AUDIT_REPORT.md','ASSUMPTIONS.md','PROOF_INDEX.md','CITATION_CHECK.md','verify.py','verification.log','SUMMARY_KO.md','README.md'])<=set(files)
    assert sorted(f for f in files if f.endswith('.pdf'))==sorted(volfile(k).name for k in VOLUMES)
    print('Release SHA-256 and exact inventory verified for',len(files),'files (manifest excluded).')
def upstream():
    assert len(sums(OLD))==184
    inputs=table(OLD/'qa/inputs.tsv')
    assert len(inputs)==350
    for r in inputs:assert sha(SRC/r['path'])==r['sha256'],r['path']
    shared=table(OLD/'qa/shared.tsv')
    assert len(shared)==4
    for r in shared:
        assert sha(SRC/'goal1-aqft-rev2'/r['I file'])==sha(SRC/'goal2-aqft-full-rev2'/r['II file'])==r['sha256']
    total=0
    for g in TECH:
        old=OLD/'parts'/IDS[g.split('-')[0]]/('Technical-'+g)
        p=src('T-'+g)
        assert sha(p)==sha(old/'paper.tex')
        if g=='IV':assert sha(p.parent/'results/plot.csv')==sha(old/'results/plot.csv')
        q=ROOT/'qa'/('T-'+g+'.tsv')
        assert sha(q)==sha(OLD/'qa'/('tech-'+g+'-anchors.tsv'))
        total+=len(table(q))
    assert total==860
    print('Predecessor manifest 184/184, source ledger 350/350, shared I-II files 4/4, technical TeX 6/6, plot and 860 label records match.')
def index():
    new=techrows();previous=table(OLD/'qa/statements.tsv')
    assert len(new)==len(previous)==453
    for r,p in zip(new,previous):
        assert all(r[k]==p[k]for k in p if k!='kind')
    core=list(chapters());ids=[v[2]for v in core]
    assert len(set(ids))==len(core)==70 and [i for i in ids if i!='II.2c']==[r['id']for r in table(OLD/'qa/chapters.tsv')]
    proofs=ROOT/'qa/proof-ranges.tsv'
    assert sha(proofs)==sha(OLD/'qa/proof-ranges.tsv')
    lines={v:src('T-'+v).read_text().splitlines()for v in TECH}
    rows=table(proofs)
    assert len(rows)==378
    for r in rows:
        s=lines[r['part']]
        assert r'\begin{proof}' in s[int(r['start'])-1] and r'\end{proof}' in s[int(r['end'])-1]
    for name,text in make().items():assert (ROOT/name).read_text()==text,name
    for f in list(ROOT.glob('*.md'))+list((ROOT/'src').rglob('*.tex')):
        s=f.read_text()
        if f.name!='SUMMARY_KO.md':assert not re.search('[가-힣]',s),f
        if f.suffix!='.md':continue
        for url in re.findall(r'\]\(([^)\n]+)\)',s):
            if url.startswith('https://'):continue
            path,_,frag=url.partition('#')
            p=ROOT/path
            assert p.is_file()and p.resolve().is_relative_to(ROOT),(f,url)
            if frag.startswith('page='):
                assert 1<=int(frag[5:])<=next(count(k) for k in VOLUMES if p==volfile(k)),url
            elif frag.startswith('L'):assert 1<=int(frag[1:])<=len(p.read_text().splitlines()),url
    print('Indexed 69 inherited topics plus II.2c, 453 technical entries and 378 proof ranges. Local Markdown targets checked.')
def pdf_records():
    rows=table(ROOT/'qa/pdf.tsv')
    assert len(rows)==7 and len(list((ROOT/'qa').glob('*.log')))==12
    for log in (ROOT/'qa').glob('*.log'):assert len(log.read_text().splitlines())==2,log
    for k,r in zip(VOLUMES,rows):
        p=volfile(k)
        assert p.name==r['file'] and count(k)==int(r['pages'])==1+int(r['matched content pages'])
        assert r['low-res pixels and text']=='ok'
        data=p.read_bytes()
        assert data.startswith(b'%PDF-')and data.rstrip().endswith(b'%%EOF')
        assert len(re.findall(rb'/Type\s*/Page\b',data))==count(k),p.name
    print('Seven release PDF page counts and 12 TeX build records match the validated page ledger.')
def deep():
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
    runtime=Path.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3'
    exe=os.environ.get('FINAL_IV_PYTHON')or(str(runtime)if runtime.exists()else sys.executable)
    sys.stdout.flush()
    subprocess.run([exe,'-B',str(ROOT/'tools/deep_check.py')],env=env,check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--deep',action='store_true',help='Rebuild in an ephemeral directory and compare all pages and bytes.')
    p.add_argument('--strict-metadata',action='store_true',help='Additionally require complete metadata equality with the original inventory.')
    opt=p.parse_args()
    release();upstream();index();review();pdf_records()
    if opt.deep:deep()
    check_content()
    if opt.strict_metadata:protected()
    print('Scope: release checks and protected paths and contents. See the separate metadata finding above.')
    print('All checks passed.')
