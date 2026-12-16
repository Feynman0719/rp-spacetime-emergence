"""Run in fresh subdirectories so TeX never writes to a source tree."""
import os,sys,shutil,tempfile,re,subprocess
from pathlib import Path
from protect import ROOT
GROUPS={'I':['I'],'II':['II'],'III':['III-A','III-B'],'IV':['IV'],'V':['V']}
IDS={k:f'Part-{i:02}-{k}'for i,k in enumerate(GROUPS,1)}
TECH=[v for ls in GROUPS.values()for v in ls]
TEMP=ROOT/'tmp/pdfs'
def src(t):
    return ROOT/'src'/('Technical-'+t[2:]+'/paper.tex' if t.startswith('T-')else t+'.tex')
def pdf(t):return TEMP/(t+'.pdf')
def compile_one(t):
    TEMP.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=TEMP) as directory:
        w=Path(directory)
        p=src(t)
        shutil.copyfile(p,w/p.name)
        if t=='T-IV':shutil.copytree(p.parent/'results',w/'results')
        if not t.startswith('T-'):shutil.copyfile(p.parent/'style.tex',w/'style.tex')
        for _ in range(3):
            sub=subprocess.run(['pdflatex','-no-shell-escape','-file-line-error','-halt-on-error','-interaction=nonstopmode',p.name],cwd=w,env=dict(os.environ,TZ='UTC',SOURCE_DATE_EPOCH='1797379200',FORCE_SOURCE_DATE='1'),stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if sub.returncode:
                print(sub.stdout.decode(errors='replace')[-1200:])
                raise SystemExit(1)
        log=(w/(p.stem+'.log')).read_text(errors='replace')
        alerts=[s for s in log.splitlines()if re.search('Overfull|Missing character|Warning.*(undefined|multiply defined|Rerun|rerun|destination|same identifier|Font shape|substituted|Token not allowed|headheight)',s)]
        s=next(s for s in log.splitlines()if s.startswith('Output written on '))
        print(t,s,alerts[:4],flush=True)
        (ROOT/'qa'/(t+'.log')).write_text('pdfLaTeX, three passes\n'+s+'\n'+''.join(z+'\n' for z in alerts))
        shutil.copyfile(w/(p.stem+'.pdf'),pdf(t))
        if t.startswith('T-'):
            aux=(w/'paper.aux').read_text(errors='replace')
            rows=[z for z in re.findall(r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{(\d+)\}\{.*\}\{([^{}]+)\}\{\}\}\s*$',aux,re.M)if '@cref'not in z[0]]
            (ROOT/'qa'/(t+'.tsv')).write_text('anchor\tnumber\tpage\tdestination\n'+''.join('\t'.join(z)+'\n'for z in rows))
if __name__=='__main__':
    for t in sys.argv[1:] or ['U',*['K-'+k for k in GROUPS],*['T-'+k for k in TECH]]:compile_one(t)
