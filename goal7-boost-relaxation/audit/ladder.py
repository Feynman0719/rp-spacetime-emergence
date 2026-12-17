"""Validate source anchors and build a line-level inventory from the reviewed decisions."""
from pathlib import Path
from hashlib import sha256
from collections import Counter
import re, csv, sys, io
ROOT=Path(__file__).resolve().parents[1]
A=ROOT.parent/'goal6-local-algebras'
write=sys.argv[1:]==['--write']
if not write and sys.argv[1:]: raise ValueError(sys.argv)
def emit(file,body):
    p=ROOT/file
    if write: p.write_text(body)
    elif p.read_text()!=body: raise ValueError(file)
def table(file,rows):
    f=io.StringIO()
    csv.writer(f,lineterminator='\n').writerows(rows)
    emit(file,f.getvalue())
sources={p.name:p.read_text().splitlines() for p in sorted((A/'src').glob('*.tex'))}
beg=re.compile(r'\\begin\{(inputthm|definition|theorem|proposition|corollary|counterexample|lemma|example)\}\[(.*?)\]')
anchors={(f,n):(m[1],m[2]) for f,v in sources.items() for n,s in enumerate(v,1) if (m:=beg.search(s))}
index=dict((i,(f,int(n))) for i,f,n in re.findall(r'(?m)^\| \[(\d+\.\d+)\].*?\(src/([\w-]+\.tex)#L(\d+)\)',(A/'PROOF_INDEX.md').read_text()))
assert set(anchors)==set(index.values()) and len(anchors)==len(index)
note="""# Wedge boost audit of Part VI A

The table is a source audit only. The argument in Part VII on changing implementers is separate. Anchors are one-based under `../goal6-local-algebras/src/`. The baseline in `setting.tex:5–17` bundles duality, standardness, covariance and exact boosts. The table removes unused boost inputs, retaining all other hypotheses including model-specific ones. Each row gives the strongest use across clauses. The text separates weaker clauses. An input derived in that very statement is recorded as output.

* **A** uses identification with the supplied representation, directly, through a cited step, or via canonical localization. It flags a dependence of this proof. It makes no logical necessity claim for the abstract conclusion. In particular a strip of positive width can suffice for some analytic steps. The original normalization fixes the imaginary endpoint in other steps.
* **B** uses the prescribed action of modular groups on the wedge family and the translation law, allowing an internal difference. The recovery clause of 4.4 has this status. There is no stand-alone B-only proof for the whole of 8.1 in the source. Its final lift argument invokes the actual group image. The B version is proved separately in Part VII.
* **C** uses only modular conjugation of translations. In 8.2 a wedge normalizer preserves its own vacuum Tomita operator and Borchers scaling excludes equality. The faithful translation argument is independent.
* **0** lies below C. Ordinary Tomita theory, duality, external model formulas, time translations, Wigner data supplied independently, and geometric *interval* flows are allowed as specified. A 0 entry never asserts validity from positive translations alone. When instantiated with a canonical example an imported fact may itself use A, as specified in the notes.

The level column gives the original proof route. The next column gives the weakest documented route in this release for the boost part in four dimensions unless indicated, retaining all independent inputs. For 4.9–4.13 the B upgrade is on the given canonical irreducible one-particle system, retaining also the reflection input. The qualified alternatives for 4.5 and 4.15 use the extra conditions of VII §3. A starred entry uses a separate Part VII argument. For dimensions other than four use the source column except where the individual proof specifies otherwise. The ancillary lines in §1, §12, figures and bibliography contain no additional numbered assertions. [All source lines](data/source_lines.csv) are indexed by hash, including unassigned context. [Decisions](audit/decisions.txt) are human mathematical judgments. The checker verifies coverage and references only.

| A no. | Statement | Original | Route | Source and spans | Reason |
|---|---|---|---|---|---|
"""
out=[['id','title','proof','route_4d','file','lines','dependency']]
refs={}
for row in (ROOT/'audit/decisions.txt').read_text().splitlines():
    i,t,r,note1=row.split(' ',3)
    f,n=index[i]
    kind,title=anchors[f,n]
    for a,b in re.findall(r'(\d+)-(\d+)',r):
        assert 1<=int(a)<=int(b)<=len(sources[f]),(i,a,b)
        for j in range(int(a),int(b)+1): refs.setdefault((f,j),[]).append(i)
    assert i in refs[f,n] and t in ['A','B','C','0']
    route='B*' if i in '6.2 6.4 6.5 7.1 7.3 7.5 7.7 7.8 7.9 7.11 8.1 8.3'.split() else t
    if i.startswith('7.') and t=='A' and i!='7.2': route='C*'
    if i=='8.4': route='C* (2D)'
    if i=='11.12': route='B* (full), 0 (axis)'
    if i in ['4.9','4.10','4.12','4.13']: route='B* (fixed radius)'
    if i=='4.4': route='A (spin), B (join)'
    if i=='4.5': route='A or B* + local calibration'
    if i=='4.15': route='A or C* + band bounds'
    note+=f'| {i} | {title} | {t} | {route} | [{f}:{r}](../goal6-local-algebras/src/{f}#L{n}) | {note1} |\n'
    out.append([i,title,t,route,f,r,note1])
assert [r[0] for r in out[1:]]==list(index)
lines=[['source','line','ids','sha256_line_without_newline','features']]
for f,v in sources.items():
    for n,s in enumerate(v,1):
        features=re.findall(r'\\(?:Delta|Lambda|eqref|lref|tref|pref|cite|label)\b(?:\{[^}]*\})?|modular|boost|Borchers|Tomita|rapidity',s,re.I)
        lines.append([f,n,' '.join(refs.get((f,n),[])),sha256(s.encode()).hexdigest(),' '.join(features)])
emit('DEPENDENCIES.md',note)
table('data/ladder.csv',out)
table('data/source_lines.csv',lines)
print('Source inventory',len(sources),'files',len(lines)-1,'lines',len(index),'numbered entries')
print('Original routes',dict(Counter(r[2] for r in out[1:])))
