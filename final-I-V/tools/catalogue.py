"""Recompute reader page and source links in either a release or an isolated rebuild."""
import csv
from volumes import *
def table(p):
    return list(csv.DictReader(p.read_text().splitlines(),delimiter='\t'))
def techrows():return table(ROOT/'qa/statements.tsv')
def chapters():
    for t in ['U']+['K-'+k for k in GROUPS]:
        for j,(line,id_,title,topic) in enumerate(topics(t)):
            yield t,line,id_,title,topic,j
def page(k,t,off):
    n=start(k,t)+off
    return f'[{n}]({NAMES[k]}.pdf#page={n})'
def tex(t,n,label):
    return f'[{label}]({src(t).relative_to(ROOT).as_posix()}#L{n})'
def make():
    lines=['# Proof and statement index · v1.0','',
    'Use the PDF file page numbers below. The printed page number restarts in each chapter. U and K entries include definitions, arguments, examples and scope notes. Technical identifiers refer to the unchanged English TeX. A listed external input carries its own hypotheses. Inclusion here does not count as a proof.','',
    'The [378 explicit proof environments](qa/proof-ranges.tsv) are indexed separately by part and line range. Inline arguments and input theorems need not have a proof environment. See also the [assumption ledger](ASSUMPTIONS.md) and [source comparisons](CITATION_CHECK.md).','',
    '## Common chapter and five syntheses','',
    'ID | Section | Role | Reading | Integrated | Separate part | TeX line',
    '---|---|---|---:|---:|---:|---:']
    ledger=['# Assumptions and implications · v1.0','',
    'Read each row in its stated background. A sufficient test need not be necessary. A replacement of a premise need not enlarge the class of realized physical models. Expressions in the linked Reading pages fix all quantifiers. The [index](PROOF_INDEX.md) locates the full technical statements.','',
    '**Order of use.** V can feed III after the joint pulse and implementation tests. IV provides a separate limiting example. II starts from ordered words and can supply signs for I only after matching labels and controlling partial diagonals in U.5. Comparing representations across these routes requires U.3. No step infers the joint spacetime data from state positivity alone.']
    keys={}
    for row in (ROOT/'src/conditions.txt').read_text().splitlines():
        if not row.strip():continue
        i,a,b=row.split('|')
        assert i not in keys
        keys[i]=(a,b)
    for t,n,i,title,topic,j in chapters():
        part=page(t[2:],t,j)if t!='U' else '2–10 in each'
        lines.append(f'{i} | {title} | {topic} | {page("short",t,j)} | {page("full",t,j)} | {part} | {tex(t,n,n)}')
        if j==0:ledger.extend(['','## '+t+' · '+TITLES[t],'','Section | Inputs or test | Implication and boundary','---|---|---'])
        a,b=keys.pop(i)
        ledger.append(f'[{i}](Reading-I-V.pdf#page={start("short",t)+j}) | {a} | {b}')
    assert not keys
    for v in TECH:
        t='T-'+v
        lines.extend(['','## '+t+' · '+TITLES[t],'','Statement | Title | Identifier | Local page | Integrated | Separate part | TeX line','---|---|---|---:|---:|---:|---:'])
        for row in techrows():
            if row['part']!=v:continue
            n=row['line'];j=int(row['page'])-1
            name=row['title'].replace('|',r'\|').replace(r"\'o",'ó').replace(r'\cite{GL}','[GL]').replace('--','–')
            lines.append(f'{row["kind"]} {row["number"]} | {name} | `{row["label"]}` | {j+1} | {page("full",t,j)} | {page(v.split("-")[0],t,j)} | {tex(t,n,n)}')
    return {'PROOF_INDEX.md':'\n'.join(lines)+'\n','ASSUMPTIONS.md':'\n'.join(ledger)+'\n'}
if __name__=='__main__':
    for name,data in make().items():(ROOT/name).write_text(data)

