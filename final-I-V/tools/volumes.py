"""Common page map for readers, covers, indices and validation."""
from typesetting import *
from protect import OLD
TITLE='From Observation Records to Spacetime'
NAMES=dict(IDS,short='Reading-I-V',full='Integrated-I-V')
VOLUMES=list(NAMES)
DATA={
'I':('Reflection positivity and spectra','Which reflections fix the metric and the scalar measure?',
     'The observable net still requires a law and suitable surface observables.'),
'II':('Exchange signs and charges','When does a separated exchange test determine the sign?',
      'A charge extension and a sector identification require additional evidence.'),
'III':('Modular geometry and local fields','How much of the wedge representation is generated locally?',
       'The central rotation is identified first on the locally generated space.'),
'IV':('Finite cuts and continuum limits','How does a uniform algebra test differ from a fixed packet test?',
      'A modular clock and its associated translation have different parameters.'),
'V':('Time records and spacetime','Which joint records can encode a covariant wedge net?',
     'Unrestricted wedge letters can already encode the entire target class.'),
'short':('Reading edition','Which inputs lead from records to translations, wedges and fields?',
         'The common chapter and five arguments can be read independently of the appendices.'),
'full':('Integrated edition','Which inputs lead from records to translations, wedges and fields?',
        'Each part includes its technical derivations, original numbering and references.')}
INFO={k:dict(title=v[0])for k,v in DATA.items()}
TITLES={'U':'Common conventions and dependencies',**{'K-'+k:DATA[k][0]for k in GROUPS},
'T-I':'Euclidean reconstruction','T-II':'Statistics and local charges',
'T-III-A':'Modular emergence','T-III-B':'Spinor and vector fields','T-IV':'Microscopic models and finite cuts','T-V':'Informational reconstruction'}
def volfile(k):return ROOT/(NAMES[k]+'.pdf')
def topics(t):
    return [(i,*m.groups()) for i,s in enumerate(src(t).read_text().splitlines(),1) if (m:=re.match(r'^\\topic\{([^}]+)\}\{([^}]+)\}\{([^}]+)\}',s))]
def plan(k):
    tags=['U']
    for g in ([k] if k in GROUPS else GROUPS):
        tags.append('K-'+g)
        if k!='short':tags.extend('T-'+v for v in GROUPS[g])
    out=[];startpage=2
    for t in tags:
        n=int(re.search(r'\((\d+) pages,',(ROOT/'qa'/(t+'.log')).read_text())[1])
        if not t.startswith('T-'):assert n==len(topics(t))
        out.append(dict(tag=t,title=t+'   /   '+TITLES[t],pages=n,start=startpage,end=startpage+n-1,path=pdf(t)))
        startpage+=n
    return out
def count(k):return plan(k)[-1]['end']
def start(k,t):return next(z['start']for z in plan(k)if z['tag']==t)

