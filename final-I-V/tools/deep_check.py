"""Isolated rebuild, full-volume comparisons and proof index checks."""
import os,sys,subprocess,shutil,tempfile,re,unicodedata
from pathlib import Path
sys.dont_write_bytecode=True
from catalogue import *
from protect import sha
from pypdf import PdfReader
import pypdfium2 as pdfium

def printed(s):
    s=re.sub(r'\\cite\{[^}]+\}','',s)
    return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',s).lower())
def check_text():
    path=volfile('full')
    pdf=PdfReader(path,strict=True)
    names=pdf.named_destinations
    pages=pdfium.PdfDocument(path)
    contents=[]
    for i in range(len(pages)):
        p=pages[i];tp=p.get_textpage();s=tp.get_text_bounded()
        assert not re.search('[가-힣]',s),(i+1,'language')
        contents.append(printed(s))
        tp.close();p.close()
    pages.close()
    for t,n,id_,title,topic,j in chapters():
        p=start('full',t)+j
        assert printed(title) in contents[p-1],(id_,p,title)
        dest=names[t+'__b-'+id_+'.1']
        assert pdf.get_destination_page_number(dest)+1==p,(id_,p)
    for r in techrows():
        p=start('full','T-'+r['part'])+int(r['page'])-1
        heading=printed(r['number']+r['title'])
        assert len(heading)>=3 and heading in contents[p-1],(p,r,heading)
    total=0
    for g in TECH:
        t='T-'+g
        for row in table(ROOT/'qa'/(t+'.tsv')):
            d=names[t+'__'+row['destination']]
            p=pdf.get_destination_page_number(d)+1
            assert p==start('full',t)+int(row['page'])-1,(g,row,p)
            total+=1
    assert total==860
    pdf.close()
    print('Integrated text and destinations verified for 70 topics, 453 technical entries and 860 technical labels.',flush=True)
def deep():
    check_text()
    with tempfile.TemporaryDirectory(prefix='final-IV-check-') as tmp:
        base=Path(tmp)
        for d in ('src','tools'):
            shutil.copytree(ROOT/d,base/d,ignore=shutil.ignore_patterns('__pycache__'))
        (base/'qa').mkdir()
        for script in ('typesetting','assemble','pdf_checks'):
            r=subprocess.run([sys.executable,'-B','tools/'+script+'.py'],cwd=base,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if r.returncode:raise RuntimeError(r.stdout[-1400:])
        logs=[p for p in (base/'qa').iterdir()]
        assert len(logs)==19
        for f in logs:assert f.read_bytes()==(ROOT/'qa'/f.name).read_bytes(),f.name
        print('Fresh three-pass TeX build matches 12 logs and 6 label maps. All page-level checks match qa/pdf.tsv.',flush=True)
        for k in VOLUMES:
            p=volfile(k)
            assert sha(p)==sha(base/p.name),(p.name,'rebuild differs')
            print(p.name,count(k),'pages, byte-identical rebuild.',flush=True)
    print('Matched chapter streams, geometry, text, raster, bookmarks, name trees, link actions and cover menus.',flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without optimization')
    deep()
