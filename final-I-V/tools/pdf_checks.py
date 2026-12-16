"""Validate the actual reader-facing PDF files, not just compilation output."""
from volumes import *
from pypdf import PdfReader
from pypdf.generic import NullObject
import pypdfium2 as pdfium
from hashlib import sha256
from functools import lru_cache
import re
def pcoords(v):
    return (str(v.typ),tuple(None if isinstance(z,NullObject) else round(float(z),4) for z in v.dest_array[2:]))
def bookmarks(r,seq,off=0):
    entries=[]
    for item in seq:
        if isinstance(item,list):
            entries.extend(bookmarks(r,item,off))
        else:
            pg=r.get_destination_page_number(item)
            assert pg is not None and 0<=pg<len(r.pages)
            entries.append((item.title,off+pg,pcoords(item)))
    return entries
def actions(page,prefix):
    ans=[]
    for ref in page.get('/Annots',[]):
        a=ref.get_object()
        assert a['/Subtype']=='/Link'
        where=tuple(round(float(x),4) for x in a['/Rect'])
        act=a['/A']
        if act['/S']=='/URI':
            ans.append(('URL',str(act['/URI']),where))
        else:
            assert act['/S']=='/GoTo'
            ans.append(('GOTO',prefix+str(act['/D']),where))
    return ans
@lru_cache(None)
def renders(path):
    """Hash low-resolution raster, decoded text and page geometry to catch resource loss."""
    r=pdfium.PdfDocument(path)
    allpages=[]
    try:
        for j in range(len(r)):
            p=r[j]
            tp=p.get_textpage()
            s=tp.get_text_bounded()
            tp.close()
            assert s.strip() and '/Users/' not in s and '\ufffd' not in s,(str(path),j+1,'text')
            assert '??' not in s,(str(path),j+1,'unresolved refs')
            img=p.render(scale=.50,draw_annots=False)
            pix=bytes(img.buffer)
            assert min(pix)<170 and max(pix)>205 and len(set(pix))>4,(path,j+1,'blank')
            allpages.append((p.get_size(),sha256(s.encode()).hexdigest(),sha256(pix).hexdigest()))
            img.close()
            p.close()
    finally:r.close()
    return tuple(allpages)
def check_pdf(k,raster=True):
    path=volfile(k)
    dst=PdfReader(path,strict=True)
    N=count(k)
    assert len(dst.pages)==N and not dst.is_encrypted
    expected_names={}
    if raster:
        heights=renders(path)
        assert len(heights)==N
    expected_outline=[]
    for it in plan(k):
        offset=it['start']-1
        tag=it['tag']
        prefix=tag+'__'
        sub=PdfReader(it['path'],strict=True)
        n=len(sub.pages)
        assert n==it['pages']
        if raster:
            source=renders(it['path'])
            assert source==heights[offset:offset+n],(path,tag,'raster or text',[j+1 for j in range(n) if source[j]!=heights[offset+j]][:8])
        expected_outline.extend([(it['title'],offset,('/Fit',()))]+bookmarks(sub,sub.outline,offset))
        names=sub.named_destinations
        for name,v in names.items():
            p=sub.get_destination_page_number(v)
            assert p is not None and p>=0
            expected_names[prefix+name]=(offset+p,pcoords(v))
        for i,page in enumerate(sub.pages):
            target=dst.pages[offset+i]
            assert page.get_contents().get_data()==target.get_contents().get_data(),(path,tag,i,'content stream')
            assert list(page.mediabox)==list(target.mediabox)
            assert actions(page,prefix)==actions(target,''),(path,i,tag,'annotation mismatch')
        sub.close()
    allnames={a:(dst.get_destination_page_number(b),pcoords(b)) for a,b in dst.named_destinations.items()}
    assert allnames==expected_names,(k,len(allnames),len(expected_names),'destination drift')
    actual_book=bookmarks(dst,dst.outline)
    assert actual_book[0][1]==0 and actual_book[1:]==expected_outline,(k,'bookmarks')
    gotos=[];urls=[]
    for page in dst.pages[1:]:
        for tp,label,where in actions(page,''):
            if tp=='GOTO':
                assert label in expected_names and expected_names[label][0] in range(N)
                gotos.append(label)
            else:
                assert '/Users/' not in label and not label.startswith('file:')
                urls.append(label)
    index={p.indirect_reference.idnum:i+1 for i,p in enumerate(dst.pages)}
    menu=[index[link.get_object()['/Dest'][0].idnum] for link in dst.pages[0]['/Annots']]
    assert menu==[z['start'] for z in plan(k) if k in GROUPS or not z['tag'].startswith('T-')],(k,menu)
    dst.close()
    row=(path.name,N,len(allnames),len(actual_book),len(gotos),len(menu),len(urls),N-1,'ok' if raster else 'not run')
    return row
def status(raster=True,live=False):
    head='file\tpages\tnamed\tbookmarks\tinternal\tmenu\texternal\tmatched content pages\tlow-res pixels and text'
    tmp=[head]
    for k in VOLUMES:
        stats=check_pdf(k,raster)
        tmp.append('\t'.join(map(str,stats)))
        if live:print(tmp[-1],flush=True)
    return '\n'.join(tmp)+'\n'
if __name__=='__main__':
    (ROOT/'qa/pdf.tsv').write_text(status(live=True))

