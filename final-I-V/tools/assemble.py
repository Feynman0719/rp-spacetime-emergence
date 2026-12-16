"""Combine the corrected research documents while isolating TeX link names."""
import sys
from pypdf import PdfReader,PdfWriter
from pypdf.generic import Fit,TextStringObject,ArrayObject,NameObject,NullObject
from pypdf.annotations import Link
from covers import cover
from volumes import *
def fit(dest):
    return Fit(str(dest.typ),[float(f) if not isinstance(f,NullObject) else None for f in dest.dest_array[2:]])
def duplicate_tree(outer,writer,reader,parent,offset):
    marker=None
    for node in outer:
        if isinstance(node,list):
            duplicate_tree(node,writer,reader,marker or parent,offset)
            continue
        p=reader.get_destination_page_number(node)
        assert p is not None and p>=0
        marker=writer.add_outline_item(node.title,offset+p,parent=parent,fit=fit(node),is_open=False)
def combine(k):
    w=PdfWriter()
    front,links=cover(k)
    readers=[PdfReader(front)]
    w.add_page(readers[0].pages[0])
    w.add_outline_item('Contents',0,bold=True)
    names={}
    for it in plan(k):
        tag=it['tag'];prefix=tag+'__';r=PdfReader(it['path'])
        readers.append(r);offset=len(w.pages)
        assert offset==it['start']-1 and len(r.pages)==it['pages']
        old=r.named_destinations
        for pg in r.pages:
            cp=w.add_page(pg,excluded_keys=['/Annots'])
            for an in pg.get('/Annots',[]):
                # Exclude the foreign page reference and the writer's automatic
                # destination reuse. Reinsert each link in its own namespace.
                d={key:val for key,val in an.get_object().items() if key!='/P'}
                a=w.add_annotation(cp,d)
                assert a['/Subtype']=='/Link'
                act=a['/A']
                assert str(act['/S']) in ('/URI','/GoTo')
                if act['/S']=='/GoTo':
                    dest=str(act['/D'])
                    if dest in old:
                        act[NameObject('/D')]=TextStringObject(prefix+dest)
                    else:
                        assert dest.startswith(prefix) and dest[len(prefix):] in old
        for name,d in old.items():
            np=r.get_destination_page_number(d)
            assert np is not None and np>=0
            arr=ArrayObject([w.pages[offset+np].indirect_reference,*d.dest_array[1:]])
            assert prefix+name not in names
            names[prefix+name]=arr
        root=w.add_outline_item(it['title'],offset,bold=True,is_open=tag=='U' or tag.startswith('K-'),
                    color=(0.04,0.34,0.34))
        duplicate_tree(r.outline,w,r,root,offset)
    for key in sorted(names):
        w.add_named_destination_array(TextStringObject(key),names[key])
    for x,y,x2,y2,pgnum in links:
        w.add_annotation(0,Link(rect=(x,y,x2,y2),target_page_index=pgnum-1))
    w.add_metadata({'/Title':TITLE+'  /  '+INFO[k]['title'],'/Subject':'Parts I-V | Research edition v1.0 | December 2026','/Author':'','/Producer':'Research edition v1.0'})
    w.page_mode='/UseOutlines'
    assert len(w.pages)==count(k)
    path=volfile(k);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('wb') as out:w.write(out)
    print(path.name,len(w.pages),'pages',len(names),'named destinations',flush=True)
    w.close()
    for r in readers:r.close()
if __name__=='__main__':
    for k in sys.argv[1:] or VOLUMES:combine(k)

