"""Single-page linked contents, A4."""
from volumes import *
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
def cover(k):
    path=TEMP/('cover-'+k+'.pdf')
    c=Canvas(str(path),pagesize=A4,invariant=1)
    H=A4[1];W=A4[0]
    ink='#162F47';teal='#046B65';grey='#405A72';line='#B5CDCE';white='#FFFFFF'
    def label(x,y,s,sz=11,col=ink,font='Helvetica',right=False,limit=476):
        assert c.stringWidth(s,font,sz)<=limit,(s,sz)
        c.setFillColor(HexColor(col));c.setFont(font,sz)
        (c.drawRightString if right else c.drawString)(x,y,s)
    def bar(y):
        c.setLineWidth(.55);c.setStrokeColor(HexColor(line));c.line(55,y,W-55,y)
    bold='Helvetica-Bold'
    c.setFillColor(HexColor(ink));c.rect(0,H-273,W,273,stroke=0,fill=1)
    c.setFillColor(HexColor(teal));c.rect(55,H-52,25,4,stroke=0,fill=1)
    label(91,H-54,('PART  '+k if k in GROUPS else 'PARTS  I - V')+'     /     RESEARCH EDITION',10,'#A1DBD2',bold)
    label(W-55,H-54,'DEC 2026     /     v1.0',10,white,bold,True)
    for y,s in [(H-119,'From Observation Records'),(H-164,'to Spacetime')]:
        label(53,y,s,39,white,'Times-Bold',limit=490)
    label(55,H-223,DATA[k][0],19,'#A1DBD2',bold)
    label(55,516,DATA[k][1],15,ink,'Times-Bold',limit=489)
    label(55,490,DATA[k][2],11,grey)
    label(55,437,'CONTENTS',10,teal,bold)
    label(W-55,437,'PDF PAGES',9,teal,bold,True)
    menu=[z for z in plan(k)if k in GROUPS or not z['tag'].startswith('T-')]
    links=[];h=47 if len(menu)>4 else 60
    for i,z in enumerate(menu):
        top=421-h*i;mid=top-h/2-4
        bar(top)
        end=menu[i+1]['start']-1 if i+1<len(menu)else count(k)
        tag=z['tag']
        label(55,mid,tag if k in GROUPS else tag.removeprefix('K-'),11,teal,bold)
        label(121,mid,TITLES[tag],13,ink,'Helvetica',limit=335)
        label(W-55,mid,f"{z['start']} – {end}",12,grey,'Helvetica',True)
        links.append((54,top-h,W-55,top,z['start']))
    bar(421-h*len(menu))
    label(55,94,'Select a row or use the bookmarks. Printed page numbers restart in each chapter.',10,grey)
    label(55,64,'U    Common chapter       K    Synthesis       T    Technical chapter',10,teal,bold)
    label(W-55,64,str(count(k))+' pages',10,teal,bold,True)
    c.showPage();c.save()
    return path,links
