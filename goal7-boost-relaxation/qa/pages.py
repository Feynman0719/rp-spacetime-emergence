"""Render each release page and check links, page geometry, and theorem anchors."""
from pathlib import Path
from subprocess import run
import re
from PIL import Image, ImageChops
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'.scratch'/'pages'
out.mkdir(parents=True,exist_ok=True)
sheets=[]
def check(ok,msg):
    if not ok:
        raise ValueError(msg)
for stem,expected in [('Technical-VII',17),('K-VII',2)]:
    p=ROOT/(stem+'.pdf')
    pdf=PdfReader(p,strict=True)
    check(len(pdf.pages)==expected,'page count')
    check(pdf.metadata.title and pdf.metadata.author,'metadata')
    check(all(0<=pdf.get_destination_page_number(v)<expected for v in pdf.named_destinations.values()),'link')
    check(sum(key.startswith('theorem.') for key in pdf.named_destinations)==(21 if expected==17 else 0),'anchors')
    run(['pdftoppm','-png','-r','92',str(p),str(out/stem)],check=True)
    files=sorted(out.glob(stem+'-*.png'))
    check(len(files)==expected,'render count')
    print(stem,'pages',expected,'destinations',len(pdf.named_destinations))
    for i,(page,fn) in enumerate(zip(pdf.pages,files),1):
        raw=page.extract_text()
        check(len(raw)>800 and '??' not in raw and '\ufffd' not in raw,'page text')
        im=Image.open(fn).convert("RGB")
        w,h=im.size
        x,y,r,b=ImageChops.difference(im,Image.new("RGB",im.size,"white")).getbbox()
        check(min(x,y,w-r,h-b)>18,'margin')
        print('page %2d   characters %4d   minimum clear edge %d px'%(i,len(raw),min(x,y,w-r,h-b)))
        im.thumbnail((250,356))
        sheets.append(im)
overview=Image.new("RGB",(5*254,4*361),'#ccd3d5')
for j,im in enumerate(sheets):
    overview.paste(im,(j%5*254+2,j//5*361+2))
overview.save(out/'overview.png')
print('PASS  renders and structural checks')
