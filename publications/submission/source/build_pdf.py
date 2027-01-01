from pathlib import Path
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject as N, FloatObject as F, ArrayObject, DecodedStreamObject
import re
def arr(seq):
    return ArrayObject([F(x) for x in seq])
Path('vector').mkdir(exist_ok=True)
for name,images in [('MiOyster_v2',{3:'Fig1',4:'Fig2',5:'Fig3',7:'Fig4',8:'Fig5'}),('Supplementary',{5:'FigS1',8:'FigS2'})]:
    doc=PdfWriter(clone_from='docs/'+name+'.pdf')
    sources=[]
    for num,img in images.items():
        page=doc.pages[num-1]
        xobjs=page['/Resources']['/XObject']
        labels=re.findall(rb'(/Im[0-9]+) Do',page.get_contents().get_data())
        assert len(labels)==1
        key=N(labels[0].decode())
        im=xobjs[key]
        sr=PdfReader('figures/'+img+'.pdf')
        sources.append(sr)
        fp=sr.pages[0]
        w,h=map(float,(fp.mediabox.width,fp.mediabox.height))
        assert abs(w/h-im['/Width']/im['/Height'])<.001
        stream=DecodedStreamObject()
        stream.set_data(fp.get_contents().get_data())
        stream=stream.flate_encode()
        stream.update({N('/Type'):N('/XObject'),N('/Subtype'):N('/Form'),N('/BBox'):arr([0,0,w,h]),N('/Matrix'):arr([1/w,0,0,1/h,0,0]),N('/Resources'):fp['/Resources'].clone(doc)})
        xobjs[key]=doc._add_object(stream)
    doc.compress_identical_objects(remove_identicals=True,remove_orphans=True)
    doc.write('vector/'+name+'.pdf')
    test=PdfReader('vector/'+name+'.pdf')
    print(name,len(test.pages),[int(p.mediabox.width) for p in test.pages])
