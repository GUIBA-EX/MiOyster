"""Typeset the two Markdown sources as vector PDFs and native-text Word documents."""
from pathlib import Path
from io import BytesIO
from html import escape
import re
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.pdfbase.pdfmetrics import stringWidth
from pypdf import PdfReader,PdfWriter,Transformation
from docx import Document
from docx.shared import Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.section import WD_SECTION,WD_ORIENT
from docx.enum.table import WD_ROW_HEIGHT_RULE,WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from PIL import Image

pub=Path(__file__).resolve().parents[1]
ink='142A38';navy='123D52';teal='006960';dim='455F70'
W,H=A4;X=55;CW=W-2*X
def sections(page):
    for block in page.strip().split('\n\n'):
        if not block or block.startswith('[Download the matching atlas]'):continue
        if block.startswith('|'):
            rows=[[x.strip() for x in s.strip('|').split('|')] for i,s in enumerate(block.splitlines()) if i!=1]
            yield 'table',rows
        elif block.startswith('!['):yield 'fig',block.split('](')[1][:-1]
        elif block.startswith('#'):yield 'h'+str(block.index(' ')),block.split(' ',1)[1]
        elif block.startswith(('**Fig.','**Table ')):yield 'cap',block
        elif block.startswith(('Department of','Correspondence to','Fei Xia ·')):yield 'aff',block
        else:yield 'txt',block
def widths(a):
    if a[0]=='Design' and a[1]=='Product bp':return [1.25,1,.93,1,1,1,1.32]
    if 'Sequence (5′–3′)' in a:
        return [1.5,.8,3.5,.6,1] if len(a)==5 else [1.25,3.5,1.25]
    return [1.52]+[1]*(len(a)-1)
def desc(kind,fs):
    return dict(h1=('Helvetica-Bold',21.3,25,navy,13),h2=('Helvetica-Bold',15.2,18,teal,8),h3=('Helvetica-Bold',12.1,15,navy,6),aff=('Helvetica',9.7,12.5,dim,6),cap=('Helvetica',9.6,12.4,dim,10),txt=('Times-Roman',fs,fs*1.275,ink,9))[kind]
def runs(s):
    for bit in re.split(r'(\*\*.*?\*\*|\*[^*]+\*|https?://[^\s]+)',s):
        if not bit:continue
        if bit.startswith('**'):yield 'b',bit[2:-2]
        elif bit.startswith('*'):yield 'i',bit[1:-1]
        elif bit.startswith('http'):yield 'url',bit
        else:yield '',bit
def rich(s):
    result=''
    for style,t in runs(s):
        t=escape(t)
        if style=='url':result+=f'<link href="{t}" color="#006960">{t}</link>'
        elif style:result+=f'<{style}>{t}</{style}>'
        else:result+=t
    return result

def layout(blocks,n,fs,c=None):
    y=H-57;figs=[]
    for j,(kind,v) in enumerate(blocks):
        if kind=='fig':
            idx=PdfReader(pub/v.replace('.png','.pdf')).pages[0]
            fw=float(idx.mediabox.width);fh=float(idx.mediabox.height)
            w=(CW*.93 if 'Fig2' in v else CW);h=w*fh/fw
            y-=h
            figs.append((idx,w/fw,X+(CW-w)/2,y));y-=8
        elif kind=='table':
            weights=widths(v[0]);ww=[CW*x/sum(weights) for x in weights]
            height=17 if len(v)>15 else (15.3 if not is_sup else 18)
            if c:
                for a,row in enumerate(v):
                    col='FFFFFF' if a==0 else ink
                    c.setFillColor(HexColor('#'+(navy if a==0 else ('EBF3F5' if a%2 else 'F7FAFB'))))
                    c.rect(X,y-(a+1)*height,CW,height,fill=1,stroke=0)
                    x=X
                    for b,(z,w) in enumerate(zip(row,ww)):
                        mono=bool(a and v[0][b].startswith('Sequence'))
                        face='Courier-Bold' if mono else 'Helvetica-Bold' if not a or not b else 'Helvetica'
                        size=min(9.6 if a else 8.9,(w-7)/stringWidth(z,face,1))
                        assert size>=7.1,(size,n,z)
                        c.setFont(face,size);c.setFillColor(HexColor('#'+col))
                        h=y-(a+.5)*height-size*.34
                        if b==0 or mono:c.drawString(x+5,h,z)
                        else:c.drawCentredString(x+w*.5,h,z)
                        x+=w
            y-=height*len(v)+11
        else:
            face,sz,leading,col,after=desc(kind,fs)
            if kind in ['h2','h3'] and j:y-=5
            style=ParagraphStyle('P',fontName=face,fontSize=sz,leading=leading,textColor=HexColor('#'+col),splitLongWords=False)
            p=Paragraph(rich(v),style);h=p.wrap(CW,800)[1]
            y-=h
            if c:p.drawOn(c,X,y)
            y-=after
    return y,figs
def pdf(name,pages):
    out=PdfWriter()
    for n,blocks in enumerate(pages,1):
        fs=11.65 if not is_sup else 11.25
        if blocks[0][1]=='References':fs=10.45
        while layout(blocks,n,fs)[0]<46 and fs>9.51:fs-=.1
        doc=BytesIO()
        c=canvas.Canvas(doc,pagesize=A4,invariant=1)
        c.setFillColor(HexColor('#'+teal));c.setFont('Helvetica-Bold',9)
        c.drawString(X,H-31,'MiOyster    /    '+('SUPPLEMENTARY INFORMATION' if is_sup else 'RESEARCH PREPRINT'))
        c.setFillColor(HexColor('#'+dim));c.setFont('Helvetica',9)
        c.drawRightString(W-X,H-31,'Mitochondrial eDNA    ·    19 December 2026')
        for y in [H-40,40]:
            c.setStrokeColor(HexColor('#B6CDD0'));c.setLineWidth(.55);c.line(X,y,W-X,y)
        c.drawString(X,25,'Fei Xia    ·    Computational study    ·    Not peer reviewed')
        c.drawRightString(W-X,25,f'{n:02d}    /    {len(pages):02d}')
        y,figs=layout(blocks,n,fs,c)
        print(name,n,'end',round(y),'font',round(fs,1))
        assert y>37,(n,y)
        c.showPage();c.save();one=PdfReader(doc).pages[0]
        for pg,scale,x,y in figs:one.merge_transformed_page(pg,Transformation().scale(scale).translate(x,y))
        out.add_page(one)
        if blocks[0][0].startswith('h'):out.add_outline_item(blocks[0][1],n-1)
    if is_sup:
        for p in sorted((pub/'matching').glob('*.pdf')):out.append(str(p),outline_item=p.stem)
    out.add_metadata({'/Title':pages[0][0][1],'/Author':'Fei Xia','/Subject':'In silico assessment of oyster primers'})
    out.write(pub/(name+'.pdf'))
def font(run,n,size,c=ink,b=False,i=False):
    run.font.name=n;run.font.size=Pt(size);run.font.bold=b;run.font.italic=i;run.font.color.rgb=RGBColor.from_string(c)
def formatp(p,after=0,leading=12):
    f=p.paragraph_format;f.space_before=Pt(0);f.space_after=Pt(after);f.line_spacing=Pt(leading);f.widow_control=False
def addtext(p,content,face,sz,col,head):
    for sty,s in runs(content):
        r=p.add_run(s);font(r,face,sz,teal if sty=='url' else col,head or sty=='b',sty=='i')
        if sty=='url':
            item=OxmlElement('w:hyperlink');item.set(qn('r:id'),p.part.relate_to(s,RT.HYPERLINK,is_external=True));item.append(r._r);p._p.append(item)
def word(name,pages):
    d=Document();d.core_properties.author='Fei Xia';d.core_properties.title=pages[0][0][1]
    sec=d.sections[0];sec.page_height=Pt(H);sec.page_width=Pt(W)
    sec.left_margin=sec.right_margin=Pt(X);sec.top_margin=sec.bottom_margin=Pt(50)
    sec.header_distance=sec.footer_distance=Pt(24)
    head=sec.header.paragraphs[0]
    font(head.add_run('MiOyster    /    '+('SUPPLEMENTARY INFORMATION' if is_sup else 'RESEARCH PREPRINT')+'     ·     19 DECEMBER 2026'),'Arial',9,teal,True)
    ft=sec.footer.paragraphs[0]
    font(ft.add_run('Fei Xia     /     Computational study     ·     Not peer reviewed                         '),'Arial',9,dim)
    field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');ft._p.append(field)
    for num,blocks in enumerate(pages):
        fs=11.25 if not is_sup else 11
        if blocks[0][1]=='References':fs=10
        while layout(blocks,num,fs)[0]<60 and fs>9.6:fs-=.1
        for j,(kind,v) in enumerate(blocks):
            if kind=='table':
                weights=widths(v[0]);ww=[(CW-1)*x/sum(weights) for x in weights]
                t=d.add_table(rows=0,cols=len(ww));t.autofit=False
                for col,w in zip(t.columns,ww):col.width=Pt(w)
                for a,row in enumerate(v):
                    tr=t.add_row();tr.height=Pt(16 if len(v)>12 else 15);tr.height_rule=WD_ROW_HEIGHT_RULE.EXACTLY
                    for b,(cell,val,w) in enumerate(zip(tr.cells,row,ww)):
                        cell.width=Pt(w);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
                        pp=cell.paragraphs[0];formatp(pp,0,11)
                        if b:pp.alignment=WD_ALIGN_PARAGRAPH.CENTER
                        shade=OxmlElement('w:shd');shade.set(qn('w:fill'),navy if a==0 else ('ECF4F6' if a%2 else 'F8FBFC'));cell._tc.get_or_add_tcPr().append(shade)
                        mono=a and v[0][b].startswith('Sequence')
                        sz=min(9 if a else 8,(w-13)/stringWidth(val,'Courier-Bold' if mono else 'Helvetica-Bold',1))
                        font(pp.add_run(val),'Courier New' if mono else 'Arial',sz,'FFFFFF' if a==0 else ink,not a or not b or bool(mono))
                formatp(d.add_paragraph(),0,6)
                continue
            pp=d.add_paragraph()
            if kind=='fig':
                pp.alignment=WD_ALIGN_PARAGRAPH.CENTER
                pp.paragraph_format.space_before=Pt(0);pp.paragraph_format.space_after=Pt(5)
                pp.add_run().add_picture(str(pub/v),width=Pt(CW*(.89 if 'Fig2' in v else .97)))
            else:
                face,sz,lh,col,after=desc(kind,fs);ishead=kind.startswith('h')
                if ishead:pp.style={'h1':'Title','h2':'Heading 1','h3':'Heading 2'}[kind]
                formatp(pp,after*.8,lh*.98)
                if ishead and j:pp.paragraph_format.space_before=Pt(4)
                addtext(pp,v,'Times New Roman' if face=='Times-Roman' else 'Arial',sz,col,ishead)
            if num and not j:pp.paragraph_format.page_break_before=True
    if is_sup:
        s=d.add_section(WD_SECTION.NEW_PAGE)
        s.orientation=WD_ORIENT.LANDSCAPE;s.page_width=Pt(H);s.page_height=Pt(W)
        s.left_margin=s.right_margin=Pt(13);s.top_margin=s.bottom_margin=Pt(20)
        s.header_distance=s.footer_distance=Pt(0)
        s.header.is_linked_to_previous=False;s.footer.is_linked_to_previous=False
        for j,f in enumerate(sorted((pub/'matching').glob('*.png'))):
            p=d.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_after=Pt(0);p.paragraph_format.space_before=Pt(0)
            p.paragraph_format.line_spacing=1.0
            if j:p.paragraph_format.page_break_before=True
            p.add_run().add_picture(str(f),width=Pt(760))
    d.save(pub/(name+'.docx'))
for name in ['MiOyster_preprint','Supplementary']:
    is_sup=name=='Supplementary'
    pages=[list(sections(v)) for v in (pub/(name+'.md')).read_text().split('<!-- page -->')]
    pdf(name,pages);word(name,pages)
