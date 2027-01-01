from pathlib import Path
import subprocess, re, sys
from docx import Document
from docx.shared import Pt, Mm, RGBColor
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH as A
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.text.run import Run
from PIL import Image

def elem(parent,key,**attrs):
    x=OxmlElement('w:'+key)
    for k,v in attrs.items(): x.set(qn('w:'+k),str(v))
    parent.append(x)
    return x
def typ(p,size,sp=1.0,bef=0,aft=4,bold=None,ital=None):
    pf=p.paragraph_format
    pf.line_spacing=sp
    pf.space_before=Pt(bef)
    pf.space_after=Pt(aft)
    pf.widow_control=True
    pf.first_line_indent=Mm(0)
    for rr in p._p.xpath('.//w:r'):
        r=Run(rr,p)
        r.font.name="Times New Roman"
        r.font.size=Pt(size)
        r.font.color.rgb=RGBColor(0,0,0)
        if bold!=None:r.bold=bold
        if ital!=None:r.italic=ital
        if rr.xpath('ancestor::w:hyperlink'):r.underline=False

def build(stem,supp):
    Path('docs').mkdir(exist_ok=True)
    Path('render').mkdir(exist_ok=True)
    raw=Path('render')/(stem+'-raw.docx')
    md=Path(stem+'.md').read_text()
    imgs=re.findall(r'!\[.*?\]\((figures/.*?)\)',md)
    subprocess.run(['pandoc','-f','markdown-implicit_figures','-t','docx','--resource-path=.',stem+'.md','-o',str(raw)],check=True)
    d=Document(raw)
    d.core_properties.author='Fei Xia'
    d.core_properties.title=d.paragraphs[0].text
    d.core_properties.subject="MiOyster, cupped oyster metabarcoding"
    if supp:
        d.core_properties.title='Supporting Information S1 — '+d.paragraphs[1].text
    sec=d.sections[0]
    sec.page_width=Mm(210)
    sec.page_height=Mm(297)
    sec.left_margin=sec.right_margin=Mm(18)
    sec.top_margin=sec.bottom_margin=Mm(18.5)
    sec.header_distance=sec.footer_distance=Mm(9)
    for s in d.styles:
        if s.type not in (WD_STYLE_TYPE.PARAGRAPH,WD_STYLE_TYPE.CHARACTER):continue
        s.font.name='Times New Roman'
        s.font.size=Pt(10.5)
        s.font.color.rgb=RGBColor(0,0,0)
        fp=s.element.get_or_add_rPr().find(qn('w:rFonts'))
        if fp is not None:
            for k in list(fp.attrib):
                if 'theme' in k.lower(): del fp.attrib[k]
    ft=sec.footer.paragraphs[0]
    ft.alignment=A.RIGHT
    if supp:ft.add_run('S')
    elem(ft.add_run()._r,'fldChar',fldCharType='begin')
    elem(ft.add_run()._r,'instrText').text=' PAGE '
    elem(ft.add_run()._r,'fldChar',fldCharType='separate')
    ft.add_run('1')
    elem(ft.add_run()._r,'fldChar',fldCharType='end')
    assert len(imgs)==len(d.inline_shapes)
    for i,sh in enumerate(d.inline_shapes):
        w,h=Image.open(imgs[i]).size
        wd=([269,174] if supp else [259,259,174,269,174])[i]
        sh.height=Mm(wd*h/w)
        sh.width=Mm(wd)
    refs=False
    discussion=False
    for i,p in enumerate(d.paragraphs):
        f=p.paragraph_format
        t=p.text
        sty=p.style.name
        p.alignment=A.LEFT
        if p._p.xpath('.//w:drawing'):
            p.alignment=A.CENTER
            f.first_line_indent=Mm(0)
            f.left_indent=f.right_indent=Mm(0)
            f.line_spacing=1.
            f.space_before=Pt(0)
            f.space_after=Pt(1)
            f.keep_with_next=True
            f.keep_together=True
        elif sty.startswith('Heading'):
            lv=int(sty[-1])
            if lv==1 and not supp:
                p.text=t
            typ(p,[0,16,13,11.5][lv],1.06,0 if lv==1 else 7,7 if lv==1 else 4,True,False)
            f.keep_together=f.keep_with_next=True
            if supp and lv==2 and not t.startswith(('S1 ','S5 ','S6 ')): f.page_break_before=True
            if t=='References':refs=True
            if t=='4 Discussion':discussion=True
            if t=='Data availability':discussion=False
        elif t.startswith(('Fig. ','Table ')):
            typ(p,9.5,1.04,2,5)
            f.keep_together=True
            f.keep_with_next=t.startswith('Table ')
        elif refs:
            typ(p,10.0,1.07,0,4)
            f.keep_together=True
            f.left_indent=Mm(4);f.first_line_indent=Mm(-4)
        elif (supp and i<3) or (not supp and i<4):
            if supp and i==1:f.right_indent=Mm(15)
            typ(p,11.5 if i==1 else 10,1.,0,4)
            f.keep_together=True
        elif t.startswith('Keywords'):
            typ(p,9.5,1.05,1,6)
        elif t.startswith(('S and L indicate','F and R are')):
            typ(p,9.5,1.04,4,7)
            f.keep_together=True
        elif supp:
            typ(p,10.55,1.145,1,5)
        else:
            if discussion:typ(p,10.95,1.12,0,5)
            else:typ(p,11.15,1.18,0,6)
        if not supp and t.startswith(('Table 1.', '2 Materials and methods','3.2 Non-target','Data availability')):f.page_break_before=True
        if t.startswith(('Fig. 1.', 'Fig. 2.', 'Fig. 4.', 'Fig. S1.')):typ(p,12.25,1.075,3,0)
    widths=[[22,52,28,22,26,24],[36,30,34,34,40],[31,21,23,33,35,31]] if not supp else [[24,15,60,19,32,24],[24,28,31,29,34,28],[44,24,19,23,40,24],[29,31,37,35,42],[45,32,42,55],[30,24,28,29,29,34],[33,13,21,21,21,20,21,24],[33,24,25,25,20,24,23],[34,14,21,21,21,21,21,21]]
    assert len(d.tables)==len(widths)
    for k,tbl in enumerate(d.tables):
        tbl.autofit=False
        tbl.alignment=WD_TABLE_ALIGNMENT.CENTER
        tbl.style=None
        pr=tbl._tbl.tblPr
        bord=elem(pr,'tblBorders')
        for pos in ['top','bottom','left','right','insideH','insideV']:
            elem(bord,pos,val='single' if pos in ('top','bottom') else 'nil',sz=7,color='202020')
        mar=elem(pr,'tblCellMar')
        for side in ['top','left','bottom','right']:
            elem(mar,side,w=('52' if not supp and k==0 else '60') if side in ['top','bottom'] else '45',type='dxa')
        for j,col in enumerate(tbl.columns):col.width=Mm(widths[k][j])
        for ii,row in enumerate(tbl.rows):
            rp=row._tr.get_or_add_trPr()
            elem(rp,'cantSplit')
            if ii==0:elem(rp,'tblHeader')
            for j,c in enumerate(row.cells):
                c.width=Mm(widths[k][j])
                c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
                if (supp and k in (6,7) and ii==6) or not supp and ((k==0 and ii in (3,5,7)) or (k in (1,2) and ii==5)):
                    elem(elem(c._tc.get_or_add_tcPr(),'tcBorders'),'top',val='single',sz=4,color='999999')
                if ii==0:
                    elem(elem(c._tc.get_or_add_tcPr(),'tcBorders'),'bottom',val='single',sz=4,color='444444')
                for p in c.paragraphs:
                    typ(p,(9.0 if supp and k>=6 else 9.25 if k==0 and supp else (10 if not supp and k==0 else 9.55)),1.,0,0,ii==0)
                    p.alignment=A.LEFT if j==0 or (supp and (k,j) in [(0,2)]) or (not supp and (k,j)==(0,1)) else A.CENTER
                    if ii and ((not supp and (k,j)==(0,1)) or (supp and (k,j)==(0,2))):
                        for run in p.runs:
                            run.font.name='Courier New'
                            run.font.size=Pt(9.25 if supp else 9.65)
                            elem(run._r.get_or_add_rPr(),'noProof')
                    if not supp and k==0 and j==0:
                        for run in p.runs:run.bold=True
                    p.paragraph_format.keep_with_next=ii==0
                    p.paragraph_format.widow_control=False
        if not supp and k==0:
            for i in range(1,9,2):
                for j in (4,5):
                    tbl.cell(i+1,j).text=''
                    cell=tbl.cell(i,j).merge(tbl.cell(i+1,j))
                    for para in cell.paragraphs[1:]:
                        cell._tc.remove(para._p)
                    cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
    # The cover and wide tables span the text block. Separate Word sections
    # keep both columns editable and retain the large figure pages.
    from copy import deepcopy
    from docx.section import Section
    from docx.enum.section import WD_SECTION_START as Start
    def rule(p,side='bottom',size='7'):
        bd=elem(p._p.get_or_add_pPr(),'pBdr')
        elem(bd,side,val='single',sz=size,space='5',color='394B54')
    typ(ft,9.0)
    rule(ft,'top','5')
    ps=d.paragraphs
    tags={p.text:p for p in ps}
    for i,p in enumerate(ps):
        st=p.style.name
        t=p.text
        pf=p.paragraph_format
        if st.startswith('Heading'):
            if t=='Abstract':
                p.text='ABSTRACT'
                typ(p,11.5,1.0,8,5,True)
                rule(p,'top')
            elif t[0].isdigit() or re.match(r'^S[1-8] ',t):
                a,b=t.split(' ',1)
                p.text=a+'  |  '+b
                if not supp:typ(p,13 if st=='Heading 2' else 11.25,1.02,6,4,True)
            elif i==0 and not supp:
                p.text=t.replace(" environmental DNA", "\nenvironmental DNA").replace(" matches to over", "\nmatches to over")
                elem(p._p.get_or_add_pPr(),'suppressAutoHyphens',val='1')
                typ(p,17,1.0,0,6,True)
            continue
        if p._p.xpath('.//w:drawing'):continue
        if not supp and i in (1,2,3):
            typ(p,12 if i==1 else 9.5,1.0,0,3)
            continue
        if not supp and t.startswith('Keywords'):
            p._p.getparent().remove(p._p)
            tags["Abstract"]._p.addprevious(p._p)
            for run in p.runs:run.text=run.text.replace(' · ',' | ')
            typ(p,9.2,1.0,1,5)
            continue
        if not supp and i==5:
            typ(p,10.45,1.055,0,7)
            rule(p)
        if supp and i==1:
            elem(p._p.get_or_add_pPr(),'suppressAutoHyphens',val='1')
            pf.right_indent=Mm(0)
        if (supp and i<3) or not t.strip():continue
        if not supp and i>next(j for j,q in enumerate(ps) if q.text=='References'):
            typ(p,9.35,1.045,0,4)
            pf.left_indent=Mm(3)
            pf.first_line_indent=Mm(-3)
            continue
        p.alignment=A.JUSTIFY
        if t.startswith(('Fig. ','Table ')):
            label=p.runs[0]
            if label.text.endswith('.'):
                label.text=label.text[:-1].replace('Fig.','FIGURE').replace('Table','TABLE')+'  | '
            continue
        if not supp and i>5:
            if i<13:typ(p,10.25,1.045,0,4)
            elif i<=14:typ(p,9.6,1.04,4,6)
            elif i<27:typ(p,11.25,1.2,0,8)
            elif i<49:typ(p,11.05,1.17,0,7)
            else:typ(p,10.9,1.13,0,6)
    elem(d.settings.element,'autoHyphenation',val='true')
    elem(d.settings.element,'consecutiveHyphenLimit',val='2')
    def section_end(p,columns=1,continuous=False,large=False,first=False):
        if p is None:block=sec._sectPr
        else:
            block=deepcopy(sec._sectPr)
            p._p.get_or_add_pPr().append(block)
        obj=Section(block,d.part)
        obj.start_type=Start.CONTINUOUS if continuous else Start.NEW_PAGE
        if not first:
            for tag in ('footerReference','headerReference'):
                for node in block.findall(qn('w:'+tag)):block.remove(node)
        if large:
            obj.page_width=Mm(297)
            obj.page_height=Mm(420)
            obj.left_margin=obj.right_margin=Mm(14)
            obj.top_margin=Mm(14)
            obj.bottom_margin=Mm(16)
        cols=block.find(qn('w:cols'))
        if cols is None:cols=elem(block,'cols')
        cols.set(qn('w:num'),str(columns))
        cols.set(qn('w:space'),'405')
    def at(prefix):
        return next(p for t,p in tags.items() if t.startswith(prefix))
    def before(prefix,back=1):
        return ps[ps.index(at(prefix))-back]
    def end_balance(before_first):
        p=before_first.insert_paragraph_before()
        typ(p,1,1.0,0,0)
        p.paragraph_format.line_spacing=Pt(1)
        section_end(p,1,True)
    if supp:
        section_end(before('S5 Coverage'),first=True)
        section_end(before('S6 Comparison'),large=True)
        section_end(None)
        for prefix in ['S5 Coverage']:typ(at(prefix),16,1.05,2,8,True,False)
    else:
        for p in ps:p.paragraph_format.page_break_before=False
        section_end(before('1 Introduction',2),first=True)
        section_end(before('Table 1.'),2,True)
        end_balance(at('Table 1.'))
        section_end(before('2 Materials and methods'),1,True)
        section_end(before('Fig. 1.',2),2)
        end_balance(before('Fig. 1.'))
        section_end(at('Fig. 1.'),large=True)
        section_end(at('Fig. 2.'),large=True)
        section_end(before('Fig. 3.',2),2)
        section_end(at('Fig. 3.'),1,True)
        def below(tbl):
            p=tbl._tbl.getnext()
            from docx.text.paragraph import Paragraph
            blank=Paragraph(p,d).insert_paragraph_before()
            typ(blank,1.0,1.,0,0)
            blank.paragraph_format.line_spacing=Pt(1)
            return blank
        section_end(below(d.tables[1]))
        section_end(before('Table 3.'),2,True)
        section_end(below(d.tables[2]),1,True)
        section_end(at('Fig. 4.'),large=True)
        section_end(before('Fig. 5.',2),2)
        section_end(at('Fig. 5.'),1,True)
        section_end(before('Data availability'),2)
        end_balance(at('Data availability'))
        section_end(at('References'))
        section_end(ps[-1],2,True)
        last=d.add_paragraph()
        last.paragraph_format.line_spacing=Pt(1)
        last.paragraph_format.space_after=Pt(0)
        section_end(None,1,True)
    elem(d.settings.element,'doNotAutoCompressPictures')
    d.save('docs/'+stem+'.docx')
for name in ['MiOyster_v2','Supplementary']:build(name,name.startswith('Sup'))
