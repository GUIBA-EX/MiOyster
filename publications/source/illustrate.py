"""Vector figures and an A4 primer compatibility atlas. Run evidence.py before this file."""
from evidence import *
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.lib.pagesizes import landscape,A4
from pypdf import PdfReader,PdfWriter
from math import ceil
import os
navy='#153549';teal='#006E67';blue='#315D9A';rust='#AE4425';mut='#496275';line='#D5E1E5';pale='#F1F6F7';gold='#ECA13E'
R='Helvetica';B='Helvetica-Bold';I='Helvetica-Oblique';M='Courier-Bold'
def begin(path,w,h):
    global c,W,H
    W=w;H=h
    c=canvas.Canvas(str(path),pagesize=(w,h),invariant=1)
    c.setAuthor('Fei Xia');c.setTitle(path.stem.replace('_',' '))
def text(x,y,s,size=10,font=R,color=navy,align='left',limit=None):
    s=str(s)
    if limit:size=min(size,limit*size/max(0.01,stringWidth(s,font,size)))
    width=stringWidth(s,font,size)
    x=x-(0 if align=='left' else width if align=='right' else width/2)
    assert x>=-1 and x+width<=W+1 and y<=H,(s,x,y,width)
    c.setFillColor(HexColor(color));c.setFont(font,size);c.drawString(x,H-y,s)
def rect(x,y,w,h,fill,stroke=None):
    if fill:c.setFillColor(HexColor(fill))
    if stroke:c.setLineWidth(.85);c.setStrokeColor(HexColor(stroke))
    c.rect(x,H-y-h,w,h,fill=int(bool(fill)),stroke=int(bool(stroke)))
def rule(y,l=24,r=None):rect(l,y,(r or W-24)-l,.6,line)
def center(x,y,s,size=10,font=R,col=navy,limit=None):text(x,y,s,size,font,col,'center',limit)
def end():c.showPage();c.save()
def heat(p,lo='eaf3f4',hi='00665e'):
    return '#'+''.join('%02x'%round(int(lo[i:i+2],16)*(1-p)+int(hi[i:i+2],16)*p) for i in [0,2,4])
def block(x,y,w,h,num,den):
    frac=num/den if den else 0
    rect(x,y,w-1.5,h-1.5,heat(frac) if den else '#E4E6E7')
    center(x+w/2,y+h*.65,f'{num}/{den}' if den else 'NA',10.7,B,'#FFFFFF' if frac>=.62 else navy,w-6)
def finish_tag(n,txt):
    text(25,30,txt,15,B)
    text(W-25,30,'MiOyster    /    '+n,10,B,mut,'right');rule(42)
def arrow(x1,x2,y,col):
    s=1 if x2>x1 else -1
    p=c.beginPath();p.moveTo(x1,H-y+7);p.lineTo(x2-7*s,H-y+7);p.lineTo(x2,H-y);p.lineTo(x2-7*s,H-y-7);p.lineTo(x1,H-y-7);p.close()
    c.setFillColor(HexColor(col));c.drawPath(p,fill=1,stroke=0)
def fig1():
    begin(pub/'figures/Fig1_windows.pdf',660,328)
    finish_tag('FIG. 1','Reference windows and retained inserts')
    for i,(title,start,stop,ticks,tracks) in enumerate([
        ('16S   /   NC_001276.1',17535,17715,[17550,17600,17650,17700],[('XS / XSD',17549,17566,17687,17662),('S / SD',17546,17566,17707,17689)]),
        ('COI   /   KJ855241.1',145,520,[150,250,350,450,500],[('SD',334,355,496,475),('SD-Mix',331,355,499,475),('LD',176,197,470,451)])]):
        y=[63,174][i];text(25,y,'AB'[i]+'   '+title,12,B);text(635,y,'Product / insert (bp)',10,B,mut,'right')
        X=lambda v:124+380*(v-start)/(stop-start)
        for t in ticks:
            center(X(t),y+17,f'{t:,}',9,R,mut);rect(X(t),y+22,.5,29*len(tracks),line)
        for j,(name,a,b,d,e) in enumerate(tracks):
            yy=y+37+j*29
            text(25,yy+4,name,11,B)
            rect(X(a),yy-5,X(d+1)-X(a),10,'#BFD4DB')
            arrow(X(a),X(b+1),yy,teal);arrow(X(d+1),X(e),yy,blue)
            if name=='SD-Mix':
                for u in (332,334,336,496,497):
                    rect(X(u),yy-8,.65,16,'#FFFFFF')
            text(635,yy+4,('160–169' if name=='SD-Mix' else str(d-a+1))+' / '+str(e-b-1),11,B,navy,'right')
    for x,l,col in [(25,'Forward',teal),(110,'Insert','#BFD4DB'),(178,'Reverse',blue)]:
        rect(x,303,10,9,col);text(x+15,311,l,10,R)
    text(634,311,'White ticks show alternative Mix boundaries.',9.5,R,mut,'right')
    end()
def fig2(metric,filename,n):
    begin(pub/filename,680,525)
    finish_tag(n,('Exact matches' if metric==0 else 'WC2 matches')+' by reference label')
    text(25,85,'Analysis label',10.5,B)
    for start,num,lab,col in [(167,4,'16S',teal),(447,3,'COI',blue)]:
        rect(start,51,70*num-2,18,col);center(start+35*num,64,lab,11,B,'#FFFFFF')
    for j,k in enumerate(order):center(201+j*70,85,alias(k).split()[1],11,B)
    for i,l in enumerate(labels):
        y=94+23*i+(5 if i>=10 else 0)+(5 if i>=12 else 0)
        text(25,y+15,short(l),11,I)
        for j,k in enumerate(order):
            z=species[k,l];block(167+j*70,y,70,23,z[metric],z[3])
    rule(494)
    text(25,513,'Matched / evaluable records',10,B)
    for i in range(60):rect(205+i*2,504,2.1,9,heat(i/59))
    text(181,513,'0%',9.5);text(332,513,'100%',9.5)
    text(655,513,'NA   No evaluable record',10,R,mut,'right')
    end()
def fig3():
    begin(pub/'figures/Fig3_tradeoffs.pdf',668,362)
    finish_tag('FIG. 3','Reference weighting and model sensitivity')
    text(24,65,'A   Indo-Pacific targets',12,B);text(362,65,'B   Other oysters',12,B)
    text(24,82,'Exact matches across evaluable records (%)',10,R,mut);text(362,82,'Products on 45 complete references',10,R,mut)
    for i,t in enumerate([0,25,50,75,100]):
        x=120+1.99*t;rect(x,110,.5,191,line);center(x,104,t,9)
    for j,l in enumerate(['Exact','WC1','WC2','GT2','Free']):center(389+56*j,104,l,10,B)
    for i,k in enumerate(order):
        yy=123+i*27
        text(24,yy+4,alias(k),10.5,B)
        a,_,_,d,_,u=wp[k];pos=[120+199*x for x in [a/d,u]]
        rect(min(pos),yy-1,abs(pos[1]-pos[0]),2,'#A8BDC9')
        for j,x in enumerate(pos):
            c.setFillColor(HexColor([teal,rust][j]));c.circle(x,H-yy+(3 if j==0 else -3),3.2,stroke=0,fill=1)
        row=stat(k,'complete','other_oysters')
        for j,m in enumerate(['exact','wc1','wc2','gt2','wc2_free']):
            v=int(row[m]);rect(362+j*56,yy-11,54,23,heat(v/45,'f7f0e6','9c371b'))
            center(389+j*56,yy+4,v,11,B,navy if v<25 else '#FFFFFF')
    rule(312)
    for x,l,col in [(25,'Record-weighted',teal),(166,'Mean of ten labels',rust)]:
        c.setFillColor(HexColor(col));c.circle(x+4, H-333,3.4,stroke=0,fill=1);text(x+14,337,l,10,B,col)
    text(363,337,'Free removes the terminal rule from WC2.',10,R,mut)
    end()
def fig4():
    begin(pub/'figures/Fig4_identity.pdf',675,350)
    finish_tag('FIG. 4','Insert divergence and shared reference labels')
    text(25,65,'A   Complete mitogenomes',12,B);text(445,65,'B   Expanded libraries',12,B)
    text(25,84,'Number of cross-label comparisons at each distance',10,R,mut)
    text(445,84,'Distinct WC2 inserts',10,R,mut)
    for j in range(10):center(138+j*29,110,j,10,B)
    for x,s in [(466,'All'),(536,'Shared'),(616,'G + A')]:center(x,110,s,10,B)
    for i,k in enumerate(order):
        y=119+i*25;text(25,y+15,alias(k),10.2,B)
        for j in range(10):
            a=dist[k].get(j,0);rect(124+j*29,y,27,23,heat(a/40,'edf3f6','214e7c'))
            if a:center(138+j*29,y+15,a,10.5,B,navy if a<20 else '#FFFFFF')
        for x,v in zip([466,536,616],shared[k]):center(x,y+15,v,11,B,rust if x==616 and v else navy)
    rule(301)
    text(25,318,'Distance in nucleotides between M. gigas and M. angulata. Blank cells represent zero comparisons.',10,R,mut)
    text(25,334,'Shared includes all multi-label inserts. G + A counts those labelled with both M. gigas and M. angulata.',10,R,mut)
    end()
def head(n,title,subtitle):
    text(26,29,'MiOyster     /     SUPPLEMENTARY ATLAS',9,B,teal);text(W-26,29,f'PLATE  {n:02d}    /    32',9,B,mut,'right')
    text(26,58,title,19,B);text(26,77,subtitle,10,R,mut)
    rule(89)
def foot(n):
    rule(550)
    text(26,567,'Fei Xia   /   MiOyster    ·    Reference compatibility only',9,B,mut)
    text(W-26,567,f'Fig. S{n+1}    /    github.com/GUIBA-EX/MiOyster',9,R,mut,'right')
def plot(k,n):
    pp=pairs[k];rr=panels[k];F=pp['F_5to3'];Rr=pp['R_5to3']
    co=k.startswith('mix')
    label='MiOyster-COI-SD-Mix    /    F'+k[-2]+'  ×  R'+k[-1] if co else k
    begin(pub/f'matching/{n:02d}_{k}.pdf',*landscape(A4))
    head(n,label,'Reference product   '+str(pp['bp'])+' bp     /     Insert   '+str(int(pp['bp'])-len(F)-len(Rr))+' bp     /     Both binding sites are oriented 5\u2032 to 3\u2032 as synthesized.')
    for x,t,col in [(27,'Compatible','#CAE3E5'),(137,'Mismatch','#F6C278'),(230,'Terminal mismatch','#CD553A'),(372,'Final three bases',None)]:
        rect(x,99,10,9,col,navy if not col else None);text(x+15,107,t,9)
    text(815,107,'F / R    substitutions per primer',9,B,mut,'right')
    step=min(11.8,510/(len(F)+len(Rr)))
    left=228;right=left+step*len(F)+15
    for x,t,col in [(left,'Forward',teal),(right,'Reverse',blue)]:text(x,127,t,10,B,col)
    for x,l in [(26,'Label'),(135,'Accession'),(760,'F / R'),(793,'Call')]:text(x,145,l,9,B)
    for i,r in enumerate(rr):
        y=153+i*15.5+(4 if i>=10 else 0)+(4 if i>=12 else 0)+(5 if i>=16 else 0)
        if i%2==0:rect(24,y,793,15.1,pale)
        if i in [10,12,16]:rule(y-2)
        text(26,y+10.7,short(r['label']),9.1,I,navy,'left',105)
        text(135,y+10.7,r['accession'] or '—',8.5,R,mut)
        if 'F' not in r:
            text(left,y+10.7,'No complete site alignment',8.6,I,mut);center(803,y+10.7,'NA',8.4,B,mut);continue
        for x,side in [(left,'F'),(right,'R')]:
            for h,b in enumerate(r[side]):
                err=h+1 in r[side+'_diff'];term=h>=len(r[side])-3
                col=('#CD553A' if term else '#F6C278') if err else ('#D4EAEC' if side=='F' else '#DAE6F3')
                xx=x+h*step;rect(xx,y,step-.5,14.8,col)
                center(xx+step/2,y+10.6,b,9.4,M,'#FFFFFF' if err and term else navy)
        center(770,y+10.6,str(len(r['F_diff']))+' / '+str(len(r['R_diff'])),8.5,B)
        center(803,y+10.6,r['status'],8.4,B,dict(Exact=teal,WC2=blue,Fail=rust)[r['status']])
    for x,primer,col in [(left,F,teal),(right,Rr,blue)]:
        rect(x,132,len(primer)*step,17,col)
        for j,b in enumerate(primer):center(x+(j+.5)*step,144,b,9.6,M,'#FFFFFF' if b in 'ACGT' else '#FFE198')
        rect(x+(len(primer)-3)*step,150,3*step,343,None,navy)
    text(26,514,'Exact = both sites compatible. WC2 = one or two substitutions on at least one side, neither side above two, final three bases compatible.',9.5)
    text(26,532,'One record per label where possible. Groups from top to bottom are Indo-Pacific, Atlantic, extension and comparison records. NA is unresolved.',9.5,R,mut)
    foot(n);end()
def overview():
    begin(pub/'matching/07_MiOyster-COI-SD-Mix.pdf',*landscape(A4))
    head(7,'MiOyster-COI-SD-Mix    /    All 25 pairings','Each column gives a forward and reverse component. The last column reports the best compatible class across the five-by-five matrix.')
    for x,t,col in [(28,'Exact',teal),(118,'WC2 only','#789EC2'),(222,'Fails WC2','#E8EDF0'),(324,'Unavailable','#D7C7B4')]:
        rect(x,100,11,10,col);text(x+16,109,t,9)
    tab=list(r['assay'] for r in combos);rows=panels[tab[0]]
    for k in tab:assert [r['accession'] for r in panels[k]]==[r['accession'] for r in rows],k
    for j in range(5):
        x=225+107*j;rect(x,120,104,15,navy);center(x+52,131,'F'+str(j+1),9,B,'#FFFFFF')
        for i in range(5):center(x+i*21+10,147,'R'+str(i+1),8.5,B)
    text(27,147,'Label',9,B);text(133,147,'Accession',9,B);center(790,147,'Union',9,B)
    for i,r in enumerate(rows):
        y=155+i*16
        text(27,y+11,short(r['label']),9.2,I,navy,'left',103);text(133,y+11,r['accession'] or '—',8.8)
        statuses=[]
        for j,k in enumerate(tab):
            status=panels[k][i].get('status','NA');statuses.append(status)
            rect(225+j//5*107+j%5*21,y,20,15,dict(Exact=teal,WC2='#789EC2',Fail='#E8EDF0',NA='#D7C7B4')[status])
        center(790,y+11,next(x for x in ['Exact','WC2','Fail','NA'] if x in statuses),9,B)
    text(27,516,'Each label uses the same accession in every column. A pooled hit is counted once even if more than one component pair is compatible.',9.5)
    text(27,533,'Individual component pairs are shown on plates 08–32. The short COI insert spans bases 356–474 on KJ855241.1.',9.5,R,mut)
    foot(7);end()
if __name__=='__main__':
    fig1();fig2(0,'figures/Fig2_exact.pdf','FIG. 2');fig3();fig4()
    fig2(2,'figures/FigS1_WC2.pdf','FIG. S1')
    for i,k in enumerate(order[:-1],1):plot(k,i)
    overview()
    for i,r in enumerate(combos,8):plot(r['assay'],i)
    output=PdfWriter()
    for f in sorted((pub/'matching').glob('*.pdf')):
        output.append(str(f),outline_item=f.stem.replace('_','   '))
    assert len(output.pages)==32
    output.write(pub/'Matching_atlas.pdf')
