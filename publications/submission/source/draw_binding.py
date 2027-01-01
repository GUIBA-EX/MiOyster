from mioyster_data import *
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
import subprocess
for k,f in [('reg','Arial'),('b','Arial Bold'),('it','Arial Italic'),('m','Courier New Bold')]:
 pm.registerFont(TTFont(k,'/System/Library/Fonts/Supplemental/'+f+'.ttf'))
dark='#152F42';mid='#456073';light='#DDE7E9';sea='#006F71';blue='#35619E';ochre='#A35119';white='#FFFFFF';pale='#F2F6F6'
W=540
def start(n,h):
 global c,H,path
 path=str(base/'figures'/n);H=h;c=Canvas(path+'.pdf',pagesize=(W,H));c.setTitle('MiOyster   '+n)
def end():
 c.save();subprocess.run(['pdftoppm','-png','-singlefile','-r','300',path+'.pdf',path],check=True)
def box(x,y,w,h,col):
 c.setFillColor(HexColor(col));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def writeat(x,y,t,z=10,font='reg',col=dark,mode='l'):
 t=str(t);c.setFont(font,z);c.setFillColor(HexColor(col));w=pm.stringWidth(t,font,z)
 if mode=='r':x-=w
 if mode=='c':x-=w/2
 assert x>=-1 and x+w<=541,(x,t,w)
 c.drawString(x,H-y,t)
def rule(y):box(0,y,W,.6,light)
def title(y,t):writeat(2,y,t,13,'b')
def short(s):
 g,e=s.split(' ',1);return g[0]+'. '+e
pairs=list(csv.DictReader(open(seq/'primer_pairs.csv')))
P=[p['assay'] for p in pairs];labs=P
code=dict(A='A',C='C',G='G',T='T',R='AG',Y='CT',W='AT',K='GT',B='CGT')
for j,p in enumerate(pairs):
 rows=[r for r in read(out/'S13_binding_sites.tsv') if r['assay']==P[j]]
 start(P[j],110+len(rows)*17)
 def bases(y,r=None):
  for d,x in [('F',155),('R',348)]:
   step=8.25 if len(p[d+'_5to3'])>21 else 9
   q=p[d+'_5to3'];s=r[d+'_template'] if r else q
   for i,(b,t) in enumerate(zip(q,s)):
    mismatch=r is not None and t not in code[b]
    if r:box(x+step*i-step/2+.1,y-10,step-.2,14,'#F9DBB9' if mismatch else '#D1E8E6' if i>=len(q)-3 else pale)
    writeat(x+step*i,y,t if mismatch or not r else '·',10,'m',ochre if mismatch else dark,'c')
 writeat(2,15,labs[j]+'   /   Binding sites',13,'b')
 writeat(151,37,P[j]+'_F   5′ to 3′',10,'b',sea);writeat(344,37,P[j]+'_R   5′ to 3′',10,'b',sea)
 writeat(2,55,'Primer',10,'b');bases(55);rule(63)
 offset=0
 for i,r in enumerate(rows):
  y=78+17*i
  if r['group']=='background' and offset==0:
   rule(y-9);writeat(2,y+6,'Non-target records',10,'b',ochre);offset=24
  y+=offset;writeat(2,y,short(r['label']),10,'it',ochre if offset else dark)
  bases(y,r)
 end()
