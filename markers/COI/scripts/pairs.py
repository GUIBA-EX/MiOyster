from panel import *
from Bio.Seq import reverse_complement as rc
from Bio.Data.IUPACData import ambiguous_dna_values as bases
from types import SimpleNamespace
from functools import lru_cache
from itertools import product
M={r['accession']:r for r in read('data/manifest.tsv')}
t={r['primer']:(float(r['low']),float(r['high'])) for r in read('results/oligo_tm.tsv')}
labels=[r['label'] for r in read('results/consensus.tsv')]
Q=[(r['accession'],r['aligned']) for r in read('data/projected.tsv') if M[r['accession']]['label'] in labels and float(r['identity'])>=.66]
masks=[sum(1<<i for i,(a,s) in enumerate(Q) if M[a]['label']==n) for n in labels]
full=sum(1<<i for i,(a,s) in enumerate(Q) if M[a]['layer']=='complete')
def build(col):
 m=dict.fromkeys('ACGT',0)
 for i,c in enumerate(col):
    if c in m:m[c]|=1<<i
 return {c:sum(m[b] for b in bs) for c,bs in bases.items()}
B=[build(c) for c in zip(*(s for a,s in Q))]
@lru_cache(None)
def avail(x,y):
 z=-1
 for i in range(x,y):z&=B[i]['N']
 return z
def sites(z):
 p=z.primer;x=z.pos;d=z.direction
 a=b=c=-1
 if d=='R':p=str(rc(p))[::-1]
 for j,k in enumerate(p):
    mask=B[x+j if d=='F' else x+len(p)-1-j][k]
    if j>=len(p)-3:a,b,c=a&mask,b&mask,c&mask
    else:a,b,c=a&mask,(b&mask)|a,(c&mask)|b
 return a,b,c
F=[];R=[]
for r in read('results/oligo_screen.tsv'):
 z=SimpleNamespace(**{k:(int(v) if k in ['pos','length','exact','wc1','wc2','deg'] else v) for k,v in r.items()})
 z.lo,z.hi=t[z.primer];z.bg=int(z.bg,16)
 if z.lo<53 or z.hi>68 or z.hi-z.lo>9:continue
 if (z.wc2&1023)!=1023:continue
 z.a,z.b,z.c=sites(z)
 (F if z.direction=='F' else R).append(z)
print('oligos',len(F),len(R),flush=True)
ranked=defaultdict(list)
for f,r in product(F,R):
 x,y=f.pos,r.pos+r.length; length=y-x
 if not 125<=length<=310:continue
 dt=max(f.hi-r.lo,r.hi-f.lo)
 if dt>6:continue
 win='S' if length<=210 else 'M';pool='ordinary' if f.deg*r.deg==1 else 'D'
 m=avail(x,y)
 ev=[z&m for z in masks]
 if min(z.bit_count() for z in ev[:10])<1:continue
 both=f.c&r.c&m;ex=f.a&r.a&m;one=f.b&r.b&m
 if (full&both).bit_count()<39:continue
 n=[z.bit_count() for z in ev];wc=[(z&both).bit_count() for z in ev]
 p=[v/(w or 1) for v,w in zip(wc,n)]
 e=[(z&ex).bit_count()/(w or 1) for z,w in zip(ev,n)]
 g=(f.bg&r.bg).bit_count()
 if min(p[:10])<.6:continue
 rec=dict(window=win,type=pool,x=x+1,y=y,length=length,F=f.primer,R=r.primer,Fdeg=f.deg,Rdeg=r.deg,max_delta=round(dt,3),n=sum(n),WP_n=sum(n[:10]),WP_exact=sum((z&ex).bit_count() for z in ev[:10]),WP_wc2=sum(wc[:10]),WP_mean=round(sum(p[:10])/10,5),WP_min=round(min(p[:10]),5),WP_eq_exact=round(sum(e[:10])/10,5),all_mean=round(sum(p)/15,5),all_exact=round(sum(e)/15,5),sp=sum(i>0 for i in wc),all_min=round(min(p),5),mt_wc2=(full&both).bit_count(),mt_exact=(full&ex).bit_count(),background=g,one=one.bit_count())
 for scope,k in [('WP',10),('Global',15)]:
    score=200*sum(p[:k])/k+40*min(p[:k])+25*sum(e[:k])/k+5*sum(n[:k])/sum(z.bit_count() for z in masks[:k])-min(45,g*.8)-.08*(f.deg+r.deg)-.8*dt+3*one.bit_count()/m.bit_count()
    ranked[win,pool,scope].append((score,rec))
 if pool=='D' and dt<=5.1:
    for sc,kk in [('WP_exact',10),('Global_exact',15)]:
        scval=130*sum(e[:kk])/kk+75*sum(p[:kk])/kk+35*min(p[:kk])+30*(full&ex).bit_count()/43+30*sum(n[:kk])/sum(z.bit_count() for z in masks[:kk])-min(32,g*.32)-.5*dt
        ranked[win,'top_exact',sc].append((scval,rec))
out=[];assays=[];seen={}
for group,vals in sorted(ranked.items()):
 chosen=[]
 for score,v in sorted(vals,key=lambda v:-v[0]):
    key=v['F'],v['R']
    if sum(abs(a-v['x'])<=6 and abs(b-v['y'])<=6 for a,b in chosen)>=2:continue
    chosen.append((v['x'],v['y']))
    if key not in seen:
        j='trial%03d'%(len(seen)+1);seen[key]=j
        assays.append(dict(assay=j,F=v['F'],R=v['R']))
    out.append(dict(assay=seen[key],focus=group[2],rank=len(chosen),score=round(score,4),**v))
    if len(chosen)>=12:break
 print(group,len(vals),out[-len(chosen)] if chosen else '',flush=True)
table('results/ranked.tsv',out)
table('sequences/trials.tsv',assays)
