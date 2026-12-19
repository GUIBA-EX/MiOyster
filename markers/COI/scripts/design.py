"""Finite consensus-guided search on the homologous 5' COI barcode region."""
from panel import *
import itertools,math
from Bio.Seq import reverse_complement as rc
from Bio.Data.IUPACData import ambiguous_dna_values as bases
M={r['accession']:r for r in read('data/manifest.tsv')}
G={v['label']:v['group'] for v in M.values()}
T=defaultdict(list);bg=[]
for r in read('data/projected.tsv'):
 a=r['accession'];d=M[a];s=r['aligned']
 if float(r['identity'])<0.66:continue
 if d['group'] in ['WP','Atlantic','extension']:T[d['label']].append(s)
 elif d['group'] in ['other_oysters','Talonostrea']:bg.append(s)
def majority(column):
 c=Counter(x for x in column if x in 'ACGT')
 return min(c,key=lambda x:(-c[x],x)) if c else '-'
labels=sorted(T,key=lambda n:(G[n]!='WP',G[n]=='extension',n))
templs=[''.join(map(majority,zip(*T[n]))) for n in labels]
table('results/consensus.tsv',[dict(label=n,n=len(T[n]),template=s) for n,s in zip(labels,templs)])
code={frozenset(x):c for c,x in bases.items() if c!='X'}
def masks(S):
 return [{c:sum(1<<i for i,x in enumerate(col) if x in b) for c,b in bases.items()} for col in zip(*S)]
# Precompute 4 singleton masks first for the large background.
def bigmasks(S):
 z=[]
 for col in zip(*S):
    m=dict.fromkeys('ACGT',0)
    for i,c in enumerate(col):
        if c in m:m[c]|=1<<i
    z.append({c:sum(m[b] for b in bs) for c,bs in bases.items()})
 return z
tm=masks(templs);bm=bigmasks(bg)
allT=(1<<len(labels))-1;wp=(1<<10)-1
print('species',labels, 'background',len(bg))
def mm(pos,s,d,m):
 a=b=c=-1
 for j,x in enumerate(s if d=='F' else s[::-1]):
    mask=m[pos+j if d=='F' else pos+len(s)-1-j][x]
    if j>=len(s)-3:a,b,c=a&mask,b&mask,c&mask
    else:a,b,c=a&mask,(b&mask)|a,(c&mask)|b
 return a,b,c
def valid(s):
 return not any(any(all(x in bases[z] for z in s[j:j+5]) for j in range(len(s)-4)) for x in 'ATCG')
def profile(seq,i,d):
 a,b,c=mm(i,seq,d,tm)
 return (c.bit_count()*7+(c&wp).bit_count()*10+b.bit_count()*2+a.bit_count()*3+(a&wp).bit_count()*2, a,b,c)
out=[]
for i in range(135,676):
 for d in ['F','R']:
    best={}
    for L in range(18,25):
        end=i+L if d=='F' else i
        start=end-L
        if start<125 or end>708:continue
        substr=[s[start:end] for s in templs]
        if any('-' in s for s in substr[:10]):continue
        for scope,k in [('WP',10),('Global',len(labels))]:
            templates=substr[:k]
            cnt=[Counter(v for v in col if v in 'ACGT') for col in zip(*templates)]
            seq=''.join(majority(col) for col in zip(*templates))
            if not set(seq)<=set('ACGT'):continue
            mods=[(j,v) for j,c in enumerate(cnt) for v in c if v!=seq[j]]
            def score(seq):
                val,a,b,c=profile(seq,start,d)
                return (val if scope=='Global' else 15*(c&wp).bit_count()+4*(b&wp).bit_count()+6*(a&wp).bit_count()+c.bit_count(),val)
            for step in range(4):
                deg=math.prod(len(bases[x]) for x in seq)
                p=seq if d=='F' else rc(seq)
                _,a,b,c=profile(seq,start,d)
                if len(bases[p[-1]])==1 and any(z in 'GC' for z in p[-3:]) and valid(p) and (c&wp).bit_count()>=7:
                    key=(d,start,L,p)
                    if key not in best:
                        bgmask=mm(start,seq,d,bm)[-1]
                        best[key]=dict(direction=d,pos=start,length=L,primer=p,deg=deg,exact=a,wc1=b,wc2=c,bg=hex(bgmask))
                if step==3:break
                alts=[]
                for j,v in mods:
                    choices=set(bases[seq[j]])
                    if v in choices or (j==L-1 if d=='F' else j==0):continue
                    if deg*(len(choices)+1)//len(choices)>8:continue
                    new=seq[:j]+code[frozenset(choices|{v})]+seq[j+1:]
                    alts.append((score(new),cnt[j][v],new))
                if not alts:break
                seq=max(alts)[-1]
    out.extend(best.values())
table('results/oligo_screen.tsv',out)
print(len(out))
