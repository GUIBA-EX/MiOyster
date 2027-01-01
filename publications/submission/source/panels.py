from assemble import *
from Bio.Align import PairwiseAligner
from Bio.Seq import reverse_complement
import subprocess
from io import StringIO
from Bio import SeqIO
W=base.parent/'work'
S=next(r['sequence'] for r in read(base.parent/'MiOyster/data/panel.tsv') if r['accession']=='NC_001276.1')[17339:17790]
al=PairwiseAligner(mode='local',match_score=2,mismatch_score=-3,open_gap_score=-6,extend_gap_score=-2)
def align(s):
 rev=reverse_complement(s)
 if al.score(S,rev)>al.score(S,s):s=rev
 ref=['-']*len(S)
 for (l,h),(u,v) in zip(*al.align(S,s)[0].aligned):ref[l:h]=s[u:v]
 return ''.join(ref)
a6={r['midori_id']:r['label'] for r in read(out/'S3_target_records.tsv') if r['design']==name('16S-A6') and r['state']!='unknown'}
d=W/'d8/lrRNA'
with open(d/'oysters.fa') as f:seqs={int(i.strip()[1:]):next(f).strip() for i in f}
p16={h.split(';')[0]:align(seqs[i])[17520-17340:17720-17340+1] for i,h in enumerate(open(d/'headers'),1) if i in seqs and h.split(';')[0] in a6}
assert len(p16)==274
rC=[r for r in read(W/'coirev/oysters.tsv') if r['group']=='target' and set(r['aligned'][177:512])<=set('ACGT')]
C={r['midori_id']:r['label'] for r in rC};pC={r['midori_id']:r['aligned'][149:540] for r in rC}
rows=[]
for k,D,L in [('16S',p16,a6),('COI',pC,C)]:
 selected=set()
 for s in sorted(set(L.values())):
  ids=sorted((i for i in D if L[i]==s),key=lambda i:(sum(x not in 'ACGT' for x in D[i]),i))
  selected.update(ids[:2])
 print(k,len(D),len(selected),len(set(L.values())))
 for i,v in D.items():rows.append(dict(marker=k,midori_id=i,label=L[i],displayed=int(i in selected),projection=v))
write(out/'S19_windows.tsv',rows)
panel={r['midori_id'] for r in read(out/'S18_shared_panel.tsv')}
ident=[]
for a in main:
 if a=='16S-A5':continue  # Both pairs yield identical 16S inserts, checked by audit.py.
 samples=defaultdict(list)
 for r in read(out/'S12_products.tsv'):
  if r['group']=='target' and r['assay']==name(a) and (a=='16S-A6' or r['midori_id'] in panel):samples[r['label']].append((r['insert'],r['midori_id']))
 orig={}
 for lab,records in sorted(samples.items()):
  cnt=Counter(v for v,i in records);v=min(cnt,key=lambda x:(-cnt[x],x));i=min(i for z,i in records if z==v)
  orig[lab]=(v,i,cnt[v])
 if a=='16S-A6':
  fasta=''.join('>'+str(j)+'\n'+v[0]+'\n' for j,v in enumerate(orig.values()))
  res=subprocess.run(['mafft','--quiet','--auto','-'],input=fasta,text=True,capture_output=True,check=True)
  aln={int(r.id):str(r.seq).upper() for r in SeqIO.parse(StringIO(res.stdout),'fasta')}
 for j,(lab,(v,i,n)) in enumerate(orig.items()):
  z=aln[j] if a=='16S-A6' else v
  assert z.replace('-','')==v
  ident.append(dict(assay=name(a),label=lab,midori_id=i,frequency=n,aligned=z))
write(out/'S20_identity_panel.tsv',ident)
