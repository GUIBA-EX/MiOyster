from assemble import *
ps={r['assay']:r for r in csv.DictReader(open(seq/'primer_pairs.csv'))}
fasta=(seq/'primers.fasta').read_text().splitlines()
assert len(fasta)==12 and len(ps)==3
assert dict(zip([x[1:] for x in fasta[::2]],fasta[1::2]))=={p[q+'_id']:p[q+'_5to3'] for p in ps.values() for q in 'FR'}=={r['id']:r['sequence_5to3'] for r in csv.DictReader(open(seq/'oligos.csv'))}
states=defaultdict(dict);bg=defaultdict(set);info={};tbl={r['design']:r for r in read(out/'S1_assays.tsv')}
for r in read(out/'S3_target_records.tsv'):
 a,i=r['design'],r['midori_id'];states[a][i]=r['state'];info[i]=r['label']
for r in read(out/'S4_background.tsv'):bg[r['design']].add(r['midori_id'])
def hits(a):return {i for i,z in states[a].items() if z in ('exact','WC1','WC2')}
for a,r in tbl.items():
 assert len(hits(a))==int(r['target_WC2']) and len(bg[a])==int(r['background_WC2'])
 assert sum(x!='unknown' for x in states[a].values())==int(r['target_evaluable'])
code=dict(A='A',C='C',G='G',T='T',R='AG',Y='CT',W='AT',K='GT',B='CGT')
prods=defaultdict(dict)
for r in read(out/'S12_products.tsv'):
 a,i=r['assay'],r['midori_id']
 for q in 'FR':
  p=ps[a][q+'_5to3'];s=r[q+'_template'];assert len(p)==len(s)
  mismatch=[len(s)-j for j,b in enumerate(s) if b not in code[p[j]]]
  assert len(mismatch)==int(r[q+'_mismatch'])<=2 and all(x>3 for x in mismatch)
 if r['group']=='target':
  assert i not in prods[a]
  prods[a][i]=r['insert']
for a in ps:assert set(prods[a])==hits(a)
s,l=name('S303'),name('L207');common=hits(s)&hits(l)
for a in (s,l):
 buckets=defaultdict(set)
 for i in common:buckets[prods[a][i]].add(info[i])
 print(a,len(common),len(buckets),sum(len(v)>1 for v in buckets.values()),sum({'Magallana gigas','Magallana angulata'}<=v for v in buckets.values()))
write(out/'S18_shared_panel.tsv',(dict(midori_id=i,label=info[i],COI_SD=prods[s][i],COI_LD=prods[l][i]) for i in sorted(common)))
for r in read(out/'S6_combinations.tsv'):
 a,b=r['short'],r['long'];assert len(hits(a)|hits(b))==int(r['wc2']) and len(bg[a]|bg[b])==int(r['bg'])
for a,b in [(name('v1-COI-SD'),name('v1-COI-LD')),(name('S11'),name('L22'))]:
 H=hits(a)|hits(b);v=hits(s)|hits(l);print(a,len(H),len(H-v),len(v-H),len(bg[a]|bg[b]))
print('Checks passed')
