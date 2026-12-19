"""Map homologous intervals independently of oligo matching on the Ostreidae panels."""
from Bio.Align import PairwiseAligner
from Bio.Seq import reverse_complement as rc
from functools import lru_cache
from panel import table
import csv
csv.field_size_limit(2_000_000)
def read(p):
    with open(p) as f:yield from csv.DictReader(f,delimiter='\t')
D={x['accession']:x['sequence'] for x in read('data/panel.tsv')}
ref=D['NC_001276.1'][17339:17790]
# 1-based inclusive, plus strand of NC_001276.1. Includes the full binding sites.
intervals={'S':(17546,17566,17689,17707),'XS':(17549,17566,17662,17687),'v1':(17545,17562,17689,17705),'Gense':(17420,17440,17548,17565)}
al=PairwiseAligner(mode='local',match_score=2,mismatch_score=-3,open_gap_score=-6,extend_gap_score=-1)
@lru_cache(None)
def project(s,circ):
    if circ:s+=s[:450]
    rev=rc(s)
    strand='+' if al.score(ref,s)>=al.score(ref,rev) else '-'
    if strand=='-':s=rev
    pair=al.align(ref,s)
    if not pair.score:return {}
    ar=pair[0];order={int(a)+17340:int(b) for a,b in zip(*ar.indices) if min(a,b)>=0}
    result={}
    for w,(a,b,c,d) in intervals.items():
        rec=dict(window=w,orientation=strand,status='unknown',F_site='',R_site='',insert='',bp='',identity='',near_edge='')
        result[w]=rec
        if not all(x in order for x in [a,b,c,d]):continue
        i,j,k,l=[order[x] for x in [a,b,c,d]]
        reg=s[i:l+1];identical=sum(q in order and ref[q-17340]==s[order[q]] for q in range(a,d+1))
        ident=identical/max(len(reg),d-a+1)
        if ident<.65 or not set(reg)<=set('ACTG') or not 70<=len(reg)<=450:continue
        region=s[j+1:k]
        gap=any((q not in order or order[q]!=order[left]+q-left) for left,right in [(a,b),(c,d)] for q in range(left,right+1))
        rec.update(status='binding_indel' if gap else 'mapped',F_site=s[i:j+1],R_site=rc(s[k:l+1]),insert=region,bp=len(reg),identity=round(ident,4),near_edge=int(not circ and min(i,len(s)-l-1)<5))
    return result
rows=[]
for r in read('data/manifest.tsv'):
    a=r['accession']
    if r['layer'] not in {'complete','fragment','assembly'}:continue
    mapped=project(D[a],r['circular']=='1')
    for w,m in mapped.items():rows.append(dict(accession=a,**m))
table('results/site_projection.tsv',rows)
print(len(rows),project.cache_info())
