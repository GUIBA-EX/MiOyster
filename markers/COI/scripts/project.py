"""Independent homologous windows indexed by KJ855241.1 COI coding bases 1..810."""
from panel import *
from Bio.Align import PairwiseAligner
from Bio.Seq import reverse_complement as rc
from functools import lru_cache
import numpy as np
M={r['accession']:r for r in read('data/manifest.tsv')}
D={r['accession']:r['sequence'] for r in read('data/panel.tsv')}
ref=D['KJ855241.1'][:810]
A={r.id:str(r.seq).upper() for r in SeqIO.parse('data/mt_alignment.fa','fasta')}
idx=[i for i,x in enumerate(A['KJ855241.1']) if x!='-'][:len(ref)]
assert ''.join(A['KJ855241.1'][i] for i in idx)==ref
aligner=PairwiseAligner(mode='local',match_score=2,mismatch_score=-2,open_gap_score=-9,extend_gap_score=-2)
@lru_cache(None)
def project(seq):
    s=seq; rev=rc(s)
    if aligner.score(ref,rev)>aligner.score(ref,s):s=rev
    p=aligner.align(ref,s)[0];z=['-']*len(ref)
    for (a,b),(c,d) in zip(*p.aligned):z[a:b]=s[c:d]
    return ''.join(z)
out=[]
for a,r in M.items():
    if r['representative']!=a or r['layer'] not in ['complete','fragment','assembly']:continue
    if a in A:s=''.join(A[a][i] for i in idx)
    else:s=project(D[a])
    matches=sum(u==v for u,v in zip(s,ref))
    cover=len(s)-s.count('-')
    out.append(dict(accession=a,aligned=s,covered=cover,identity=round(matches/max(1,cover),4)))
    if len(out)%500==0:print(len(out),flush=True)
table('data/projected.tsv',out)
