from itertools import product
import primer3,csv
from functools import lru_cache
codes=dict(R='AG',Y='CT',S='GC',W='AT',K='GT',M='AC',B='CGT',D='AGT',H='ACT',V='ACG',N='ACGT')
@lru_cache(None)
def tm(s,n):
 return primer3.calc_tm(s,mv_conc=50,dv_conc=2.5,dntp_conc=.8,dna_conc=n)
with open('results/oligo_tm.tsv','w') as f:
 print('primer','low','high',sep='\t',file=f)
 for p in sorted(set(r['primer'] for r in csv.DictReader(open('results/oligo_screen.tsv'),delimiter='\t'))):
    variants=[''.join(x) for x in product(*(codes.get(b,b) for b in p))]
    z=[tm(x,500/len(variants)) for x in variants]
    print(p,round(min(z),3),round(max(z),3),sep='\t',file=f)
