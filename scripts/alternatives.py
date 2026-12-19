"""Derive local ordinary / minimum IUPAC reverse variants from 3 WP templates.
Keep F fixed in the WP short-window tests. All sequences written 5prime first."""
from Bio.Seq import Seq
from Bio.Data.IUPACData import ambiguous_dna_values
import csv
codes={frozenset(v):k for k,v in ambiguous_dna_values.items() if k!='X'}
csv.field_size_limit(2000000)
D={r['accession']:r['sequence'] for r in csv.DictReader(open('data/panel.tsv'),delimiter='\t')}
F='AGACCCCGTGCAACTTTG'
R='CCTGTTATCCCCGGCGTA'
def tail(a):
    s=D[a];i=s.index(str(Seq(R).reverse_complement()),s.index(F))
    return str(Seq(s[i-35:i]).reverse_complement())
seqs=[tail(a) for a in ('NC_001276.1','MH051332.1','PV564049.1')]
cons=''.join(codes[frozenset(cs)] for cs in zip(*seqs))
T=open('sequences/baselines.tsv').read()
with open('sequences/assays.tsv','w') as f:
 f.write(T)
 def emit(name,u,v,src):print(name,u,v,'16S',src,sep='\t',file=f)
 emit('R19_test',F,'G'+R,'extend R')
 emit('F19R19','A'+F,'G'+R,'extend both')
 emit('long_WP','AAAA'+F,'G'+R,'retain 5A')
 emit('long_Global','AARA'+F,'G'+R,'retain degeneracy')
 for start,end in [(1,25),(1,26),(1,27),(2,27),(3,27),(1,28),(2,28),(3,28),(4,28)]:
    key='WP_'+str(start)+'_'+str(end)
    for suf,s in [('',seqs[0]),('D',cons)]:emit(('MiOyster-16S-XS' if key=='WP_1_27' else key)+suf,F,s[start:end],'WP local R search')
 emit('MiOyster-16S-S','AAA'+F,'G'+R,'regional ordinary outer window')
 emit('MiOyster-16S-SD','ARA'+F,'G'+R,'global outer window')
# Keep the 3prime site downstream of the indel in PV132361.1 and PV132372.1.
with open('sequences/assays.tsv','a') as f:
 for start in [8,9]:
    for ext in [5,6,7,8]:
        def site(a):
            h=tail(a)
            return R[-ext:]+h[:27-start]
        refs=[site(a) for a in ('NC_001276.1','NC_015248.1','PV564049.1')]
        mix=''.join(codes[frozenset(cs)] for cs in zip(*refs))
        for length,u in [(18,F),(21,'AAA'+F)]:
            for su,v in [('',refs[0]),('D',mix)]:
                emit(f'in_{length}_{start}_{ext}{su}',u,v,'indel avoiding R')
