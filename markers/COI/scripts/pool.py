"""Five sequences per direction, staggered 5' ends, common insert with refine006."""
from panel import table
from itertools import product
F=['TAATGCTTCAAGTAGCAGAYATAC','GCTTCWAGTAGCAGACATGC','GCTTCAAGTWGCRGATATGC','TTAATACTTYAAGTTGCAGATATGC','ATACTTCAAGTAGCGGATATGC']
R=['ACTCCRTGATAAGAGTAAGTYGA','ACYCCATGATAAGAGTARGTTGA','AAACRCCATGATAAGARTAAGTTGA','CTCCATGRTAGGAGTAAGTKGA','CCCGTGATAGGAGTAAGTTGA']
table('sequences/pool.tsv',[dict(oligo='MiOyster-COI-SD-Mix_'+side+str(i),side=side,sequence_5to3=u,x=356-len(u) if side=='F' else 475,y=355 if side=='F' else 474+len(u)) for side,V in zip('FR',[F,R]) for i,u in enumerate(V,1)])
table('sequences/pool_pairs.tsv',[dict(assay='mix%d%d'%(i,j),F=f,R=r,x=356-len(f),y=474+len(r),length=119+len(f)+len(r)) for (i,f),(j,r) in product(enumerate(F,1),enumerate(R,1))])
