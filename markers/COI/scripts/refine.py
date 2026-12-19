"""Second, finite sensitivity screen informed by recurrent target binding-site haplotypes."""
from panel import table
out=[]
def add(x,y,f,r):
    out.append(dict(assay='refine%03d'%(len(out)+1),F=f,R=r,x=x,y=y,length=y-x+1))
for f in ['ATGCTTCWAGTAGCAGAYATRC','ATGCTTCWAGTWGCAGAYATRC','ATGCTTCWAGTAGCAGAYATRC','ATGCTTCAAGTWGCAGAYATRC']:
 for r in ['ACYCCATGATAAGAGTAAGTBGA','ACYCCATGATARGAGTAAGTBGA','CYCCATGATARGAGTAAGTBGA']:
    x=334 if len(out)<6 or len(out)>=9 else 335
    add(x,474+len(r),f[x-334:],r)
for f in ['AGRTCTCTTATTCGYTGRAG','AGNTCTCTTATTCGYTGRAG','AGVTCTCTTATTCGYTGRAG','AGRTCTCTTATTCGTTGRAG']:
 for r in ['TAGAYATAAGCATAAGATAAAGHG','TAGAYATAAGYATAAGATAAAGHG','AGAYATAAGYATAAGATAAAGHGA','GAYATAAGCATAAGATAAAGHGA','TAGACATAAGYATAAGATAAAGHG','GGAGGGTARATTGTYCAYCC','GGAGGGTARATDGTYCAYCC','GGAGGGTAAATDGTYCAYCC','GGAGGGTARATWGTYCAYCC']:
    add(178,470 if r.startswith('GG') else 424 if r.startswith('TA') else 423 if r.startswith('AG') else 422,f,r)
table('sequences/refined.tsv',out)
