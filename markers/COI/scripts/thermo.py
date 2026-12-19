"""Primer3 thermodynamic audit. No tails. Test every pair of concrete oligos in each assay."""
from itertools import product,combinations,combinations_with_replacement
import csv,primer3
from functools import lru_cache
def rows(path):return list(csv.DictReader(open(path),delimiter='\t'))
def write(path,records):
    with open(path,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records)
def expand(seq):
    symbols=dict(R='AG',Y='CT',K='GT',M='AC',S='CG',W='AT',B='CGT',D='AGT',H='ACT',V='ACG',N='ACGT')
    return [''.join(c) for c in product(*(symbols.get(x,x) for x in seq))]
conditions=[('brief',2.5,.8,500,'pool'),('Mi50',1.5,.6,50,'each'),('Mi200',1.5,.6,200,'pool')]
details=[];summ=[]
for name,mg,dntp,conc,mode in conditions:
    @lru_cache(None)
    def test(x,y,n):
        kw=dict(mv_conc=50,dv_conc=mg,dntp_conc=dntp,dna_conc=n,temp_c=60)
        if y=='-':z=primer3.calc_hairpin(x,**kw)
        elif x==y:z=primer3.calc_homodimer(x,**kw)
        else:z=primer3.calc_heterodimer(x,y,**kw)
        return z.tm,z.dg/1000
    for a in rows('sequences/assays.tsv')+[dict(assay='MiOyster-COI-SD-Mix')]:
        if a['assay']=='LerayMeyer':continue
        oligos=[];duplex={};hair=[];dim=[];ener=[]
        for side in ['F','R']:
            variants=expand(a[side]) if side in a else sorted(set(u for d in rows('sequences/pool.tsv') if d['side']==side for u in expand(d['sequence_5to3'])))
            n=conc/len(variants) if mode=='pool' else conc
            duplex[side]=[]
            for u in variants:
                oligos.append((side,u,n))
                duplex[side].append(primer3.calc_tm(u,mv_conc=50,dv_conc=mg,dntp_conc=dntp,dna_conc=n,tm_method='santalucia',salt_corrections_method='santalucia'))
                tm,dg=test(u,'-',n);hair.append(tm)
                details.append(dict(assay=a['assay'],condition=name,type='hairpin',sides=side,oligo1=u,oligo2='',nM=n,duplex_Tm=round(duplex[side][-1],3),structure_Tm=round(tm,3),structure_dG60_kcal=round(dg,3)))
        for (i,u,n),(j,v,m) in combinations_with_replacement(oligos,2):
            tm,dg=test(u,v,min(n,m));dim.append(tm);ener.append(dg)
            details.append(dict(assay=a['assay'],condition=name,type='homo' if u==v else 'hetero',sides=i+j,oligo1=u,oligo2=v,nM=min(n,m),duplex_Tm='',structure_Tm=round(tm,3),structure_dG60_kcal=round(dg,3)))
        f,r=duplex.values()
        cols='F_min F_max R_min R_max max_difference hairpin_max dimer_max dimer_min_dG60 margin'.split()
        vals=[min(f),max(f),min(r),max(r),max(abs(i-j) for i,j in product(f,r)),max(hair),max(dim),min(ener),min(f+r)-max(hair+dim)]
        summ.append(dict(assay=a['assay'],condition=name,F_deg=len(f),R_deg=len(r),**dict(zip(cols,[round(z,3) for z in vals]))))
write('results/thermodynamics.tsv',summ)
write('results/structures.tsv',details)
print('primer3-py',primer3.__version__)
