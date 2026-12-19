from panel import *
from Bio.Seq import reverse_complement as rc
M={r['accession']:r for r in read('data/manifest.tsv')};pro={r['accession']:r['aligned'] for r in read('data/projected.tsv') if float(r['identity'])>=.66}
targets=['WP','Atlantic','extension']
gd={'PQ452111.1','PQ455391.1','PQ455392.1'}
def subset(l,gg):return {a for a,r in M.items() if r['representative']==a and r['layer'] in l and (not gg or r['group'] in gg)}
def main():
 assays={r['assay']:r for r in read('sequences/assays.tsv')};thermo=defaultdict(list)
 for r in read('results/thermodynamics.tsv'):thermo[r['assay']].append(r)
 rank={r['assay']:r for f in ['results/ranked.tsv','sequences/refined.tsv','sequences/pool_pairs.tsv'] for r in read(f)}
 bg=subset(['complete'],['other_oysters']);ext=subset(['external_complete','MiCucumber','external_fragment'],[])
 at=subset(['complete'],['Atlantic']);wp=subset(['complete'],['WP']);bf=subset(['fragment'],['other_oysters']);tal=subset(['fragment','complete'],['Talonostrea'])
 actual=defaultdict(lambda:defaultdict(set));ins=defaultdict(lambda:defaultdict(set))
 for r in read('results/products.tsv.gz'):
    a=r['accession'];t=r['assay'];m=M[a]
    for k in ['exact','wc1','wc2','gt2','wc2_free']:
        if r[k]=='1':actual[t][k].add(a)
    if r['wc2']=='1' and m['group'] in targets and m['layer'] in ['complete','assembly','fragment']:ins[t][r['insert']].add(m['label'])
 rows=[]
 for t,r in assays.items():
    hits=actual[t];ex=hits['exact'];h=hits['wc2'];one=hits['wc1'];z=thermo[t]
    rankv=rank.get(t,{});x=int(rankv.get('x',0));y=int(rankv.get('y',0))
    collisions=[v for v in ins[t].values() if len(v)>1]
    def mx(c):return round(max(float(b[c]) for b in z),2) if z else ''
    rows.append(dict(assay=t,length=y-x+1 if y else '-',dTm=mx('max_difference'),hairpin=mx('hairpin_max'),dimer=mx('dimer_max'),WP_exact=len(wp&ex),WP_wc1=len(wp&one),WP_wc2=len(wp&h),Atlantic=len(at&h),bg=len(bg&h),frag_bg=len(bf&h),talon=len(tal&h),ext=len(ext&h),gd=len(gd&h),GTbg=len((bg|bf|ext)&hits['gt2']),free=len((bg|bf|ext)&hits['wc2_free']),shared=len(collisions),ga=sum('Magallana gigas' in v and 'Magallana angulata' in v for v in collisions),minWP=rankv.get('WP_min',''),minGlobal=rankv.get('all_min',''),F=r['F'],R=r['R']))
 table('results/assay_comparison.tsv',rows)
if __name__=='__main__':main()
