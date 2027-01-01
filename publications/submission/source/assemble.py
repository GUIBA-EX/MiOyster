from pathlib import Path
import csv,gzip,math,itertools,shutil
from collections import Counter,defaultdict
base=Path(__file__).resolve().parent.parent
A=base.parent/'MiOyster_v2_d8';B=base.parent/'MiOyster_COI_d8'
out=base/'Data_S1' if (base/'Data_S1').is_dir() else base.parents[1]/'Data_S1'
seq=base/'sequences' if (base/'sequences').is_dir() else out/'sequences'
def read(p):
 with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:yield from csv.DictReader(f,delimiter='\t')
def write(p,rows):
 rows=list(rows)
 with open(p,'w',newline='') as f:
  z=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter=',' if p.suffix=='.csv' else '\t',lineterminator='\n');z.writeheader();z.writerows(rows)
main={'16S-A5':'16S-S','16S-A6':'16S-SD','S303':'COI-SD','L207':'COI-LD'}
aliases={**main,'S111':'COI-SD-alt','L111':'COI-LD-alt','S11':'COI-SD-screen','L22':'COI-LD-screen',**{'v1-'+x:'MiOyster-v1-'+x for x in ('16S-SD','COI-SD','COI-LD')}}
def name(a):return aliases.get(a,a)
def tagged(r):
 return {k:name(v) if k in ['design','assay','short','long','candidate','baseline','other_pair'] else v for k,v in r.items()}
def data(a):return A if a.startswith(('16S','v1-')) else B
def lookup(a,path):return next(r for r in read(data(a)/path) if r['design']==a)
if __name__=='__main__':
 pairs=[];ol=[];mapping=[]
 for a in aliases:
  if a.startswith('v1-'):
   folder=base.parent/'MiOyster'
   if 'COI' in a:folder=folder/'markers/COI'
   v=next(r for r in csv.DictReader(open(folder/'sequences/primer_pairs.csv')) if r['assay']=='MiOyster-'+a[3:])
   mapping.append(dict(assay=name(a),archive=a,role='v1_comparator',F_5to3=v['F_5to3'],R_5to3=v['R_5to3'],bp=v['bp']))
   continue
  r=lookup(a,'sequences/pairs.tsv');t=lookup(a,'results/thermo.tsv')
  p=name(a);g=r['marker'];x=int(r['x']);y=int(r['y'])
  assert y-x+1==int(r['bp'])==int(r['insert'])+len(r['F'])+len(r['R'])
  mapping.append(dict(assay=p,archive=a,role='final' if a in main else 'alternative' if a in ('S111','L111') else 'screening_comparator',F_5to3=r['F'],R_5to3=r['R'],bp=r['bp']))
  if a not in main:continue
  for d in 'FR':
   s=r[d];n=math.prod(1 if b in 'ACGT' else 2 if b in 'RYSWKM' else 3 if b in 'BDHV' else 4 for b in s)
   assert n==int(t[d+'deg'])<=8
   ol.append(dict(id=p+'_'+d,gene=g,assay=main[a].split('-')[1],direction=d,sequence_5to3=s,length=len(s),degeneracy=n,Tm_min_C=t[d+'min'],Tm_max_C=t[d+'max']))
  pairs.append(dict(assay=p,F_id=p+'_F',R_id=p+'_R',F_5to3=r['F'],R_5to3=r['R'],degeneracy_F=t['Fdeg'],degeneracy_R=t['Rdeg'],reference='NC_001276.1' if g=='16S' else 'KJ855241.1 COI',F5=x,F3=x+len(r['F'])-1,R5=y,R3=y-len(r['R'])+1,product_bp=r['bp'],insert_bp=r['insert'],max_delta_Tm_C=t['gap']))
 write(seq/'primer_pairs.csv',pairs);write(seq/'oligos.csv',ol);write(seq/'name_crosswalk.tsv',mapping)
 (seq/'primers.fasta').write_text(''.join('>'+r['id']+'\n'+r['sequence_5to3']+'\n' for r in ol))
 for source,target in [('summary','S1_assays'),('by_species','S2_labels'),('targets','S3_target_records'),('background_hits','S4_background'),('thermo','S5_thermodynamics')]:
  write(out/(target+'.tsv'),(tagged(r) for d in [A,B] for r in read(d/'results'/(source+'.tsv')) if r['design'] in aliases and data(r['design'])==d))
 for orig,new in [('scenarios','S6_combinations'),('scenario_changes','S7_combination_changes'),('scenario_species','S8_combination_labels'),('shortlist_losses','S9_recovery')]:
  write(out/(new+'.tsv'),(tagged(r) for r in read(B/'results'/(orig+'.tsv')) if r.get('design',r.get('short')) in aliases and r.get('long','S303') in aliases))
 for path,source in [(B,'window_identity'),(B,'sensitivity_hits')]:
  write(out/('S10_identity.tsv' if source=='window_identity' else 'S11_COI_sensitivity.tsv'),map(tagged,read(path/'results'/(source+'.tsv'))))
 products=[];counts=defaultdict(Counter);res=defaultdict(lambda:defaultdict(set));hits=defaultdict(set)
 for d in [A,B]:
  for r in read(d/'results/products.tsv.gz'):
   a=r['assay']
   if a not in main or d!=data(a) or r['wc2']!='1':continue
   products.append(tagged(r));i=r['midori_id'];g=r['group'];s=r['label']
   if g=='target':
    counts[a,s][r['F_template'],r['R_template']]+=1;res[a][r['insert']].add(s);hits[a].add(i)
 write(out/'S12_products.tsv',products)
 aligned=[];inserts=[]
 for a in main:
  r=lookup(a,'results/summary.tsv')
  assert len(hits[a])==int(r['target_WC2'])
  print(a,'target inserts',len(res[a]),'shared',sum(len(t)>1 for t in res[a].values()))
  for ins,u in sorted(res[a].items()):inserts.append(dict(assay=name(a),insert=ins,n_labels=len(u),labels='; '.join(sorted(u))))
  for b,lab in sorted(counts):
   if b!=a:continue
   (f,q),n=sorted(counts[a,lab].items(),key=lambda x:(-x[1],x[0]))[0]
   aligned.append(dict(assay=name(a),group='target',label=lab,F_template=f,R_template=q,n_products=n,total_products=sum(counts[a,lab].values()),example=min(r['midori_id'] for r in products if r['assay']==name(a) and r['label']==lab and r['F_template']==f and r['R_template']==q)))
  for r in products:
   if r['assay']==name(a) and r['group'] in ('Talonostrea','other_Ostreidae','outside_Ostreidae'):aligned.append(dict(assay=name(a),group='background',label=r['label'],F_template=r['F_template'],R_template=r['R_template'],n_products=1,total_products=1,example=r['midori_id']))
 write(out/'S13_binding_sites.tsv',aligned);write(out/'S14_inserts.tsv',inserts)
 for tag,d in [('16S',A),('COI',B)]:
  write(out/('S15_'+tag+'_core.tsv'),(tagged(r) for r in read(d/'results'/(tag+'_original_final.tsv')) if r['assay'] in main))
 write(out/'S16_COI_search.tsv',(dict(**tagged(r),**{k:v for k,v in t.items() if k in ['F','R','x','y','bp','insert','marker']}) for r,t in zip(read(B/'results/summary.tsv'),read(B/'sequences/pairs.tsv'),strict=True) if r['design']==t['design']))
 write(out/'S17_COI_unions.tsv',map(tagged,read(B/'results/joint.tsv')))
 for d in (A,B):
  assert 'PASS' in (d/'results/verification.txt').read_text()
 print('Primary WC2 products',len(products))
