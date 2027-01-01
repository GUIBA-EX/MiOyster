"""Extract existing same-accession results from the archived MiOyster scans."""
from assemble import *
root=base.parent
def core(p):
 return {r['accession']:r['label'] for r in read(p/'data/manifest.tsv') if r['group'] in ('WP','Atlantic') and r['layer']=='complete' and r['representative']==r['accession']}
M=core(root/'MiOyster')
assert M==core(root/'MiOyster/markers/COI') and len(M)==43
H=defaultdict(dict)
for d in ['d8/16Sfinal','coirev/COIfinal']:
 for r in read(root/'work'/d/'hits.tsv'):
  k,i=r['assay'],r['accession']
  if k in main and i in M and r['wc2']=='1':
   assert i not in H[k]
   H[k][i]=r
def records():
 for i in sorted(M,key=lambda i:(M[i],i)):
  t={'accession':i,'label':M[i]}
  for k,u in main.items():
   r=H[k][i]
   t[u+'_state']='exact' if r['exact']=='1' else 'WC1' if r['wc1']=='1' else 'WC2'
   t[u+'_insert']=r['insert']
  yield t
write(out/'S21_mitogenomes.tsv',records())
