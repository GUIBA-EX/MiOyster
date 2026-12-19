import gzip,csv,glob,re
from Bio import SeqIO
from pathlib import Path
csv.field_size_limit(2000000)
d=Path(__file__).resolve().parents[1]/'data'
root=d.parents[2]/'data'
def rows(x):return csv.DictReader(open(root/(x+'.tsv')),delimiter='\t')
M={r['accession']:r for r in rows('manifest') if r['layer'] in ('complete','assembly','external_complete')}
data={r['accession']:r for r in rows('panel') if r['accession'] in M}
print(len(data))
with open(d/'mt_metadata.tsv','w') as file:
 w=csv.DictWriter(file,fieldnames=list(next(iter(M.values()))),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(M.values())
with gzip.GzipFile(d/'mt.tsv.gz','w',mtime=0) as f:
 f.write(b'accession\tsequence\tcircular\n')
 for x in data.values():f.write(('\t'.join(x.values())+'\n').encode())
with open(d/'COI_anchors.fa','w') as out:
 for file in sorted(glob.glob(str(root/'raw/complete*.gb.gz')))+[str(root/'raw/NC_007175.2.gb')]:
    for r in SeqIO.parse(gzip.open(file,'rt') if file.endswith('gz') else file,'gb'):
        if r.id not in M or M[r.id]['layer']!='complete' or M[r.id]['representative']!=r.id: continue
        feat=[z for z in r.features if z.type=='CDS' and any(re.search('oxidase subunit (I|1)$|^COX?[I1]$',x,re.I) for x in z.qualifiers.get('product',[])+z.qualifiers.get('gene',[]))]
        if len(feat)!=1: print(r.id,'no feature');continue
        h=feat[0];s=str(h.extract(r.seq))
        out.write('>'+r.id+' '+str(h.location)+'\n'+s+'\n')
