"""Checks and sensitivity tables specific to the frozen 2026-12-19 release."""
import csv,gzip,hashlib,json,collections,itertools
from pathlib import Path
from Bio import SeqIO
from panel import table
from crosscheck import scan
def read(p):
    with open(p) as f: yield from csv.DictReader(f,delimiter='\t')
q=json.loads(Path('results/crosscheck.json').read_text())
assert q['status']=='PASS'
for f,digest in q['input_sha256'].items():assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==digest
db={r['accession']:r for r in read('data/manifest.tsv')}
assert db['PQ459552.1']['sequence_sha256']==db['PQ459553.1']['sequence_sha256']
assert db['AB971935.1']['isolate']==db['AB971994.1']['isolate']=='EMB07'
assert db['AJ553901.1']['layer']==db['AJ553902.1']['layer']=='quarantine'
a={v['assay']:(v['F'],v['R']) for v in read('sequences/assays.tsv')}
s={r.id:str(r.seq) for r in SeqIO.parse('sequences/primers.fasta','fasta')}
for v in csv.DictReader(open('sequences/primer_pairs.csv')):
    t=v['assay']
    assert (v['F_5to3'],v['R_5to3'])==a[t]==(s[t+'_F'],s[t+'_R'])
    assert int(v['bp'])-int(v['insert_bp'])==sum(map(len,a[t]))
    assert int(v['R_5'])-int(v['F_5'])+1==int(v['bp'])
    lib={r['id']:r['insert'] for r in read('results/insert_labels.tsv') if r['assay']==t}
    assert lib=={r.id.split('_')[-1]:str(r.seq) for r in SeqIO.parse('sequences/'+t+'_inserts.fasta','fasta')}
assert len(s)==8 and len(set(s.values()))==6
A=collections.defaultdict(dict)
for r in read('results/calls.tsv'):
    if r['group'] in ['WP','Atlantic','extension'] and r['layer'] in ['complete','assembly','fragment'] and r['representative']==r['accession'] and r['projection'] in ['mapped','binding_indel']:
        A[r['assay']][r['accession']]=r
common=set.intersection(*map(set,A.values()));summary=[]
for t,dd in A.items():
    summary.append(dict(assay=t,n=len(common),labels=len({dd[k]['label'] for k in common}),exact=sum(int(dd[k]['exact']) for k in common),wc2=sum(int(dd[k]['wc2']) for k in common)))
table('results/seven_assay_intersection.tsv',summary)
print(summary)
out=[]
for file in sorted(Path('data/raw').glob('partial_*.gb.gz')):
    with gzip.open(file,'rt') as handle:
        for r in SeqIO.parse(handle,'gb'):
            if r.id!='AF092285.1':continue
            for name,strand,x,n,z,e in scan(str(r.seq),False,{k:a[k] for k in A}):
                out.append(dict(accession=r.id,assay=name,reason='16S annotated, no organelle qualifier. Excluded from totals.',strand=strand,f5=x,length=n,insert=z,exact=e,wc2=1))
table('results/AF092285_sensitivity.tsv',out)
for assay in ('MiOyster-16S-S','MiOyster-16S-SD'):
 assert all(A[assay][x]['exact']=='1' for x in ['PV132361.1','PV132372.1'])
 assert A[assay]['PQ999888.1']['wc2']=='0'
assert A['MiOyster-16S-XSD']['PQ999888.1']['exact']=='1'
print('PASS: paired summaries, sequence exports, database IDs and regional checks')
