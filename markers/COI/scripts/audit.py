"""Fail fast on inconsistencies among the scanner, primer files and references."""
from panel import *
from Bio.Data.IUPACData import ambiguous_dna_values as B
from itertools import product
import subprocess,sys,io
import xml.etree.ElementTree as ET
def rows(p):return list(csv.DictReader(open('sequences/'+p+'.csv')))
def seq(f):return {u.id:str(u.seq) for u in SeqIO.parse(f,'fasta')}
def variants(s):return {''.join(t) for t in product(*(B[v] for v in s))}
def sha(p):return sha256(Path(p).read_bytes()).hexdigest()
check=json.loads(Path('results/crosscheck.json').read_text())
assert check['status']=='PASS' and all(sha(p)==h for p,h in check['input_sha256'].items())
A=seq('data/COI_anchors.fa')
assert len(A)==90 and A['NC_056354.1']==A['KJ855241.1']
M={r['accession']:r for r in read('data/manifest.tsv')}
assert len(M)==10310
for r in read('data/panel.tsv'):
    assert sha256(r['sequence'].encode()).hexdigest()==M[r['accession']]['sequence_sha256']
oligos=rows('oligos')+rows('pool_oligos')
fa=seq('sequences/primers.fasta')|seq('sequences/pool.fasta')
assert fa=={r['oligo']:r['sequence_5to3'] for r in oligos} and len(fa)==14
combined=defaultdict(set)
for r in oligos:
    d=variants(r['sequence_5to3']);assert len(d)==int(r['variants'])
    combined[r['used_in'],r['oligo'].split('_')[-1][0]]|=d
mix='MiOyster-COI-SD-Mix'
assert (len(combined[mix,'F']),len(combined[mix,'R']))==(11,16)
assert combined[mix,'F']|combined[mix,'R']==set(r['sequence_5to3'] for r in rows('pool_unique'))
for r in read('results/thermodynamics.tsv'):
    t=r['assay']
    if (t,'F') not in combined:continue
    for s in 'FR':assert len(combined[t,s])==int(r[s+'_deg'])
for r in read('sequences/pool_pairs.tsv'):
    assert int(r['x'])+len(r['F'])==356 and int(r['y'])-len(r['R'])==474
    assert len(r['F'])+len(r['R'])+119==int(r['length'])
for r in rows('primer_pairs'):
    assert r['F_5to3']==fa[r['assay']+'_F'] and r['R_5to3']==fa[r['assay']+'_R']
    assert int(r['bp'])==int(r['insert_bp'])+len(r['F_5to3'])+len(r['R_5to3'])
names=[r['assay'] for r in rows('primer_pairs')]+[mix]
assert len(list(read('results/species.tsv')))==48
for r in read('results/species.tsv'):
    assert 0<=int(r['exact'])<=int(r['wc1'])<=int(r['wc2'])<=int(r['evaluable'])==int(r['n'])-int(r['unknown'])
for t in names:
    lib=[r for r in read('results/insert_labels.tsv') if r['assay']==t]
    path='sequences/'+t+'_inserts.fasta'
    assert seq(path)=={t+'_'+r['id']:r['insert'] for r in lib}
    assert all(len(r['insert'])==(253 if t.endswith('-LD') else 119) for r in lib)
    output=subprocess.check_output([sys.executable,'scripts/lookup.py',t,path],text=True)
    assert [r['id'] for r in csv.DictReader(io.StringIO(output),delimiter='\t')]==[r['id'] for r in lib]
for f in ['amplicon_regions','base_matching']: ET.parse('figures/'+f+'.svg')
page=Path('MiOyster_COI.html').read_text()
assert '@@' not in page and all(v in page for v in fa.values())
wp={r['assay']:(r['exact'],r['wc2'],r['evaluable']) for r in read('results/coverage.tsv') if r['label']=='WP'}
assert [wp[t] for t in names]==[('1499','1874','1881'),('581','1235','1240'),('1776','1876','1882')]
print('PASS: hashes, complete COI, sequence exports, pool, positions, all 726 insert lookups, reports and coverage')
