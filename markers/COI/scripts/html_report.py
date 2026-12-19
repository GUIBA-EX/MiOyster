"""Render the frozen data as a portable Chinese reference and lookup page."""
from pathlib import Path
import csv,json
def read(path,sep='\t'):
    with open(path) as f:return list(csv.DictReader(f,delimiter=sep))
P=read('sequences/primer_pairs.csv',',')
S=[p['assay'] for p in P]+['MiOyster-COI-SD-Mix']
A=[S[2],*S[:2]]+[r['assay'] for r in read('sequences/controls.tsv')]
C={(r['assay'],r['layer'],r['group']):r for r in read('results/comparison.tsv')}
template=Path('docs/layout.html').read_text()
def line(side,s):
    pretty=''.join('<mark>'+c+'</mark>' if c not in 'ACGT' else c for c in s)
    return '<div class="seq"><b>'+side+'</b><code>'+pretty+'</code><button class="copy" data-s="'+s+'">复制</button></div>'
cards=''
for p,title in zip(P,['印太单对短版','跨洋补充窗口']):
    cards+='<article><div class="label">'+title+'</div><h3>'+p['assay']+'<span>'+p['bp']+' / '+p['insert_bp']+' bp</span></h3>'
    for side in 'FR':cards+=line(side,p[side+'_5to3'])
    cards+='<small>F / R 简并度　'+p['degeneracy_F']+' / '+p['degeneracy_R']+'<br>Tm　'+p['F_Tm']+' / '+p['R_Tm']+' °C</small></article>'
pool=''
for side in 'FR':
    pool+='<article><div class="label">'+('前向组' if side=='F' else '反向组')+'</div>'
    for r in read('sequences/pool.tsv'):
        if r['side']==side: pool+=line(r['oligo'].split('_')[-1],r['sequence_5to3'])
    pool+='</article>'
rows=''
for t in A:
    rows+='<tr><th>'+t+'</th>'
    for l,g,m in [('complete','WP','exact'),('complete','WP','wc2'),('complete','Atlantic','wc2'),('complete','other_oysters','wc2'),('fragment','other_oysters','wc2'),('fragment','Talonostrea','wc2'),('external_complete','ALL','wc2')]:
        r=C[t,l,g];rows+='<td>'+r[m]+' / '+r['n']+'</td>'
    rows+='</tr>'
def dump(k):
    return json.dumps(k,ensure_ascii=False).replace('<','\\u003c')
for k,v in dict(IDMAP=json.dumps(Path('sequences/id_map.csv').read_text()),CARDS=cards,POOL=pool,ROWS=rows,FIG=Path('figures/amplicon_regions.svg').read_text(),BINDING=Path('figures/base_matching.svg').read_text(),SPECIES=dump(read('results/species.tsv')),ASV=dump(read('results/insert_labels.tsv')),NAMES=dump(A[:3]),FASTA=dump(Path('sequences/primers.fasta').read_text()),OLIGOS=dump(Path('sequences/oligos.csv').read_text()),POOLCSV=dump(Path('sequences/pool_unique.csv').read_text()),IUPAC=dump(Path('sequences/pool_oligos.csv').read_text())).items():
    template=template.replace('@@'+k+'@@',v)
assert '@@' not in template
Path('MiOyster_COI.html').write_text(template)
