"""Bundle the tables, binding map, exact-match reference and copy-ready oligos offline."""
from pathlib import Path
from html import escape as esc
import csv,json
def read(path,sep='\t'):
    with open(path) as f:return list(csv.DictReader(f,delimiter=sep))
P=read('sequences/primer_pairs.csv',',')
S=[p['assay'] for p in P]
A=S+['WP16S_v1','Global16S_v1','Gense2021','Dugal2023','Noosa2021','OS16S','MollCOI253','Moll12S150']
C={(r['assay'],r['layer'],r['group']):r for r in read('results/comparison.tsv')}
L=[r for r in read('results/species.tsv') if r['layer']=='combined' and r['assay'] in S and r['group'] in ('WP','Atlantic','extension')]
I=read('results/insert_labels.tsv')
template=Path('docs/layout.html').read_text()
cards=''
for p,title in zip(P,['中国沿岸 · 首选','全球扩展 · 首选','印太短片段 · 普通','印太短片段 · 简并']):
    cards+='<article><div class="label">'+title+'</div><h3>'+p['assay']+'<span>'+p['bp']+' / '+p['insert_bp']+' bp</span></h3>'
    for side in 'FR':
        s=p[side+'_5to3'];pretty=''.join('<mark>'+c+'</mark>' if c in 'KR' else c for c in s)
        cards+='<div class="seq"><b>'+side+'</b><code>'+pretty+'</code><button class="copy" data-s="'+s+'">复制</button></div>'
    cards+='<small>F / R 简并度　'+p['degeneracy_F']+' / '+p['degeneracy_R']+'　　 Tm　'+p['F_Tm']+' / '+p['R_Tm']+' °C</small></article>'
rows=''
for t in A:
    rows+='<tr><th>'+t+'</th>'
    for l,g,m in [('complete','WP','exact'),('complete','core','exact'),('complete','other_oysters','wc2'),('complete','other_oysters','wc2_free'),('external_complete','ALL','wc2'),('external_complete','ALL','gt2'),('regional','Guangdong_8','wc2')]:
        r=C[t,l,g]
        rows+='<td>'+('—' if l=='regional' and t in ['Noosa2021','MollCOI253','Moll12S150'] else r[m]+' / '+r['n'])+'</td>'
    rows+='</tr>'
fig=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 226" role="img" aria-label="Primer binding coordinates on NC_001276.1"><rect width="1000" height="226" fill="#f5f8f7"/><g font-family="Arial,sans-serif" font-size="16" fill="#173349">']
x=lambda q:155+(q-17380)*2.16
for q in range(17400,17701,50):
    fig.append(f'<path d="M{x(q)} 32V206" stroke="#d9e4e2"/><text x="{x(q)}" y="23" text-anchor="middle" fill="#657985" font-size="13">{q:,}</text>')
for j,(name,a,b,c,d) in enumerate([('Gense 2021',17420,17440,17548,17565),('v1 · WP / Global',17545,17562,17689,17705),('S / SD',17546,17566,17689,17707),('XS / XSD',17549,17566,17662,17687)]):
    y=57+43*j
    fig.append(f'<text x="17" y="{y+5}" font-weight="600">{name}</text><rect x="{x(a)}" y="{y-11}" width="{x(d+1)-x(a)}" height="22" fill="#d7e6e4"/><text x="{(x(b)+x(c))/2}" y="{y+5}" text-anchor="middle" font-size="14">{c-b-1} nt</text><text x="975" y="{y+5}" text-anchor="end">{d-a+1} bp</text>')
    for side,start,end,color in [(1,x(a),x(b+1),'#007769'),(-1,x(d+1),x(c),'#af542f')]:
        fig.append(f'<path d="M{start} {y-11} H{end-side*8} L{end} {y} L{end-side*8} {y+11} H{start}Z" fill="{color}"/>')
fig=''.join(fig)+'</g></svg>'
Path('figures/amplicon_regions.svg').write_text(fig)
for k,v in dict(IDMAP=json.dumps(Path('sequences/id_map_16S.csv').read_text()),CARDS=cards,ROWS=rows,FIG=fig,BINDING=Path('figures/base_matching.svg').read_text(),SPECIES=json.dumps(L),ASV=json.dumps(I),FASTA=json.dumps(Path('sequences/primers.fasta').read_text()),OLIGOS=json.dumps(Path('sequences/oligos.csv').read_text())).items():
    template=template.replace('@@'+k+'@@',v)
assert '@@' not in template
Path('MiOyster.html').write_text(template)
