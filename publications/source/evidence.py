"""Reproduce paper statistics and homologous binding-site evidence from the frozen MiOyster outputs."""
from pathlib import Path
from collections import Counter,defaultdict
import csv, gzip, json, itertools, statistics
base=Path(__file__).resolve().parents[2]
pub=base/'publications'
coi='markers/COI/'
def read(path):
    with (gzip.open(base/path,'rt') if path.endswith('.gz') else open(base/path)) as f:
        yield from csv.DictReader(f,delimiter=',' if path.endswith('.csv') else '\t')
def rc(s):return s.translate(str.maketrans('ACTG','TGAC'))[::-1]
codes=dict(A='A',G='G',C='C',T='T',W='AT',K='GT',R='AG',Y='CT',B='CGT')
def mm(p,t):
    assert len(p)==len(t)
    return [i for i,(u,v) in enumerate(zip(p,t),1) if v not in codes[u]]
def alias(t):return t.replace('MiOyster-','').replace('16S-','16S ').replace('COI-','COI ')
order=['MiOyster-'+x for x in ('16S-S','16S-SD','16S-XS','16S-XSD','COI-SD','COI-LD','COI-SD-Mix')]
mix=order[-1]
labels=[r['label'] for r in read(coi+'results/consensus.tsv')]+['Crassostrea mangle']
extra=['NC_018763.1','NC_077458.1','NC_056354.1','NC_036483.1','NC_016180.1']
meta={b:{r['accession']:r for r in read(b+'data/manifest.tsv')} for b in ('',coi)}
proj={(r['accession'],r['window']):r for r in read('results/site_projection.tsv') if r['status']=='mapped'}
align={r['accession']:r['aligned'] for r in read(coi+'data/projected.tsv') if float(r['identity'])>=.66}
mapid={r['trial']:r['assay'] for r in read(coi+'sequences/selection.tsv')}
pairs={r['assay']:r for b in ('',coi) for r in read(b+'sequences/primer_pairs.csv')}
combos=list(read(coi+'sequences/pool_pairs.tsv'))
for r in combos:pairs[r['assay']]=dict(F_5to3=r['F'],R_5to3=r['R'],KJ855241_1_F5=r['x'],R5=r['y'],bp=r['length'])
def sites(k,a):
    p=pairs[k]
    if '16S' in k:
        z=proj.get((a,'XS' if '-XS' in k else 'S'))
        return (z['F_site'],z['R_site']) if z else None
    x=int(p['KJ855241_1_F5'])-1;y=int(p['R5'])
    z=align.get(a,'')[x:y]
    if len(z)!=y-x or set(z)-set('ACGT'):return None
    return z[:len(p['F_5to3'])],rc(z[-len(p['R_5to3']):])
def reps(k):
    b='' if '16S' in k else coi
    def best(n):
        a=[({'complete':0,'assembly':1,'fragment':2}[r['layer']],not x.startswith('NC_'),-int(r['length']),x) for x,r in meta[b].items() if r['layer'] in ('complete','assembly','fragment') and r['label']==n and x==r['representative'] and sites(k,x)]
        return min(a)[-1] if a else None
    return [(s,best(s)) for s in labels]+[(meta[b][a]['label'],a) for a in extra]
def panel(k):
    data=[]
    for s,a in reps(k):
        z=sites(k,a) if a else None
        r=dict(label=s,accession=a)
        if z:
            f,u=z
            x,y=[mm(pairs[k][d+'_5to3'],t) for d,t in zip('FR',z)]
            terminal=any(q and max(q)>len(t)-3 for q,t in zip([x,y],z))
            v='Exact' if not x+y else 'WC2' if not terminal and max(len(x),len(y))<=2 else 'Fail'
            r.update(F=f,R=u,F_diff=x,R_diff=y,status=v)
        data.append(r)
    return data
panels={k:panel(k) for k in pairs}
for k,v in panels.items():
    if k.startswith('mix') and k!='mix11':continue
    print(k,'unavailable:',[(z['label'],z['accession']) for z in v if not z.get('F')])
species={};comparisons={};lib={};thermo={}
for b in ('',coi):
    for r in read(b+'results/species.tsv'):
        if r['assay'] in order and r['label'] in labels and r.get('layer','combined')=='combined':
            species[r['assay'],r['label']]=[int(r[x]) for x in ['exact','wc1','wc2','evaluable' if b else 'evaluable_or_positive','unknown']]
    for r in read(b+'results/comparison.tsv'):comparisons[r['assay'],r['layer'],r['group']]=r
    for r in read(b+'results/thermodynamics.tsv'):
        if r['condition']=='brief':thermo[mapid.get(r['assay'],r['assay'])]=r
    for r in read(b+'results/insert_labels.tsv'):lib.setdefault(r['assay'],[]).append(r)
def stat(k,layer,group):return comparisons[k,layer,group]
def short(n):
    return n.split()[0][0]+'. '+' '.join(n.split()[1:])
shared={};wp={}
for k in order:
    ins=lib[k]
    shared[k]=[len(ins),sum(int(r['n_labels'])>1 for r in ins),sum(all(n in r['labels'].split('|') for n in ('Magallana angulata','Magallana gigas')) for r in ins)]
    z=[species[k,l] for l in labels[:10]]
    wp[k]=[sum(q[i] for q in z) for i in range(5)]+[statistics.mean(q[0]/q[3] for q in z)]
dist={}
for k in order:
    b=coi if 'COI' in k else ''
    bylab=defaultdict(dict)
    for r in read(b+'results/insert_accessions.tsv'):
        a=r['accession']
        if r['assay']==k and r['layer']=='complete' and a==meta[b][a]['representative']:
            bylab[r['analysis_label']][a]=r['insert']
    diff=Counter()
    for a,b2 in itertools.product(bylab['Magallana gigas'].values(),bylab['Magallana angulata'].values()):
        assert len(a)==len(b2)
        diff[sum(x!=y for x,y in zip(a,b2))]+=1
    assert sum(diff.values())==48
    dist[k]=dict(sorted(diff.items()))
if __name__=='__main__':
    print('WP',wp,'dist',dist)
    hits=defaultdict(dict)
    for b in ('',coi):
        keep={r['accession'] for v in panels.values() for r in v}
        for r in read(b+'results/products.tsv'+('.gz' if b else '')):
            a=r['accession'];k=mapid.get(r['assay'],r['assay'])
            if k in pairs and a in keep and r['wc2']=='1':
                hits[k][a]=('Exact' if r['exact']=='1' else 'WC2',r['F_template'],r['R_template'])
    for k,rr in panels.items():
        for r in rr:
            if 'status' not in r:continue
            h=hits[k].get(r['accession'])
            assert (h==(r['status'],r['F'],r['R']) if h else r['status']=='Fail'),(k,r,h)
    print('Validated all plotted WC2 classifications and positive templates')
    doc={'source_commit':'f0c10b8cb9f01b9a66326399dbf5714424069fc4','positions':'1-based in primer orientation','pairs':{k:dict(F=pairs[k]['F_5to3'],R=pairs[k]['R_5to3'],rows=v) for k,v in panels.items()},'distance_counts':dist,'species_columns':['exact','wc1','wc2','evaluable','unknown'],'species':{k:{n:species[k,n] for n in labels} for k in order}}
    (pub/'figure_data.json').write_text(json.dumps(doc,indent=2)+'\n')
