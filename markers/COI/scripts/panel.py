"""Freeze GenBank accessions and retain the distinction between audit and analysis records."""
from Bio import SeqIO
from collections import Counter,defaultdict
from pathlib import Path
from hashlib import sha256
import gzip,csv,json,re

raw=Path("data/raw")
WP=set("gigas angulata nippona belcheri ariakensis sikamea saidii hongkongensis bilineata dianbaiensis".split())
atl={'tulipa','virginica'}
maps={'Crassostrea madrasensis':'Magallana bilineata','Crassostrea brasiliana':'Crassostrea tulipa','Crassostrea iredalei':'Magallana bilineata'}
def group(n):
    if n.startswith('Talonostrea '):return 'Talonostrea'
    if n=='Crassostrea sp. DB1':return 'DB1'
    if n.split()[0] not in ['Magallana','Crassostrea']:return 'other_oysters'
    if len(n.split())!=2 or '.' in n:return 'unresolved'
    e=n.split()[-1]
    return 'WP' if e in WP else 'Atlantic' if e in atl else 'extension' if e in {'mangle','rhizophorae','corteziensis','gryphoides'} else 'other_named'
def table(p,rows):
    with open(p,'w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
csv.field_size_limit(2000000)
def read(f):
    with (gzip.open(f,'rt') if f.endswith('.gz') else open(f)) as h:yield from csv.DictReader(h,delimiter='\t')
def main():
    meta={r['accession']:r for r in read('data/mt_metadata.tsv')}; seq={r['accession']:r['sequence'] for r in read('data/mt.tsv.gz')}
    for a,r in meta.items():
        assert sha256(seq[a].encode()).hexdigest()==r['sequence_sha256']
        r['marker_note']='whole mitochondrial record';r['queries']='MiOyster mt'
    def add(a,s,n,g,layer,reason,orig,ds,query,annotation='',v='',loc='',iso='',tax=''):
        seq[a]=s
        meta[a]=dict(accession=a,original_name=orig,label=n,group=g,layer=layer,reason=reason,length=len(s),circular='0',ambiguities=len(re.sub('[ACGT]','',s)),sequence_sha256=sha256(s.encode()).hexdigest(),voucher=v,locality=loc,isolate=iso,taxid=tax,marker_note=annotation,description=ds,queries=query)
    for file in sorted(raw.glob('*.json')):
        ids=[]
        for gb in sorted(raw.glob(file.stem+'_*.gb.gz')):
            for r in SeqIO.parse(gzip.open(gb,'rt'),'gb'):
                a=r.id;ids.append(a);s=str(r.seq).upper()
                if a in meta:
                    assert seq[a]==s
                    meta[a]['queries']+=','+file.stem
                    continue
                orig=r.annotations['organism'];n=maps.get(orig,orig);g=group(n) if 'Ostreidae' in r.annotations['taxonomy'] else 'Pinctada'
                src=r.features[0].qualifiers;val=lambda k:'|'.join(src.get(k,[]))
                gene=next((f for f in r.features if f.type=='CDS' and any(re.search('oxidase.* (I|1)$|^COX?[I1]$',v,re.I) for v in f.qualifiers.get('product',[])+f.qualifiers.get('gene',[]))),None)
                reason='';layer='fragment' if g!='Pinctada' else 'external_fragment'
                if not gene or val('organelle')!='mitochondrion':layer='audit';reason='COI CDS or mitochondrial source missing'
                elif 'UNVERIFIED' in r.description.upper():layer='audit';reason='UNVERIFIED'
                elif gene is not None:
                    cd=gene.extract(r.seq)[int(gene.qualifiers.get('codon_start',['1'])[0])-1:]
                    if '*' in str(cd[:len(cd)//3*3].translate(table=5))[:-1]:layer='audit';reason='internal stop under table 5'
                if a=='AY247336.1':layer='exclude';reason='16S only'
                if orig=='Magallana gigas' and 'angulata' in r.description.lower() or orig=='Magallana angulata' and 'gigas' in r.description.lower():layer='audit';reason='conflicting gigas/angulata name'
                add(a,s,n,g,layer,reason,orig,r.description,file.stem,str(gene.location) if gene else '',val('specimen_voucher'),val('geo_loc_name') or val('country'),val('isolate'),val('db_xref').replace('taxon:',''))
        assert Counter(ids)==Counter(json.loads(file.read_text())['idlist'])
    for r in read('data/background.tsv.gz'):
        a=r['accession']
        if a in meta:meta[a]['queries']+=',MiCucumber';continue
        add(a,r['sequence'],r['label'],'marine_COI','MiCucumber','',r['label'],'archived COI',r['source'])
    reps={};panel=[]
    rows=sorted(meta.values(),key=lambda r:(not r['accession'].startswith('NC_'),r['accession']))
    for r in rows:
        a=r['accession'];r['representative']=reps.setdefault((r['label'],r['layer'],r['sequence_sha256']),a)
        if r['layer']!='exclude':panel.append(dict(accession=a,sequence=seq[a],circular=r['circular']))
    table('data/manifest.tsv',rows);table('data/panel.tsv',panel)
    print('panel',len(panel),Counter(r['layer'] for r in rows))
    print('fragment',Counter(r['label'] for r in rows if r['layer']=='fragment' and r['group'] in ['WP','Atlantic','extension','other_named'] and r['representative']==r['accession']))
if __name__=='__main__':main()
