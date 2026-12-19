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
def main():
    db={}; sets=defaultdict(set)
    for file in sorted(raw.glob('*.json')):
        ids=[]
        for gb in sorted(raw.glob(file.stem+'_*.gb.gz')):
            for r in SeqIO.parse(gzip.open(gb,'rt'),'gb'):
                sets[r.id].add(file.stem); ids.append(r.id)
                if r.id in db and db[r.id].seq.defined and r.seq.defined: assert db[r.id].seq==r.seq
                if r.id not in db or r.seq.defined:db[r.id]=r
        assert Counter(ids)==Counter(json.loads(file.read_text())['idlist'])
    r=SeqIO.read(raw/'NC_007175.2.gb','gb');db[r.id]=r;sets[r.id].add('direct')
    rows=[];seq={}
    def add(a,s,g,layer,original,n,reason,circular,desc,voucher='',locality='',isolate='',taxon='',marker=''):
        assert a not in seq
        seq[a]=s
        rows.append(dict(accession=a,original_name=original,label=n,group=g,layer=layer,reason=reason,
            length=len(s),circular=int(circular),ambiguities=len(re.sub('[ACGT]','',s)),sequence_sha256=sha256(s.encode()).hexdigest(),
            voucher=voucher,locality=locality,isolate=isolate,taxid=taxon,marker_note=marker,description=desc,queries=','.join(sorted(sets[a]))))
    for a,r in sorted(db.items()):
        x=r.annotations;org=x['organism']; n=maps.get(org,org);g=group(n)
        src=next(h.qualifiers for h in r.features if h.type=='source')
        val=lambda key:'|'.join(src.get(key,[]))
        circ=x.get('topology','')=='circular'
        mito=val('organelle')=='mitochondrion'
        has16=any(h.type=='rRNA' and re.search('16S|large subunit|rrnL',' '.join(h.qualifiers.get('product',[])+h.qualifiers.get('gene',[])),re.I) for h in r.features)
        ann=('mitochondrion' if mito else 'organelle_unspecified')+(' + 16S/LSU' if has16 else '')
        note='';q=r.description.lower();c=sets[a]
        if 'Ostreidae' in x['taxonomy']:
            if a in {'AJ553901.1','AJ553902.1'}:layer='quarantine';note='angulata definition vs gigas organism'
            elif 'unverified' in q:layer='quarantine';note='NCBI UNVERIFIED'
            elif 'complete genome' in q and circ and mito:layer='complete'
            elif len(r)>=12000:layer='assembly';note='additional organellar assembly or incomplete mt'
            elif a=='AB971935.1':layer='exclude';note='COI, EMB07 16S is AB971994.1'
            elif has16 and mito:layer='fragment'
            elif has16 and 'large subunit' in q and '28s' not in q:layer='unconfirmed_LSU';note='organelle unspecified, separate sensitivity only'
            else:layer='exclude';note='insufficient mitochondrial 16S annotation'
        else:
            if 'pearl' in c:g='Pinctada'
            elif 'Bivalvia' in x['taxonomy']:g='other_bivalves'
            else:g='marine_genera'
            if 'unverified' in q:layer='quarantine';note='NCBI UNVERIFIED'
            elif 'complete genome' in q and mito and circ:layer='external_complete'
            elif 'refseq' in str(x.get('keywords','')).lower() or len(r)>=12000 or has16:layer='external_other'
            else:layer='exclude';note='insufficient annotation'
        tax=next((v[6:] for v in src.get('db_xref',[]) if v.startswith('taxon:')),'')
        add(a,str(r.seq).upper(),g,layer,org,n,note,circ,r.description,val('specimen_voucher'),val('geo_loc_name') or val('country'),val('isolate'),tax,ann)
    previous={r.id:str(r.seq).upper() for r in SeqIO.parse('data/marine_background.fa','fasta')}
    for row in csv.DictReader(open('data/marine_background.csv')):
        a=row['accession'];s=previous.pop(a);n=row['species'];sets[a].add('MiPhyllo')
        if a in seq:
            next(r for r in rows if r['accession']==a)['queries']+=',MiPhyllo'
            continue
        add(a,s,row['group'],'exclude' if row['family']=='Ostreidae' else 'MiPhyllo',n,n,'legacy Ostreidae excluded' if row['family']=='Ostreidae' else '',False,row['family'],marker='legacy 16S fragment')
    assert not previous
    rows.sort(key=lambda r:(not r['accession'].startswith('NC_'),r['accession']))
    reps={};panel=[]
    for r in rows:
        a=r['accession'];k=(r['layer'],r['label'],r['sequence_sha256'])
        r['representative']=reps.setdefault(k,a)
        if r['layer']!='exclude':panel.append(dict(accession=a,sequence=seq[a],circular=r['circular']))
    table('data/manifest.tsv',rows); table('data/panel.tsv',panel)
    print(len(panel),Counter(r['layer'] for r in rows))
    print(Counter((r['layer'],r['group']) for r in rows if r['accession']==r['representative'] and r['layer'] in ['complete','fragment','external_complete','assembly']))
if __name__=='__main__':main()
