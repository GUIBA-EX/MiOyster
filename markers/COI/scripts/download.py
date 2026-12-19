"""Fresh NCBI download into a NEW directory. No overwrite of a frozen run."""
from pathlib import Path
import sys, hashlib, time, json, requests, datetime, gzip
from Bio import SeqIO
from io import StringIO
from collections import Counter
out=Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
terms={
 "regional":" OR ".join(x+"[Accession]" for x in "PQ452111 PQ455391 PQ455392 AB971935 AY632556 JX899647 KC683511 AY247336".split()),
 "oysters":'Ostreidae[Organism] AND (COI[Title] OR CO1[Title] OR COX1[Title] OR "cytochrome c oxidase subunit I"[Title] OR "cytochrome oxidase subunit I"[Title] OR "cytochrome c oxidase subunit 1"[Title]) AND 140:3000[SLEN]',
 "pearlCOI":'Pinctada[Organism] AND (COI[Title] OR CO1[Title] OR COX1[Title] OR "cytochrome c oxidase subunit I"[Title]) AND 150:3000[SLEN]',
}
s=requests.Session()
def get(endpoint,**params):
    for i in range(6):
        time.sleep(.42+2**i-1)
        try:
            r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+endpoint+'.fcgi',params=dict(db='nuccore',tool='MiOysterCOI',**params),timeout=70)
            r.raise_for_status()
            if endpoint=='esearch': return r.json()['esearchresult']
            records=list(SeqIO.parse(StringIO(r.text),'genbank'))
            if not records or len(records)!=len(params['id'].split(',')):raise ValueError((r.text[:92],len(records),len(params['id'].split(','))))
            return r.content
        except Exception as e: print("retry",i,str(e)[:175],flush=True)
    raise RuntimeError(endpoint)
for name in (sys.argv[2:] or terms):
    term=terms[name];path=out/(name+'.json')
    if not path.exists():
        x=get("esearch",term=term,retmax=100000,retmode='json',idtype='acc')
        assert len(x['idlist'])==int(x['count'])
        path.write_text(json.dumps(dict(time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),term=term,**x),indent=2)+'\n')
    ids=json.loads(path.read_text())['idlist'];print(name,len(ids),flush=True)
    n=125
    for i in range(0,len(ids),n):
        path2=out/('%s_%05d.gb.gz'%(name,i))
        batch=ids[i:i+n]
        if path2.exists():raw=gzip.decompress(path2.read_bytes())
        else:raw=get('efetch',id=','.join(batch),rettype='gbwithparts',retmode='text')
        assert Counter(r.id for r in SeqIO.parse(StringIO(raw.decode()),'genbank'))==Counter(batch)
        if not path2.exists():path2.write_bytes(gzip.compress(raw,mtime=0))
        print(name,i+len(batch),len(raw),flush=True)
