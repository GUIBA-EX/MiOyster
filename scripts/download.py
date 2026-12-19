"""Fresh NCBI download into a NEW directory. No overwrite of a frozen run."""
from pathlib import Path
import sys, hashlib, time, json, requests, datetime, gzip
from Bio import SeqIO
from io import StringIO
from collections import Counter
out=Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
terms={
 "supplement":" OR ".join(x+"[Accession]" for x in "NC_007175 CM173136 CM046786 CM063324 AB971994 LM993886 JF496758 AY247381 AY247336 AY247363 AY247339 KX713252 AY247343 FJ768516 AB748915 AY247380 AY247387 AY247297 AY247386 LC111218 LC111260".split()),
 "guangdong":" OR ".join(x+"[Accession]" for x in [*['PQ45955'+str(i) for i in range(2,10)],'NC_027724','NC_030533','ON649706','NC_036478','LM993883','MT298863','AY247391','LC155015','KC847121','JX899654','KC847133','AB971935','AJ553901']),
 "complete":'Ostreidae[Organism] AND (mitochondrion[Title] OR mitochondrial[Title] OR mitochondrion[filter]) AND 12000:60000[SLEN]',
 "partial":'Ostreidae[Organism] AND (16S[Title] OR rrnL[Title] OR "large subunit ribosomal RNA"[Title]) AND 100:11999[SLEN]',
 "bivalve":'Bivalvia[Organism] AND mitochondrion[filter] AND refseq[filter] AND 12000:60000[SLEN] NOT Ostreidae[Organism]',
 "pearl":'Pinctada[Organism] AND (16S[Title] OR rrnL[Title] OR mitochondrion[Title]) AND 200:60000[SLEN]',
 "marine":'('+' OR '.join(x+'[Organism]' for x in 'Aurelia Acropora Actinia Mytilus Echinometra Patiria Strongylocentrotus Holothuria Palaemon Penaeus Portunus Capitella Perinereis Megabalanus Haliotis Octopus Loligo Scomber Oncorhynchus Acanthopagrus Engraulis Sardinops Lateolabrax Chelonia Delphinus Zostera Ulva Laminaria Pyropia Skeletonema Symbiodinium'.split())+') AND mitochondrion[filter] AND refseq[filter] AND 12000:200000[SLEN]'
}
s=requests.Session()
def get(endpoint,**params):
    for i in range(6):
        time.sleep(.42+2**i-1)
        try:
            r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+endpoint+'.fcgi',params=dict(db='nuccore',tool='MiOyster16S',**params),timeout=70)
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
    n=100 if name=='partial' else 35
    for i in range(0,len(ids),n):
        path2=out/('%s_%05d.gb.gz'%(name,i))
        batch=ids[i:i+n]
        if path2.exists():raw=gzip.decompress(path2.read_bytes())
        else:raw=get('efetch',id=','.join(batch),rettype='gbwithparts' if name=='supplement' else 'gb',retmode='text')
        assert Counter(r.id for r in SeqIO.parse(StringIO(raw.decode()),'genbank'))==Counter(batch)
        if not path2.exists():path2.write_bytes(gzip.compress(raw,mtime=0))
        print(name,i+len(batch),len(raw),flush=True)
if len(sys.argv)==2 and not (out/'NC_007175.2.gb').exists():
    (out/'NC_007175.2.gb').write_bytes(get("efetch",id='NC_007175.2',rettype='gbwithparts',retmode='text'))
