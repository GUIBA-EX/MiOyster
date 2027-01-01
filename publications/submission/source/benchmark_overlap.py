"""Additional checks for the oyster-directed barcode pairs with identifiable windows."""
from assemble import *
from Bio.Align import PairwiseAligner
from Bio.Seq import reverse_complement
import sys
csv.field_size_limit(5000000)
repo,tmp=map(Path,sys.argv[1:3])
tests={r['assay']:r for r in read(out/'S23_benchmark_primers.tsv')}
rows={(r['assay'],r['midori_id']):r for r in read(out/'S25_targets.tsv')}
old={(r['design'],r['midori_id']):r for r in read(out/'S3_target_records.tsv')}
result=[]
for m,refid,offset,end,windows in [
 ('16S','NC_001276.1',17340,17790,{'16S-S':(17547,17694),'16S-SD':(17550,17692),'Gense-Oys':(17420,17565),'Ostreid_16S':(17392,17708)}),
 ('COI','KJ855241.1',1,810,{'COI-SD':(370,512),'COI-LD':(178,461),'COI_oys':(445,800),'COI_sacc':(445,800)})]:
    root=repo if m=='16S' else repo/'markers/COI'
    ref=next(r['sequence'] for r in read(root/'data/panel.tsv') if r['accession']==refid)[offset-1:end]
    aln=PairwiseAligner(mode='local',match_score=2,mismatch_score=-3 if m=='16S' else -2,open_gap_score=-6 if m=='16S' else -9,extend_gap_score=-1 if m=='16S' else -2)
    keys=[i for a,i in rows if a==next(iter(windows))]
    need=set(keys)
    ids={n:h.split(';')[0] for n,h in enumerate(open(tmp/m/'headers'),1) if h.split(';')[0] in need}
    assert len(ids)==len(keys)
    seqs={}
    for j in sorted({(n-1)//100000 for n in ids}):
        for r in read(tmp/m/f'{j:03d}/data/panel.tsv'):
            if int(r['id']) in ids:seqs[ids[int(r['id'])]]=r['sequence']
    local=[]
    for i in keys:
        s=seqs[i];rev=reverse_complement(s)
        if aln.score(ref,rev)>aln.score(ref,s):s=rev
        aligned=aln.align(ref,s)[0]
        ix={int(a)+offset:int(b) for a,b in zip(*aligned.indices) if min(a,b)>=0}
        scores={}
        for a,(x,y) in windows.items():
            p=tests[a]
            if m=='16S':
                bounds=(x,x+len(p['F_5to3'])-1,y-len(p['R_5to3'])+1,y)
                mapped=all(k in ix for k in bounds)
                if mapped:
                    reg=s[ix[x]:ix[y]+1]
                    identity=sum(k in ix and s[ix[k]]==ref[k-offset] for k in range(x,y+1))/max(y-x+1,len(reg))
                    mapped=identity>=.65 and 70<=len(reg)<=450 and set(reg)<=set('ACGT')
            else:mapped=all(k in ix and s[ix[k]] in 'ACGT' for k in range(x,y+1))
            r=rows[a,i]
            if (a,i) in old:
                assert int(old[a,i]['mapped'])==int(mapped),(a,i,old[a,i],mapped)
            scores[a]=dict(marker=m,midori_id=i,label=r['label'],assay=a,mapped=int(mapped),wc2=r['wc2'],exact=r['exact'],wc1=r['wc1'])
        for a,s in scores.items():
            s['common']=int(all(z['mapped'] for z in scores.values()))
            local.append(s)
    for a in windows:
        z=[r for r in local if r['assay']==a]
        print(a,sum(x['mapped'] or int(x['wc2']) for x in z),sum(x['common'] for x in z),*[sum(x['common']*int(x[k]) for x in z) for k in ('exact','wc1','wc2')],flush=True)
    result.extend(local)
write(out/'S30_oyster_windows.tsv',result)
