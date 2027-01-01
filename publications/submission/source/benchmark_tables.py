"""Summarise completed GB275 scans. Count a record once per pair and rule."""
from mioyster_data import read,write,out,Path,Counter,defaultdict
import csv,sys,gzip,re,io
tmp=Path(sys.argv[1])
tests={r['assay']:r for r in read(out/'S23_benchmark_primers.tsv')}
models=['exact','wc1','wc2','gt2','wc2_free']
target=set('gigas angulata nippona belcheri ariakensis sikamea saidii hongkongensis bilineata dianbaiensis tulipa virginica mangle rhizophorae corteziensis gryphoides madrasensis brasiliana iredalei'.split())
groups=['target','other_or_unresolved_focal','Talonostrea','other_Ostreidae','outside_Ostreidae','family_unresolved']
def tax(h):
    parts=re.split(r',[pcofgs]:',h.strip(';').split(';tax=')[1])
    assert len(parts)==7,h
    fam,g,s=[x.rsplit('_',1)[0] for x in parts[-3:]]
    if g in ('Crassostrea','Magallana'):
        group='target' if len(s.split())==2 and s.split()[-1] in target else groups[1]
    elif g=='Talonostrea':group=g
    elif fam=='Ostreidae':group=groups[3]
    elif fam.startswith('family_'):group=groups[5]
    else:group=groups[4]
    return group,fam,s
def flags(r):
    return sum((r[k]=='1')<<j for j,k in enumerate(models))
def values(x):
    return [int(bool(x&(1<<j))) for j in range(len(models))]
def scan(d):
    products=defaultdict(int)
    ins=defaultdict(set)
    for part in ['main','diagnostic']:
        if d.parent.name=='16S' and part=='diagnostic':continue
        for r in read(d/(part+'.tsv')):
            code=flags(r)
            if not code: continue
            a,i=r['assay'],r['accession']
            assert tests[a]['panel']==part
            assert 70<=int(r['length'])<=(450 if part=='main' else 600)
            products[a,i]|=code
            if code&4:ins[a,i].add(r['insert'])
    return products,ins
genomes={r['accession']:r for r in read(out/'S21_mitogenomes.tsv')}
core,ci=scan(tmp/'complete')
data=[];summary=[];labels=[];stats=Counter()
for a in tests:
    for i,r in genomes.items():
        v=values(core[a,i])
        if tests[a]['source']=='MiOyster':
            assert ['exact','WC1','WC2'][v.index(1)]==r[a+'_state']
            assert ci[a,i]=={r[a+'_insert']}
        data.append(dict(assay=a,accession=i,label=r['label'],**dict(zip(models,v))))
        for k,b in zip(models,v):stats[a,'core',k]+=b
write(out/'S26_complete.tsv',data)
counts=Counter();inserts=defaultdict(lambda:defaultdict(set)); targets=[];families=Counter()
old={r['design']:r for r in read(out/'S1_assays.tsv')}
old_targets={(r['design'],r['midori_id']):r['state'] for r in read(out/'S3_target_records.tsv')}
raw=open(out/'S27_matches.tsv.gz','wb')
zf=io.TextIOWrapper(gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,compresslevel=5),encoding='utf-8')
print('assay','midori_id','group','family','label',*models,sep='\t',file=zf)
for marker,size in [('16S',475603),('COI',3240715)]:
    wd=tmp/marker
    assays=[a for a,r in tests.items() if r['marker']==marker]
    it=open(wd/'headers')
    seen=set()
    for j in range((size+99999)//100000):
        d=wd/f'{j:03d}'
        matched,ins=scan(d)
        ids={i for a,i in matched}
        names={}
        for n in range(1+j*100000,min(size,(j+1)*100000)+1):
            h=next(it).strip()
            i=str(n)
            if i not in ids and 'f:Ostreidae_' not in h:continue
            g,f,s=tax(h)
            loc=h.split(';')[0]
            names[i]=loc,g,f,s
            if g=='target':
                assert loc not in seen
                seen.add(loc)
                for a in assays:
                    v=values(matched.get((a,i),0))
                    if a in old:
                        assert v[:3]==dict(exact=[1,1,1],WC1=[0,1,1],WC2=[0,0,1],miss=[0,0,0],unknown=[0,0,0])[old_targets[a,loc]]
                    targets.append(dict(assay=a,midori_id=loc,label=s,**dict(zip(models,v)),insert=';'.join(sorted(ins.get((a,i),()))) or 'NA'))
                    counts[a,s,'records']+=1
                    for k,b in zip(models,v):counts[a,s,k]+=b
                    if v[2]:
                        for z in ins[a,i]:inserts[a][z].add(s)
        for (a,i),code in matched.items():
            loc,g,f,s=names[i]
            v=values(code)
            print(a,loc,g,f,s,*v,sep='\t',file=zf)
            for k,b in zip(models,v):
                stats[a,g,k]+=b
                if g in groups[2:5]:stats[a,'bg',k]+=b
            if v[2]:families[a,g,f]+=1
        print(marker,j,len(matched),flush=True)
    assert next(it,None) is None
    assert len(seen)==(309 if marker=='16S' else 2388)
    for a in assays:
        r=tests[a]
        row=dict(assay=a,marker=marker,panel=r['panel'],records=len(seen),**{g+'_'+k:stats[a,g,k] for g in ['target','bg','core'] for k in models})
        row.update({g:stats[a,g,'wc2'] for g in groups[1:]})
        sets=list(inserts[a].values())
        row.update(matched_labels=len(set().union(*sets)),unique_inserts=len(sets),shared_inserts=sum(len(t)>1 for t in sets),gigas_angulata=sum({'Magallana gigas','Magallana angulata'}<=t for t in sets))
        if a in old:
            for g,prev in [('target','target'),('bg','background')]:
                for k,field in zip(models,['exact','WC1','WC2','GT2','WC2_free']):
                    if prev+'_'+field in old[a]:assert row[g+'_'+k]==int(old[a][prev+'_'+field]),(a,k)
        summary.append(row)
        for lab in sorted({s for b,s,k in counts if b==a}):
            labels.append(dict(assay=a,label=lab,**{k:counts[a,lab,k] for k in ['records']+models}))
zf.close();raw.close()
write(out/'S24_benchmark.tsv',summary)
write(out/'S25_targets.tsv',targets)
write(out/'S28_benchmark_labels.tsv',labels)
write(out/'S29_benchmark_families.tsv',(dict(assay=a,group=g,family=f,wc2=n) for (a,g,f),n in sorted(families.items())))
print('MiOyster counts and insert checks passed.')
