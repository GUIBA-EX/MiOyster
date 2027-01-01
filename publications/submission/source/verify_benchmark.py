"""Independent table checks from the distributed record files. No raw library required."""
from mioyster_data import read,out,Counter,defaultdict
stats={r['assay']:r for r in read(out/'S24_benchmark.tsv')}
definitions={r['assay']:r for r in read(out/'S23_benchmark_primers.tsv')}
assert set(definitions)==set(stats) and len(stats)==17
models=['exact','wc1','wc2','gt2','wc2_free']
counts=Counter()
seen=set()
fams=Counter()
targets={}
for r in read(out/'S27_matches.tsv.gz'):
    a=r['assay']
    key=(a,r['midori_id'])
    assert key not in seen
    seen.add(key)
    g=r['group']
    if g=='target':targets[key]=[r[k] for k in models]
    if r['wc2']=='1':fams[a,g,r['family']]+=1
    for k in models:
        if r[k]=='1':
            counts[a,g,k]+=1
            if g in ('Talonostrea','other_Ostreidae','outside_Ostreidae'):counts[a,'bg',k]+=1
    assert r['exact']<=r['wc1']<=r['wc2']<=min(r['gt2'],r['wc2_free'])
assert fams=={(r['assay'],r['group'],r['family']):int(r['wc2']) for r in read(out/'S29_benchmark_families.tsv')}
core=Counter()
for r in read(out/'S26_complete.tsv'):
    a=r['assay']
    core[a]+=1
    for k in models:counts[a,'core',k]+=int(r[k])
labels=defaultdict(Counter)
inserts=defaultdict(lambda:defaultdict(set))
typed=defaultdict(dict)
for r in read(out/'S25_targets.tsv'):
    a,i=r['assay'],r['midori_id']
    assert i not in typed[a]
    typed[a][i]=r['wc2']
    assert targets.get((a,i),['0']*5)==[r[k] for k in models]
    z=labels[a,r['label']]
    z['records']+=1
    for k in models:z[k]+=int(r[k])
    if r['wc2']=='1':
        for u in r['insert'].split(';'):inserts[a][u].add(r['label'])
for r in read(out/'S28_benchmark_labels.tsv'):
    z=labels.pop((r['assay'],r['label']))
    for k in ['records']+models:assert z[k]==int(r[k])
assert not labels
for a,r in stats.items():
    assert core[a]==43
    assert len(typed[a])==int(r['records'])==(309 if r['marker']=='16S' else 2388)
    assert len(inserts[a])==int(r['unique_inserts'])
    assert sum(len(t)>1 for t in inserts[a].values())==int(r['shared_inserts'])
    assert len(set().union(*inserts[a].values()))==int(r['matched_labels'])
    for g in ['core','target','bg']:
        for k in models:assert counts[a,g,k]==int(r[g+'_'+k]),(a,g,k)
mapped=defaultdict(dict)
shared=defaultdict(Counter)
for r in read(out/'S30_oyster_windows.tsv'):
    a,i=r['assay'],r['midori_id']
    mapped[r['marker'],i][a]=int(r['mapped'])
    assert typed[a][i]==r['wc2']
    if int(r['common']):
        shared[a]['n']+=1
        for k in models[:3]:shared[a][k]+=int(r[k])
for r in read(out/'S30_oyster_windows.tsv'):
    z=mapped[r['marker'],r['midori_id']]
    assert len(z)==4 and min(z.values())==int(r['common'])
assert [(d['n'],d['exact'],d['wc1'],d['wc2']) for d in shared.values()]==[(248,173,248,248),(248,246,248,248),(248,247,247,247),(248,177,242,242),(57,26,47,57),(57,13,40,57),(57,0,0,19),(57,0,1,1)]
print('Verified',len(seen),'unique record–pair matches across five rules, 43 mitogenomes, all labels, families and shared windows.')
