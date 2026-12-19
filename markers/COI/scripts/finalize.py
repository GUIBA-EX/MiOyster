"""Summarize the unaligned paired scans. Design projections are used only for denominators."""
from assess import *
from Bio.Data.IUPACData import ambiguous_dna_values as bases
from itertools import product,combinations
from functools import reduce
from math import prod
mix='MiOyster-COI-SD-Mix'
sel=list(read('sequences/selection.tsv'))
ref={r['assay']:r for f in ('results/ranked.tsv','sequences/refined.tsv','sequences/pool_pairs.tsv') for r in read(f)}
thermo={r['assay']:r for r in read('results/thermodynamics.tsv') if r['condition']=='brief'}
mapping={r['trial']:r['assay'] for r in sel}
mapping.update({r['assay']:mix for r in read('sequences/pool_pairs.tsv')})
mapping.update({r['assay']:r['assay'] for r in read('sequences/controls.tsv')})
names=[r['assay'] for r in sel]+[mix]
models='exact wc1 wc2 gt2 wc2_free wc3_free gt2_free'.split()
def savecsv(p,rows):
 with open(p,'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def span(nums):
 n=sorted(set(int(i) for i in nums))
 return '' if not n else str(n[0]) if len(n)==1 else '%d–%d'%(n[0],n[-1])
oligos=[];pairs=[];concrete=defaultdict(list)
def oligo(name,side,s):
    alleles=sorted(''.join(seq) for seq in product(*(bases[b] for b in s)))
    for v in alleles:concrete[name,side[0],v].append(side)
    oligos.append(dict(oligo=name+'_'+side,sequence_5to3=s,length=len(s),variants=len(alleles),used_in=name,tail='none'))
for q in sel:
    t=q['trial'];d=ref[t];f=d['F'];r=d['R'];x=int(d['x']);y=int(d['y']);z=thermo[t]
    for side in 'FR':oligo(q['assay'],side,d[side])
    pairs.append(dict(assay=q['assay'],trial=t,F_id=q['assay']+'_F',R_id=q['assay']+'_R',F_5to3=f,R_5to3=r,bp=y-x+1,insert_bp=y-x+1-len(f)-len(r),degeneracy_F=z['F_deg'],degeneracy_R=z['R_deg'],F_Tm=z['F_min']+'–'+z['F_max'],R_Tm=z['R_min']+'–'+z['R_max'],max_delta_Tm=z['max_difference'],KJ855241_1_F5=x,F3=x+len(f)-1,R5=y,R3=y-len(r)+1))
for r in read('sequences/pool.tsv'):oligo(mix,r['oligo'].split('_')[-1],r['sequence_5to3'])
savecsv('sequences/primer_pairs.csv',pairs)
for k,ol in [('oligos',oligos[:4]),('pool_oligos',oligos[4:])]:
    savecsv('sequences/'+k+'.csv',ol)
    Path('sequences/'+('primers' if k=='oligos' else 'pool')+'.fasta').write_text(''.join('>'+r['oligo']+'\n'+r['sequence_5to3']+'\n' for r in ol))
con=[dict(assay=t,side=s,sequence_5to3=v,source='|'.join(ls)) for (t,s,v),ls in sorted(concrete.items())]
table('sequences/concrete_variants.tsv',con)
unique=[];counter=Counter()
for row in con:
    if row['assay']!=mix:continue
    side=row['side'];counter[side]+=1
    unique.append(dict(oligo=f"{mix}_{side}v{counter[side]:02d}",sequence_5to3=row['sequence_5to3'],source=row['source']))
savecsv('sequences/pool_unique.csv',unique)
good=['complete','fragment','assembly']
library=defaultdict(lambda:defaultdict(set));idx=defaultdict(lambda:defaultdict(set));bp=defaultdict(lambda:defaultdict(set))
hits=defaultdict(lambda:defaultdict(set));edges=defaultdict(set)
sources=defaultdict(set)
for r in read('results/products.tsv.gz'):
    tid=r['assay']
    if tid not in mapping:continue
    t=mapping[tid];a=r['accession'];m=M[a]
    for k in models:
        if r[k]=='1':hits[t][k].add(a)
    if t not in names or r['wc2']!='1' or m['layer']=='audit':continue
    if m['circular']=='1' or min(int(r['f5']),int(r['r5']))>5 and max(int(r['f5']),int(r['r5']))<=int(m['length'])-5:edges[t].add(a)
    s=r['insert'];library[t][s].add(a);idx[t][a].add(s);bp[t][a].add(int(r['length']));sources[t,s,a].add(tid)
out=[];acc=[];dist=[];linked=[];compare=[];species=[];cov=[];sus=[];common=[]
labels=[r['label'] for r in read('results/consensus.tsv')]+['Crassostrea mangle']
tak=subset(good,targets);w=subset(good,['WP']);core=subset(['complete'],['WP','Atlantic'])
links={r['accession']:r['insert'] for r in read('data/linked16S.tsv') if r['layer']=='complete'}
def counts(t,l):return {k:len(l&hits[t][k]) for k in models}
def getID(s):return sha256(s.encode()).hexdigest()[:16]
for t in dict.fromkeys(mapping.values()):
 layers=[('complete',g,subset(['complete'],groups)) for g,groups in [('WP',['WP']),('Atlantic',['Atlantic']),('core',['WP','Atlantic']),('other_oysters',['other_oysters']),('Talonostrea',['Talonostrea']),('DB1',['DB1'])]]
 layers+=[('fragment',g,subset(['fragment'],[g])) for g in ['WP','Atlantic','extension','other_oysters','Talonostrea','DB1','other_named','unresolved']]
 layers+=[(f,'ALL',subset([f],[])) for f in ['external_complete','MiCucumber','external_fragment','audit']]
 layers+=[('regional','Guangdong',gd)]
 for layer,g,l in layers:
    compare.append(dict(assay=t,layer=layer,group=g,n=len(l),**counts(t,l)))
table('results/comparison.tsv',compare)
evaluated={}
for t in names:
    ismix=t==mix
    z=[r for r in pairs if r['assay']==t] if not ismix else []
    x,y=(331,499) if ismix else (z[0]['KJ855241_1_F5'],z[0]['R5'])
    def ok(a):
        return M[a]['layer']=='complete' or a in pro and set(pro[a][x-1:y])<=set('ACGT')
    ev={a for a in tak if ok(a)} | (tak&hits[t]['wc2'])
    evaluated[t]=ev
    for a in sorted(tak|gd|{'NC_018763.1','AB971935.1','NC_056354.1'}):
        r=M[a];rep=r['representative'];e=ok(rep) or a in hits[t]['wc2']
        sus.append(dict(assay=t,accession=a,label=r['label'],layer=r['layer'],group=r['group'],representative=rep,reference_span=int(ok(rep)),wc_evaluable=int(e),status='exact' if a in hits[t]['exact'] else 'WC1' if a in hits[t]['wc1'] else 'WC2' if a in hits[t]['wc2'] else 'no_WC2' if e else 'unknown',**counts(t,{a}),bp=span(bp[t][a])))
    for key,ids in [('WP',w),('Atlantic',subset(good,['Atlantic'])),('core',subset(good,['WP','Atlantic'])),('extension',subset(good,['extension'])),('all',tak)]+[(lab,{a for a in tak if M[a]['label']==lab}) for lab in labels]:
        usable=ids&ev;pos=ids&hits[t]['wc2'];allin={s for a in pos for s in idx[t][a]}
        pick=min(usable,key=lambda a:(a not in hits[t]['exact'],a not in pos,M[a]['layer']!='complete',not a.startswith('NC_'),a),default='')
        row=dict(assay=t,label=key,group=group(key) if key in labels else key,n=len(ids),evaluable=len(usable),unknown=len(ids-ev),exact=len(ids&hits[t]['exact']),wc1=len(ids&hits[t]['wc1']),wc2=len(pos),wc2_with_5nt_flanks=len(pos&edges[t]),bp=span(l for a in pos for l in bp[t][a]),unique_inserts=len(allin),representative=pick)
        (species if key in labels else cov).append(row)
    fa=[]
    for s,aa in sorted(library[t].items()):
        labs=sorted({M[a]['label'] for a in aa});nms=sorted(set(labs)&set(labels));id=getID(s)
        out.append(dict(assay=t,id=id,insert=s,n_labels=len(labs),n_targets=len(nms),labels='|'.join(labs),accessions='|'.join(sorted(aa))))
        fa.append('>'+t+'_'+id+' '+'|'.join(labs)+'\n'+s+'\n')
        for a in sorted(aa):
            m=M[a]
            acc.append(dict(assay=t,id=id,accession=a,original_name=m['original_name'],analysis_label=m['label'],group=m['group'],layer=m['layer'],voucher=m['voucher'],isolate=m['isolate'],locality=m['locality'],exact=int(a in hits[t]['exact']),bp=span(bp[t][a]),insert=s,trial='|'.join(sorted(sources[t,s,a]))))
    Path('sequences/'+t+'_inserts.fasta').write_text(''.join(fa))
    assert core<=set(links) and all(len(idx[t][a])==1 for a in core&hits[t]['wc2'])
    for a in sorted(core):
        linked.append(dict(assay=t,accession=a,label=M[a]['label'],COI_exact=int(a in hits[t]['exact']),COI_wc2=int(a in hits[t]['wc2']),COI_insert='|'.join(idx[t][a]),MiOyster_SD_16S_insert=links[a]))
    for i,j in combinations(sorted({M[a]['label'] for a in core}),2):
        a1=[a for a in sorted(core) if M[a]['label']==i and idx[t][a]];a2=[a for a in sorted(core) if M[a]['label']==j and idx[t][a]]
        d=[];d16=[]
        for a,b in product(a1,a2):
            u=next(iter(idx[t][a]));v=next(iter(idx[t][b]))
            if len(u)==len(v):d.append(sum(c!=e for c,e in zip(u,v)))
            if len(links[a])==len(links[b]):d16.append(sum(c!=e for c,e in zip(links[a],links[b])))
        dist.append(dict(assay=t,label1=i,label2=j,paired=len(a1)*len(a2),COI_same_length=len(d),COI_Hamming=span(d),COI_zero=d.count(0),SD16S_same_length=len(d16),SD16S_Hamming=span(d16),SD16S_zero=d16.count(0)))
for i,j in combinations(names,2):
 for g,l in [('WP',w),('all',tak)]:
    ev=evaluated[i]&evaluated[j]&l
    for k in ('exact','wc1','wc2'):
        u=hits[i][k]&ev;v=hits[j][k]&ev
        common.append(dict(assay1=i,assay2=j,group=g,model=k,n=len(ev),both=len(u&v),only1=len(u-v),only2=len(v-u),neither=len(ev-u-v)))
for f,v in [('insert_labels',out),('insert_accessions',acc),('shared_inserts',[r for r in out if r['n_labels']>1]),('paired16S',linked),('distances',dist),('coverage',cov),('species',species),('accessions',sus),('common_panel',common),('regional',[r for r in sus if r['accession'] in gd|{'NC_018763.1','AB971935.1','NC_056354.1'}])]:
 table('results/'+f+'.tsv',v)
print('libraries',Counter(r['assay'] for r in out))
