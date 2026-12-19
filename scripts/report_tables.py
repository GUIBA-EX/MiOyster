"""Compare assays, preserving source labels, unknowns, all hits and conflicts."""
import csv,json,itertools,hashlib,statistics,collections
from pathlib import Path
from panel import table
from Bio.Align import PairwiseAligner
csv.field_size_limit(2_000_000)
def read(p):
    with open(p) as f:yield from csv.DictReader(f,delimiter='\t')
def csvout(p,rows):
    with open(p,'w',newline='') as h:
        w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
def rng(nums):
    if not nums:return ''
    return str(min(nums)) if min(nums)==max(nums) else f'{min(nums)}-{max(nums)}'
metrics=['exact','wc1','wc2','gt2','wc2_free','wc3_free','gt2_free']
assays={r['assay']:r for r in read('sequences/assays.tsv')}
kept=['MiOyster-16S-S','MiOyster-16S-SD','MiOyster-16S-XS','MiOyster-16S-XSD']
compare=kept+['WP16S_v1','Global16S_v1','Gense2021','WP16S_v0','Global16S_v0','Dugal2023','Noosa2021','OS16S','MollCOI253','Moll12S150']
wins={**dict.fromkeys(kept[:2],'S'),**dict.fromkeys(kept[2:],'XS'),'WP16S_v1':'v1','Global16S_v1':'v1','Gense2021':'Gense'}
db={r['accession']:r for r in read('data/manifest.tsv') if r['layer']!='exclude'}
sites={(r['accession'],r['window']):r for r in read('results/site_projection.tsv')}
sets=collections.defaultdict(list)
for a,d in db.items():
    if a!=d['representative']:continue
    l,g=d['layer'],d['group']
    sets[l,g].append(a);sets[l,'ALL'].append(a)
    if g in ['WP','Atlantic']:sets[l,'core'].append(a)
sets['regional','Guangdong_8']=['PQ45955'+str(k)+'.1' for k in range(2,10)]
sets['regional','Weizhou_WP_2']=['PV132361.1','PV132372.1']
flags=collections.defaultdict(lambda:collections.defaultdict(set));products=collections.defaultdict(list)
for r in read('results/products.tsv'):
    a,t=r['accession'],r['assay']
    for col in metrics:
        if r[col]=='1': flags[t][col].add(a)
    if t in compare and r['wc2']=='1':products[t,a].append(r)
def stats(t,aa):
    vals={k:len(set(aa)&flags[t][k]) for k in metrics}
    return dict(n=len(aa),**vals)
def info(t,aa):
    z=[p for a in aa for p in products.get((t,a),[])]
    return dict(**stats(t,aa),multiple=sum(len(products.get((t,a),[]))>1 for a in aa),bp=rng([int(p['length']) for p in z]),insert_bp=rng([len(p['insert']) for p in z]),unique_inserts=len({p['insert'] for p in z}))
table('results/comparison.tsv',[dict(assay=t,layer=l,group=g,**info(t,aa)) for t in compare for (l,g),aa in sorted(sets.items())])
table('results/search.tsv',[dict(assay=t,layer=l,group=g,**stats(t,aa)) for t in assays for (l,g),aa in sorted(sets.items())])
temp={(r['assay'],r['condition']):r for r in read('results/thermodynamics.tsv')}
pairs=[];oligos={};fa=''
for t in kept:
    v=assays[t];b=temp[t,'brief'];p=products[t,'NC_001276.1'][0]
    ids=[]
    for side in 'FR':
        seq=v[side];ident=next((k for k,w in oligos.items() if w['sequence_5to3']==seq),t+'_'+side);ids.append(ident)
        if ident not in oligos:oligos[ident]=dict(oligo=ident,sequence_5to3=seq,length=len(seq),variants=b[side+'_deg'],used_in=t,tail='none')
        else:oligos[ident]['used_in']+='|'+t
        fa+=f'>{t}_{side} 5to3 locus_only\n{seq}\n'
    pairs.append(dict(assay=t,F_id=t+'_F',R_id=t+'_R',F_unique_id=ids[0],R_unique_id=ids[1],F_5to3=v['F'],R_5to3=v['R'],degeneracy_F=b['F_deg'],degeneracy_R=b['R_deg'],reference='NC_001276.1',F_5=p['f5'],F_3=p['f3'],R_5=p['r5'],R_3=p['r3'],bp=p['length'],insert_bp=len(p['insert']),F_Tm=rng([float(b['F_min']),float(b['F_max'])]),R_Tm=rng([float(b['R_min']),float(b['R_max'])]),status='in_silico_only'))
csvout('sequences/primer_pairs.csv',pairs);csvout('sequences/oligos.csv',list(oligos.values()))
Path('sequences/primers.fasta').write_text(fa)
Path('sequences/oligos.fasta').write_text(''.join('>'+k+'\n'+v['sequence_5to3']+'\n' for k,v in oligos.items()))
trusted={'complete','fragment','assembly'}
def relevant(d):return d['layer'] in trusted and d['group'] in ('WP','Atlantic','extension','other_named','Talonostrea','DB1')
regions=[];calls=[];lib=[];resolution=[];labels=[];alignaudit=[];giga=[];regional=[];multiple=[];conflicts=[]
def best(a):return (['complete','fragment','assembly'].index(db[a]['layer']),not a.startswith('NC_'),int(db[a]['ambiguities']),-int(db[a]['length']),a)
def tag(seq):return hashlib.sha256(seq.encode()).hexdigest()[:16]
distance=PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
for t,w in wins.items():
    matched=collections.defaultdict(set); projected=collections.defaultdict(set);families=collections.defaultdict(list)
    for a,d in db.items():
        hit=products.get((t,a),[]);s=sites.get((a,w),{});mapped=s.get('status','unknown')!='unknown'
        if len(hit)>1:multiple.extend(hit)
        if d['layer'] in trusted:
            if mapped:projected[s['insert']].add(a)
            if relevant(d):families[d['label']].append(a)
        single=dict(assay=t,accession=a,label=d['label'],group=d['group'],layer=d['layer'],representative=d['representative'],projection=s.get('status','NA'),near_edge=s.get('near_edge',''),wc2_products=len(hit),**{k:int(a in flags[t][k]) for k in metrics})
        if hit:state='exact' if single['exact'] else 'wc2_only'
        elif d['layer'] in ['complete','external_complete']:state='no_model_product'
        elif mapped:state='mapped_no_model_product'
        else:state='unknown'
        single.update(state=state)
        if t in kept or d['layer'] in trusted:calls.append(single)
        if a in sets['regional','Guangdong_8'] or a in sets['regional','Weizhou_WP_2'] or 'guangdong' in d['queries'] or 'supplement' in d['queries'] or a.startswith('PV1323'):
            regional.append(dict(**single,subpanel='Guangdong_sp2' if a=='PQ459552.1' else 'Guangdong_sp1' if a in sets['regional','Guangdong_8'] else 'Weizhou_series' if a.startswith('PV1323') else 'other_audit',mapped_F=s.get('F_site',''),mapped_R=s.get('R_site',''),bp=s.get('bp',''),projected_insert=s.get('insert','')))
        if hit and d['layer'] in trusted and (not mapped or s['insert'] not in {v['insert'] for v in hit}):
            alignaudit.append(dict(**single,projection_seq=s.get('insert',''),scanner_seq='|'.join(k['insert'] for k in hit)))
        if d['layer'] not in {'complete','fragment','assembly','external_complete','external_other','MiPhyllo'}:continue
        for p in hit:
            z=p['insert'];matched[z].add(a)
            lib.append(dict(assay=t,id=tag(z),accession=a,original_name=d['original_name'],analysis_label=d['label'],group=d['group'],layer=d['layer'],voucher=d['voucher'],isolate=d['isolate'],locality=d['locality'],exact=p['exact'],bp=p['length'],insert=z))
    for n,aa in sorted(families.items()):
        for layer in ['complete','fragment','assembly','combined']:
            b=[a for a in aa if (layer=='combined' or db[a]['layer']==layer) and db[a]['representative']==a]
            if not b:continue
            mapped=[a for a in b if sites[a,w]['status']!='unknown']
            ev=[a for a in b if a in mapped or a in flags[t]['wc2'] or db[a]['layer']=='complete']
            rep=min(mapped,key=best) if mapped else ''
            labels.append(dict(assay=t,label=n,group=db[b[0]]['group'],layer=layer,raw_accessions=sum(layer=='combined' or db[a]['layer']==layer for a in aa),mapped=len(mapped),evaluable_or_positive=len(ev),unknown=len(b)-len(ev),mapped_representative=rep,representative_exact=int(rep in flags[t]['exact']) if rep else '',**info(t,b)))
    if t in kept:
        Path('sequences/'+t+'_inserts.fasta').write_text(''.join('>'+t+'_'+tag(seq)+'\n'+seq+'\n' for seq in sorted(matched)))
    for kind,data in [('wc2',matched),('projected',projected)]:
        for z,aa in sorted(data.items()):
            ns=sorted(set(db[a]['label'] for a in aa))
            entry=dict(assay=t,set=kind,id=tag(z),n_labels=len(ns),labels='|'.join(ns),accessions='|'.join(sorted(aa)),insert=z)
            if len(ns)>1:conflicts.append(entry)
            if t in kept and kind=='wc2':resolution.append(entry)
    for window,layers in [('complete',{'complete'}),('combined',trusted)]:
        def seqs(n):return {z for z,aa in matched.items() if any(db[a]['layer'] in layers and db[a]['label']=='Magallana '+n for a in aa)}
        xx,yy=seqs('gigas'),seqs('angulata')
        for x,y in itertools.product(sorted(xx),sorted(yy)):
            giga.append(dict(assay=t,panel=window,gigas=tag(x),angulata=tag(y),lengths=f'{len(x)}/{len(y)}',edit_distance=round(-distance.score(x,y)),differences_if_equal_length='|'.join(str(i+1)+u+'>'+v for i,(u,v) in enumerate(zip(x,y)) if u!=v) if len(x)==len(y) else 'NA'))
table('results/species.tsv',labels);table('results/calls.tsv',calls);table('results/regional.tsv',regional)
table('results/insert_accessions.tsv',lib);table('results/insert_labels.tsv',resolution);table('results/shared_inserts.tsv',conflicts)
table('results/gigas_angulata.tsv',giga)
for fn,rows in [('projection_disagreements',alignaudit),('multiple_products',multiple)]:
    if rows:table('results/'+fn+'.tsv',rows)
    else:Path('results/'+fn+'.tsv').write_text('assay\taccession\n')
coverage=[]
for t,w in wins.items():
 for scope,gs in [('WP',['WP']),('core',['WP','Atlantic']),('extended_16',['WP','Atlantic','extension'])]:
    sp=[v for v in labels if v['assay']==t and v['group'] in gs and v['layer']=='combined']
    e=[v for v in sp if v['evaluable_or_positive']]
    coverage.append(dict(assay=t,scope=scope,labels=len(sp),evaluable=len(e),at_least_one_exact=sum(v['exact']>0 for v in e),all_evaluable_exact=sum(v['exact']==v['evaluable_or_positive'] for v in e),mean_per_label_exact=round(statistics.mean(v['exact']/v['evaluable_or_positive'] for v in e),6),at_least_one_wc2=sum(v['wc2']>0 for v in e),n_full_sequences=sum(v['n'] for v in sp),unknown=sum(v['unknown'] for v in sp),evaluable_or_positive=sum(v['evaluable_or_positive'] for v in sp),exact=sum(v['exact'] for v in sp),wc2=sum(v['wc2'] for v in sp),one_per_label_exact=sum(v['representative_exact']==1 for v in sp),one_per_label_n=sum(bool(v['mapped_representative']) for v in sp)))
table('results/coverage.tsv',coverage)
print(len(lib),'accession hits',len(conflicts),'non-unique labels',len(alignaudit),'projections to review')
