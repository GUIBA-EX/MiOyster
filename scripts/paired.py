"""Equal denominators, counts of gains, nearest other core label, flagged ASV lookup."""
from panel import table
import csv,itertools
from Bio.Align import PairwiseAligner
from collections import defaultdict
from pathlib import Path
def read(s):
    with open('results/'+s+'.tsv') as f:yield from csv.DictReader(f,delimiter='\t')
calls=defaultdict(dict)
for r in read('calls'):
    if r['accession']==r['representative'] and r['layer'] in ['complete','assembly','fragment']:calls[r['assay']][r['accession']]=r
S,D,X,Y=['MiOyster-16S-'+k for k in ('S','SD','XS','XSD')]
pairs=[];delta=[]
for t,u in [(S,'WP16S_v1'),(D,'Global16S_v1'),(S,'Gense2021'),(D,'Gense2021'),(S,D),(S,X),(S,Y),(X,Y)]:
 for scope,groups in [('WP',['WP']),('extended_16',['WP','Atlantic','extension'])]:
    A={a for a,v in calls[t].items() if v['group'] in groups}
    for how in ['mapped_both','mapped_both_no_edge','all_records_positive_evidence']:
        B={a for a in A if all(calls[v][a]['projection'] in ('mapped','binding_indel') and (how!='mapped_both_no_edge' or calls[v][a]['near_edge']=='0') for v in (t,u))} if how!='all_records_positive_evidence' else A
        for m in ['exact','wc2']:
            b,c=[{a for a in B if calls[v][a][m]=='1'} for v in [t,u]]
            pairs.append(dict(first=t,second=u,scope=scope,denominator=how,model=m,n=len(B),both=len(b&c),first_only=len(b-c),second_only=len(c-b),union=len(b|c),neither=len(B-(b|c))))
            if scope=='WP' and how=='all_records_positive_evidence' and m=='wc2':
                for a in sorted(b^c):delta.append(dict(first=t,second=u,accession=a,label=calls[t][a]['label'],first_result=calls[t][a]['state'],second_result=calls[u][a]['state'],first_edge=calls[t][a]['near_edge'],second_edge=calls[u][a]['near_edge']))
table('results/common_panel.tsv',pairs);table('results/complementarity.tsv',delta)
al=PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
records=list(read('insert_accessions'));ret=[]
for t in [S,D,X,Y]:
    ins=defaultdict(dict)
    for r in records:
        if r['assay']==t and r['group'] in ('WP','Atlantic','extension'):
            ins[r['analysis_label']][r['id']]=r['insert']
    for name in sorted(ins):
        dist=defaultdict(list)
        for other in sorted(ins):
            if name==other:continue
            for k,x in ins[name].items():
                for l,y in ins[other].items():dist[int(-al.score(x,y))].append((other,k,l))
        low=min(dist)
        for label,k,l in sorted(dist[low]):ret.append(dict(assay=t,label=name,nearest_other_label=label,edits=low,id=k,other_id=l))
table('results/nearest_named.tsv',ret)
print([x for x in pairs if x['scope']=='WP' and x['first']==S and x['second']==Y])
