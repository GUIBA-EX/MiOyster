"""Conservative exact lookup of trimmed ASVs against local WC2 inserts, both strands."""
from pathlib import Path
import csv,sys
from Bio import SeqIO
from Bio.Seq import reverse_complement as rc
if len(sys.argv)!=3:raise SystemExit('python3 scripts/lookup.py MiOyster-COI-SD trimmed_ASVs.fasta')
aliases={r["old_id"]:r["new_id"] for r in csv.DictReader(open("sequences/id_map.csv")) if r["kind"]=="assay"}
assay=aliases.get(sys.argv[1],sys.argv[1])
db={r['insert']:r for r in csv.DictReader(open('results/insert_labels.tsv'),delimiter='\t') if r['assay']==assay}
if not db:raise SystemExit('Unknown assay')
out=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n');out.writerow(['query','orientation','status','labels','id','accessions'])
for q in SeqIO.parse(sys.argv[2],'fasta'):
    s=str(q.seq).upper()
    hits=[(k,db[v]) for k,v in [('+',s),('-',rc(s))] if v in db]
    if not hits:out.writerow([q.id,'','unassigned','','','']);continue
    for k,d in hits:
        status='multiple_labels_or_orientations' if len(hits)>1 or int(d['n_labels'])>1 else 'single_reference_label_only'
        out.writerow([q.id,k,status,d['labels'],d['id'],d['accessions']])
